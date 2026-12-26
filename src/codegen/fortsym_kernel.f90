module fortsym_kernel
    ! Turning expressions into Fortran.
    !
    ! Common subexpression elimination first, then emission. CSE is unusually
    ! cheap here because the arena is hash-consed: sharing is already recorded,
    ! so finding it is a reference count rather than a search. A subexpression
    ! that appears three times *is* one node with three parents, and all that
    ! remains is to decide which shared nodes deserve a temporary.
    !
    ! The emitted form is deliberately explicit. KiLCA's generated kernels in
    ! this ecosystem declare their temporaries with `implicit real(dp) (s-t)`,
    ! which silently types anything beginning with s or t and turns a misspelled
    ! variable into a fresh zero. Every temporary here is declared.
    use, intrinsic :: iso_fortran_env, only: int64, real32, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsym_string, only: str_t, strbuf_t, str, chars, compare_str, itoa, words, &
        operator(==)
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_SYM, NK_REAL, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL, NK_CONST
    use fortsym_expr, only: expr_t, operator(**)
    use fortsym_diff, only: tidy_numbers
    use fortsym_chain, only: fold_numbers
    use fortsym_optimize, only: program_t, optimize_program
    use fortsym_rewrite_check, only: check_rewrites, check_statements
    use fortsym_eval, only: binding_t, eval_expr
    use fortsym_exact, only: exact_to_real
    use fortsym_dialect, only: dialect_t, dialect, DIA_FORTRAN, fn_spelling, &
        fortran_function_uses_special
    use fortsym_context, only: kernel_binding_t, active_bindings
    use fortsym_print, only: print_expr_sub, &
        fortran_roots_representable, fortran_roots_representable_kind, &
        binding_omits_arguments, binding_matches
    use fortsym_names, only: valid_fortran_name, same_fortran_name, &
        map_fortran_names
    use fortsym_kernel_target, only: TARGET_DEFAULT_VALUE => TARGET_DEFAULT, &
        TARGET_FORTRAN_CPU_VALUE => TARGET_FORTRAN_CPU, &
        TARGET_FORTRAN_OPENMP_TARGET_VALUE => TARGET_FORTRAN_OPENMP_TARGET, &
        TARGET_FORTRAN_OPENACC_VALUE => TARGET_FORTRAN_OPENACC, &
        TARGET_DUAL_VALUE => TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC, &
        TARGET_CUDA_VALUE => TARGET_CUDA, &
        TARGET_SIMD_VALUE => TARGET_FORTRAN_OPENMP_SIMD, &
        TARGET_METAL_VALUE => TARGET_METAL, &
        target_directives, target_is_valid, target_name
    use fortgen_string, only: fg_str => str, fg_chars => chars, fg_str_t => str_t
    use fortgen_mnemonic, only: name_pool_t, mnemonic_reserved_words, mnemonic_token, &
        mnemonic_number, mnemonic_product, mnemonic_sum, mnemonic_power, mnemonic_call, &
        mnemonic_binary, mnemonic_owned
    use fortgen_batch_layout, only: batch_layout_t, GROUP_INPUT, validate_batch_layout
    use fortsym_precision, only: PRECISION_REAL64, PRECISION_REAL32, &
        PRECISION_MIXED, precision_is_valid, precision_name
    implicit none
    private

    public :: kernel_spec_t, cse_result_t, operation_count_t
    public :: operation_cost_record_t
    public :: cse_analyse, count_operations, operation_cost
    public :: emit_cost_record, emit_kernel, emit_statements, emit_kernel_batch, kernel
    public :: batch_layout_t
    public :: KERNEL_SUBROUTINE, KERNEL_SNIPPET
    public :: TARGET_DEFAULT, TARGET_FORTRAN_CPU
    public :: TARGET_FORTRAN_OPENMP_TARGET, TARGET_FORTRAN_OPENACC
    public :: TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC, TARGET_CUDA
    public :: TARGET_FORTRAN_OPENMP_SIMD
    public :: target_name
    public :: CSE_NONE, CSE_THRESHOLDED, CSE_FULL
    public :: PRECISION_REAL64, PRECISION_REAL32, PRECISION_MIXED
    public :: precision_name

    integer, parameter :: TARGET_DEFAULT = TARGET_DEFAULT_VALUE
    integer, parameter :: TARGET_FORTRAN_CPU = TARGET_FORTRAN_CPU_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_TARGET = &
        TARGET_FORTRAN_OPENMP_TARGET_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENACC = TARGET_FORTRAN_OPENACC_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_TARGET_AND_OPENACC = TARGET_DUAL_VALUE
    integer, parameter :: TARGET_CUDA = TARGET_CUDA_VALUE
    integer, parameter :: TARGET_FORTRAN_OPENMP_SIMD = TARGET_SIMD_VALUE

    !> CSE policy choices. FULL is the historical behaviour. THRESHOLDED
    !> names only repeated compounds whose tree recomputation cost reaches
    !> remat_threshold; NONE leaves every repeated compound inline.
    integer, parameter :: CSE_NONE = 0
    integer, parameter :: CSE_THRESHOLDED = 1
    integer, parameter :: CSE_FULL = 2

    integer, parameter :: dp = real64

    !> Emit a complete subroutine with declarations and intents. The form
    !> fortnum and other consumers link against.
    integer, parameter :: KERNEL_SUBROUTINE = 1
    !> Emit bare statements over names the host scope already has. This is the
    !> `include` pattern genex relies on, where generated text is spliced into
    !> the middle of an existing loop nest.
    integer, parameter :: KERNEL_SNIPPET = 2

    !> Longest line the emitter will produce before continuing. The Fortran
    !> standard allows 132 columns; leaving room for the continuation ampersand
    !> and indentation keeps output inside it with margin.
    integer, parameter :: LINE_LIMIT = 100

    type :: kernel_spec_t
        type(str_t)              :: name
        integer                  :: mode = KERNEL_SUBROUTINE
        !> Input symbol names, in argument order.
        type(str_t), allocatable :: args(:)
        !> Optional declaration suffixes such as "(1)" or "(:)" for inputs.
        type(str_t), allocatable :: arg_shapes(:)
        !> Optional per-argument Fortran types. When absent every input uses
        !> scalar_type (or the selected real precision). This permits mixed
        !> intrinsic arithmetic such as complex/real without changing the
        !> symbolic expression or declaring every input complex.
        type(str_t), allocatable :: arg_types(:)
        !> Optional per-argument intents, "in" (the default) or "inout". An
        !> output reference may then assign a component of an inout argument,
        !> such as "f%dH(1)", so a kernel updates a derived type in place.
        type(str_t), allocatable :: arg_intents(:)
        !> Local scalar intermediates. A root whose output reference names a
        !> local assigns it, and later roots may read it as a symbol. The
        !> emitter keeps a local's definition intact instead of merging it
        !> into the expressions that read it, and assigns each CSE temporary
        !> just before the first root that needs it.
        type(str_t), allocatable :: locals(:)
        !> Declared output arguments. Several expressions may target elements
        !> of one declared array through output_references.
        type(str_t), allocatable :: outputs(:)
        !> Optional declaration suffixes for outputs.
        type(str_t), allocatable :: output_shapes(:)
        !> Optional assignment targets, one per expression, such as
        !> "jacobian(1,1)" and "jacobian(1,2)".
        type(str_t), allocatable :: output_references(:)
        !> Permit a root to read an exact output target assigned by an earlier
        !> root. Opt-in, CSE_NONE only: global CSE would move reads before the
        !> assignments they depend on. Array targets use fixed positive integer
        !> subscripts; self, forward and unassigned-element reads are refused.
        logical                  :: ordered_output_dependencies = .false.
        !> Replacements for opaque applied functions and their canonical
        !> partial derivatives, taken from the current context (bind in
        !> fortsym_jet). Unbound heads are refused.
        type(kernel_binding_t), allocatable, private :: bindings(:)
        !> Optional prefix for the temporaries, which are named after the
        !> expressions they hold (x_y, sin_x_y). With array_temporaries it
        !> names the array, "t" when empty.
        type(str_t)              :: temp_prefix
        !> Module supplying the special functions that Fortran lacks (Bessel
        !> I and K, the complete elliptic integrals and their log pieces).
        !> Empty selects fortnum's `fortnum_special` umbrella.
        type(str_t)              :: special_module
        !> Store CSE temporaries in one array, avoiding tens of thousands of
        !> scalar locals in large straight-line Fortran leaves. Opt-in.
        logical                  :: array_temporaries = .false.
        !> Fortran type used for inputs, outputs, and temporaries. Empty
        !> defaults to real(dp); complex(dp) supports holomorphic kernels.
        type(str_t)              :: scalar_type
        !> Name of the module or program that generated this, recorded in the
        !> banner so the file can always be traced back to its generator.
        type(str_t)              :: generator
        !> Exact source revision of the generator dependency. Consumers use
        !> this to reproduce committed output against the same fortsym state.
        type(str_t)              :: generator_revision
        !> Exact command that regenerates the output. Empty retains the
        !> conventional `fo exec <generator>` command.
        type(str_t)              :: regenerate_command
        !> Optional Fortran module wrapper. A module gives consumers an
        !> explicit interface without maintaining a second handwritten one.
        type(str_t)              :: module_name
        !> The kernel goes into a module that a generator writes, whose header
        !> names the generator and holds `implicit none` and the import of
        !> `dp => real64`. The kernel then repeats none of them.
        logical                  :: module_member = .false.
        !> Stable target identity. TARGET_DEFAULT retains the legacy logical
        !> flags for byte-identical committed consumers; an explicit target
        !> overrides both legacy flags.
        integer                  :: target = TARGET_DEFAULT
        !> Per-target CSE choice. Callers normally construct one spec per
        !> target, so CPU and offload variants can choose independently.
        integer                  :: cse_level = CSE_FULL
        !> In thresholded mode, recompute a repeated compound when its tree
        !> cost is below this value. Zero retains full-CSE behaviour.
        integer                  :: remat_threshold = 0
        !> Scalar precision. MIXED uses real32 arithmetic and real64 outputs.
        integer                  :: precision = PRECISION_REAL64
        !> Mark a generated leaf for compilation on an OpenMP target device.
        !> This only annotates the procedure; scheduling and data movement
        ! remain the consuming application's responsibility.
        logical                  :: openmp_declare_target = .false.
        !> Mark a generated leaf kernel for sequential OpenACC device calls.
        logical                  :: openacc_routine_seq = .false.
        !> Request NVFORTRAN source-directed inlining. The compiler honors this
        !> only with -Minline=pragma; other Fortran compilers treat it as a
        !> comment. Keeping the request in generated source lets hot device
        !> leaves opt in without imposing NVIDIA flags on every consumer.
        logical                  :: nvfortran_inline = .false.
        !> Emit a side-effect-free Fortran subroutine. A threaded batch keeps
        !> its OpenMP loop in an impure driver around the pure column kernel.
        logical                  :: pure_procedure = .true.
        !> Emit an elemental subroutine. Elemental dummy arguments must remain
        !> scalar; use arg_shapes/output_shapes for explicit array kernels.
        logical                  :: elemental_procedure = .false.
        !> Name 1/b once when reciprocal powers of a base b occur more than
        !> once, and multiply by that temporary and its integer powers instead
        !> of dividing at every use. Always on unless `exact` is set.
        logical                  :: reciprocal_temporaries = .false.
        !> Emit the expression as written: rationals as quotients 3.0_dp/2.0_dp,
        !> no folding beyond exact numbers, a division at every reciprocal.
        !> The default instead emits the fastest kernel of the same value up
        !> to rounding: numbers folded into one literal (0.1_dp, 1.5_dp),
        !> like terms and powers merged, common factors taken out of sums,
        !> half-integer powers as sqrt, and shared reciprocals multiplied.
        logical                  :: exact = .false.
        !> Evaluate every output before and after the rewrites at a few
        !> points in real128 (fortsym_rewrite_check) and refuse to emit a
        !> kernel whose value they changed beyond rounding. It costs
        !> generation time only.
        logical                  :: check_rewrites = .true.
        !> Literals the fast form computed from expressions without symbols,
        !> with the mnemonics of those expressions. Each becomes a named
        !> temporary, two_over_pi = 0.6366197723675814_dp, which the compiler
        !> propagates like the bare literal.
        integer, allocatable, private :: constant_ids(:)
        type(str_t), allocatable, private :: constant_stems(:)
    end type kernel_spec_t

    !> Which nodes became temporaries, and in what order they must be assigned.
    type :: cse_result_t
        !> Node printed as names(k) wherever it occurs.
        integer,     allocatable :: ids(:)
        !> Node assigned to names(k). It differs from ids(k) when the
        !> temporary is a partial sum or product, which is no node of its own.
        integer,     allocatable :: definitions(:)
        type(str_t), allocatable :: names(:)
        integer                  :: n = 0
        !> Temporaries 1..root_end(k) are all those the roots 1..k need.
        integer,     allocatable :: root_end(:)
    end type cse_result_t

    !> Arithmetic work represented by an emitted expression DAG. Counts are
    !> structural and deterministic: a hash-consed node is counted once even
    !> when several outputs share it, matching the work after CSE. They are
    !> metadata for comparing generated variants, never a substitute for
    !> measured runtime.
    type :: operation_count_t
        integer :: additions = 0
        integer :: multiplications = 0
        integer :: divisions = 0
        integer :: powers = 0
        integer :: functions = 0
        integer :: total = 0
        !> Arithmetic FLOPs count additions, multiplications, and divisions.
        !> A direct product term in a sum remains two FLOPs when it can be
        !> emitted as one FMA instruction.
        integer :: flops = 0
        !> Structural arithmetic/call instructions, with FMA candidates
        !> collapsed from one multiply plus one add. This is not a machine
        !> disassembly count: powers and named functions remain one opaque
        !> operation each.
        integer :: instructions = 0
        !> Number of direct product terms in sums eligible for FMA shaping.
        integer :: fma_candidates = 0
    end type operation_count_t

    !> Machine-readable cost metadata for one generated kernel. The total is
    !> counted over the union of the hash-consed root DAGs; per_root entries
    !> are counted independently so each output can be attributed as well.
    type :: operation_cost_record_t
        type(operation_count_t) :: total
        type(operation_count_t), allocatable :: per_root(:)
        type(str_t), allocatable :: transcendental_names(:)
        integer, allocatable :: transcendental_counts(:)
    end type operation_cost_record_t

contains

    !> Count distinct arithmetic nodes across all roots. An n-ary canonical
    !> sum or product costs n-1 binary operations. Negative integer powers are
    !> printed as divisions and are therefore classified as divisions rather
    !> than powers.
    function count_operations(roots) result(counts)
        type(expr_t), intent(in) :: roots(:)
        type(operation_count_t) :: counts

        logical, allocatable :: visited(:), fma_seen(:)
        type(arena_t), pointer :: a
        integer :: k

        if (size(roots) == 0) return
        a => roots(1)%a
        allocate (visited(a%size()), source=.false.)
        allocate (fma_seen(a%size()), source=.false.)
        do k = 1, size(roots)
            call count_node(a, roots(k)%id, visited, fma_seen, counts)
        end do
        call finish_operation_count(counts)
    end function count_operations

    subroutine finish_operation_count(counts)
        type(operation_count_t), intent(inout) :: counts

        counts%total = counts%additions + counts%multiplications + &
            counts%divisions + counts%powers + counts%functions
        counts%flops = counts%additions + counts%multiplications + counts%divisions
        counts%instructions = counts%additions + counts%multiplications + &
            counts%divisions + counts%powers + counts%functions - &
            counts%fma_candidates
    end subroutine finish_operation_count

    recursive subroutine count_node(a, id, visited, fma_seen, counts)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(inout) :: visited(:)
        logical, intent(inout) :: fma_seen(:)
        type(operation_count_t), intent(inout) :: counts
        integer :: k, kind, child

        if (visited(id)) return
        visited(id) = .true.
        do k = 1, a%nargs_of(id)
            call count_node(a, a%arg_of(id, k), visited, fma_seen, counts)
        end do

        kind = a%kind_of(id)
        select case (kind)
        case (NK_RAT)
            if (a%den_of(id) /= 1) counts%divisions = counts%divisions + 1
        case (NK_ADD)
            counts%additions = counts%additions + max(0, a%nargs_of(id) - 1)
            do k = 1, a%nargs_of(id)
                child = a%arg_of(id, k)
                if (a%kind_of(child) == NK_MUL .and. .not. fma_seen(child)) then
                    fma_seen(child) = .true.
                    counts%fma_candidates = counts%fma_candidates + 1
                end if
            end do
        case (NK_MUL)
            counts%multiplications = counts%multiplications + &
                max(0, a%nargs_of(id) - 1)
        case (NK_POW)
            if (is_reciprocal_power(a, id)) then
                counts%divisions = counts%divisions + 1
            else
                counts%powers = counts%powers + 1
            end if
        case (NK_FUNC)
            counts%functions = counts%functions + 1
        end select
    end subroutine count_node

    !> Build the structured cost record that accompanies a kernel. Function
    !> heads are aggregated over the distinct DAG and sorted so construction
    !> history cannot change the machine-readable report.
    function operation_cost(roots) result(record)
        type(expr_t), intent(in) :: roots(:)
        type(operation_cost_record_t) :: record

        type(arena_t), pointer :: a
        type(str_t), allocatable :: names(:)
        integer, allocatable :: name_counts(:)
        logical, allocatable :: visited(:)
        integer :: k, n_names

        record%total = count_operations(roots)
        allocate (record%per_root(size(roots)))
        do k = 1, size(roots)
            record%per_root(k) = count_operations(roots(k:k))
        end do

        if (size(roots) == 0) then
            allocate (record%transcendental_names(0))
            allocate (record%transcendental_counts(0))
            return
        end if

        a => roots(1)%a
        allocate (names(a%size()))
        allocate (name_counts(a%size()), source=0)
        allocate (visited(a%size()), source=.false.)
        n_names = 0
        do k = 1, size(roots)
            call collect_function_nodes(a, roots(k)%id, visited, names, &
                name_counts, n_names)
        end do
        call sort_function_names(names, name_counts, n_names)
        allocate (record%transcendental_names(n_names))
        allocate (record%transcendental_counts(n_names))
        if (n_names > 0) then
            record%transcendental_names = names(1:n_names)
            record%transcendental_counts = name_counts(1:n_names)
        end if
    end function operation_cost

    !> Import the special functions the roots and temporaries call, in a fixed order, from
    !> spec%special_module (default fortnum_special).
    subroutine append_special_use(b, roots, res, spec)
        type(strbuf_t), intent(inout) :: b
        type(expr_t), intent(in) :: roots(:)
        type(cse_result_t), intent(in) :: res
        type(kernel_spec_t), intent(in) :: spec
        character(len=16), parameter :: heads(6) = [character(len=16) :: &
            "besseli", "besselk", "elliptic_k", "elliptic_e", &
            "elliptic_k_log_a", "elliptic_k_log_b"]
        type(arena_t), pointer :: a
        type(str_t), allocatable :: names(:)
        integer, allocatable :: counts(:)
        logical, allocatable :: visited(:)
        logical :: first, used
        integer :: k, j, n
        character(:), allocatable :: module_name

        if (size(roots) == 0) return
        a => roots(1)%a
        allocate (names(a%size()))
        allocate (counts(a%size()), source=0)
        allocate (visited(a%size()), source=.false.)
        n = 0
        do k = 1, size(roots)
            call collect_function_nodes(a, roots(k)%id, visited, names, counts, n)
        end do
        do k = 1, res%n
            call collect_function_nodes(a, res%definitions(k), visited, names, counts, n)
        end do
        first = .true.
        module_name = chars(spec%special_module)
        if (len_trim(module_name) == 0) module_name = "fortnum_special"
        do j = 1, size(heads)
            if (.not. fortran_function_uses_special(trim(heads(j)))) cycle
            used = .false.
            do k = 1, n
                if (chars(names(k)) == trim(heads(j))) used = .true.
            end do
            if (.not. used) cycle
            if (first) then
                call b%append("    use "//trim(module_name)//", only: ")
                first = .false.
            else
                call b%append(", ")
            end if
            call b%append(chars(fn_spelling(dialect(DIA_FORTRAN), trim(heads(j)))))
        end do
        if (.not. first) call b%newline()
    end subroutine append_special_use

    recursive subroutine collect_function_nodes(a, id, visited, names, counts, n)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        logical, intent(inout) :: visited(:)
        type(str_t), intent(inout) :: names(:)
        integer, intent(inout) :: counts(:)
        integer, intent(inout) :: n
        integer :: k, j
        type(str_t) :: name

        if (visited(id)) return
        visited(id) = .true.
        do k = 1, a%nargs_of(id)
            call collect_function_nodes(a, a%arg_of(id, k), visited, names, &
                counts, n)
        end do
        if (a%kind_of(id) /= NK_FUNC) return

        name = a%name_of(id)
        do j = 1, n
            if (names(j) == name) then
                counts(j) = counts(j) + 1
                return
            end if
        end do
        n = n + 1
        names(n) = name
        counts(n) = 1
    end subroutine collect_function_nodes

    subroutine sort_function_names(names, counts, n)
        type(str_t), intent(inout) :: names(:)
        integer, intent(inout) :: counts(:)
        integer, intent(in) :: n
        type(str_t) :: name
        integer :: count, i, j

        do i = 2, n
            name = names(i)
            count = counts(i)
            j = i - 1
            do while (j >= 1)
                if (compare_str(names(j), name) <= 0) exit
                names(j + 1) = names(j)
                counts(j + 1) = counts(j)
                j = j - 1
            end do
            names(j + 1) = name
            counts(j + 1) = count
        end do
    end subroutine sort_function_names

    !> Serialize operation_cost as a compact JSON object. The schema is stable
    !> enough for manifests while the explicit semantics field prevents readers
    !> from mistaking structural counts for a machine disassembly.
    function emit_cost_record(roots) result(s)
        type(expr_t), intent(in) :: roots(:)
        type(str_t) :: s

        type(operation_cost_record_t) :: record
        type(strbuf_t) :: b
        integer :: k

        record = operation_cost(roots)
        call b%append('{"schema":"fortsym.operation_cost.v1",')
        call b%append('"semantics":"distinct hash-consed DAG nodes; per-root entries are '// &
            'counted independently; fma_candidates are direct product terms in sums",')
        call b%append('"totals":')
        call append_count_json(b, record%total)
        call b%append(',"roots":[')
        do k = 1, size(record%per_root)
            if (k > 1) call b%append(',')
            call b%append('{"index":')
            call b%append(k)
            call b%append(',"operations":')
            call append_count_json(b, record%per_root(k))
            call b%append('}')
        end do
        call b%append('],"transcendentals":{')
        do k = 1, size(record%transcendental_names)
            if (k > 1) call b%append(',')
            call append_json_string(b, chars(record%transcendental_names(k)))
            call b%append(':')
            call b%append(record%transcendental_counts(k))
        end do
        call b%append('}}')
        s = b%to_str()
    end function emit_cost_record

    subroutine append_count_json(b, counts)
        type(strbuf_t), intent(inout) :: b
        type(operation_count_t), intent(in) :: counts

        call b%append('{"additions":')
        call b%append(counts%additions)
        call b%append(',"multiplications":')
        call b%append(counts%multiplications)
        call b%append(',"divisions":')
        call b%append(counts%divisions)
        call b%append(',"powers":')
        call b%append(counts%powers)
        call b%append(',"functions":')
        call b%append(counts%functions)
        call b%append(',"total":')
        call b%append(counts%total)
        call b%append(',"flops":')
        call b%append(counts%flops)
        call b%append(',"instructions":')
        call b%append(counts%instructions)
        call b%append(',"fma_candidates":')
        call b%append(counts%fma_candidates)
        call b%append('}')
    end subroutine append_count_json

    subroutine append_json_string(b, text)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: text
        integer :: k, code

        call b%append('"')
        do k = 1, len(text)
            code = iachar(text(k:k))
            select case (code)
            case (8)
                call b%append('\\b')
            case (9)
                call b%append('\\t')
            case (10)
                call b%append('\\n')
            case (12)
                call b%append('\\f')
            case (13)
                call b%append('\\r')
            case (34)
                call b%append('\\"')
            case (92)
                call b%append('\\\\')
            case default
                call b%append(text(k:k))
            end select
        end do
        call b%append('"')
    end subroutine append_json_string

    !> Decide which shared subexpressions deserve a temporary, and order the
    !> assignments so every temporary is defined before it is used.
    !>
    !> A node qualifies when it is referenced more than once *and* is worth
    !> naming. Atoms are excluded: a symbol or a small integer costs nothing to
    !> repeat and naming it would make the output longer and slower to read.
    !>
    !> With `bindings`, the call arguments of a node bound to a replacement
    !> without `%args%` are not printed, so they are neither counted nor named.
    !>
    !> With `reciprocals`, every reciprocal power b**(-n) refers to b**(-1),
    !> which is added to the arena when absent and named once it has more
    !> than one use.
    function cse_analyse(roots, prefix, cse_level, remat_threshold, bindings, &
            reciprocals, constants) result(res)
        type(expr_t), intent(in) :: roots(:)
        character(*), intent(in) :: prefix
        integer, intent(in), optional :: cse_level, remat_threshold
        type(kernel_binding_t), intent(in), optional :: bindings(:)
        logical, intent(in), optional :: reciprocals
        !> Nodes named even when used once.
        integer, intent(in), optional :: constants(:)
        type(cse_result_t)       :: res
        integer, allocatable :: always(:)

        integer, allocatable :: refs(:), recip_of(:)
        logical, allocatable :: emitted(:)
        type(arena_t), pointer :: a
        integer :: k, capacity, level, threshold
        logical :: hoist

        level = CSE_FULL
        threshold = 0
        hoist = .false.
        if (present(cse_level)) level = cse_level
        if (present(remat_threshold)) threshold = remat_threshold
        if (present(reciprocals)) hoist = reciprocals .and. level /= CSE_NONE

        res%n = 0
        allocate (res%root_end(size(roots)), source=0)
        if (size(roots) == 0) then
            allocate (res%ids(0), res%definitions(0), res%names(0))
            return
        end if

        a => roots(1)%a
        allocate (always(0))
        if (present(constants)) always = constants
        if (hoist) call intern_reciprocals(roots, recip_of)
        capacity = a%size()
        if (.not. hoist) allocate (recip_of(capacity), source=0)
        allocate (refs(capacity), source=0)
        allocate (emitted(capacity), source=.false.)
        allocate (res%ids(capacity), res%names(capacity))

        ! Count parents. Each root counts once even when two roots share it.
        do k = 1, size(roots)
            call count_refs(a, roots(k)%id, refs, bindings, recip_of)
        end do

        ! Post-order, so a temporary's own dependencies are assigned first.
        do k = 1, size(roots)
            call collect(a, roots(k)%id, refs, emitted, res, prefix, level, &
                threshold, bindings, recip_of, hoist, always)
            res%root_end(k) = res%n
        end do
        res%definitions = res%ids
    end function cse_analyse

    !> The temporaries of a kernel. `roots` then read them: sharing whole
    !> nodes leaves the roots as they are, the optimizer rewrites them.
    subroutine plan_temporaries(roots, spec, res)
        type(expr_t), intent(inout) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        type(cse_result_t), intent(out) :: res
        type(program_t) :: program
        logical, allocatable :: opaque(:)
        integer :: k

        if (size(roots) > 0 .and. spec%cse_level == CSE_FULL .and. .not. spec%exact &
            .and. .not. spec%ordered_output_dependencies) then
            allocate (opaque(roots(1)%a%size()), source=.false.)
            if (allocated(spec%bindings)) then
                do k = 1, size(opaque)
                    opaque(k) = is_bound(roots(1)%a, k, spec%bindings)
                end do
            end if
            program = optimize_program(roots, opaque, constants_of(spec))
            if (program%ok) then
                res%n = size(program%symbols)
                res%ids = program%symbols
                res%definitions = program%definitions
                res%root_end = program%root_end
                allocate (res%names(res%n))
                roots = program%roots
                return
            end if
        end if
        res = cse_analyse(roots, "t", spec%cse_level, spec%remat_threshold, &
            spec%bindings, spec%reciprocal_temporaries .or. .not. spec%exact, &
            constants_of(spec))
    end subroutine plan_temporaries

    !> Whether the printer replaces the applied function `id` by a binding.
    logical function is_bound(a, id, bindings) result(bound)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        type(kernel_binding_t), intent(in) :: bindings(:)
        integer :: k

        bound = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        do k = 1, size(bindings)
            bound = binding_matches(a, id, bindings(k))
            if (bound) return
        end do
    end function is_bound

    !> The fastest form of `e` with the same value up to rounding: the
    !> rewrites of fold_numbers; every subexpression without symbols, such as
    !> sqrt(2/pi), evaluated to one literal; the numbers of a sum or product
    !> combined into one; every half-integer power b**(p/2) as sqrt(b)**p,
    !> a square root and multiplications instead of a call to pow; and the
    !> numbers of a product taken out of its integer powers, so x/(2*y)
    !> multiplies by 0.5 instead of dividing by 2.
    function fast_form(e, constant_ids, constant_stems) result(r)
        type(expr_t), intent(in) :: e
        integer, allocatable, intent(inout) :: constant_ids(:)
        type(str_t), allocatable, intent(inout) :: constant_stems(:)
        type(expr_t) :: r
        integer, allocatable :: memo(:), free_known(:)

        if (.not. allocated(constant_ids)) allocate (constant_ids(0), constant_stems(0))
        r = tidy_numbers(fold_numbers(tidy_numbers(e), roots=.true.))
        allocate (memo(r%a%size()), source=0)
        allocate (free_known(r%a%size()), source=0)
        r%id = fast_node(r%a, r%id, memo, constant_ids, constant_stems, free_known)
        r = tidy_numbers(r)
    end function fast_form

    recursive function fast_node(a, id, memo, constant_ids, constant_stems, free_known) &
            result(out)
        type(arena_t), intent(inout), target :: a
        integer, intent(in) :: id
        integer, intent(inout) :: memo(:), free_known(:)
        integer, allocatable, intent(inout) :: constant_ids(:)
        type(str_t), allocatable, intent(inout) :: constant_stems(:)
        integer :: out, k, base, exponent
        integer, allocatable :: args(:), constants(:)

        if (id <= size(memo)) then
            if (memo(id) > 0) then
                out = memo(id)
                return
            end if
        end if
        out = id
        if (symbol_free(a, id, free_known)) then
            ! A value without symbols is computed once, here, and keeps the
            ! name of what it was computed from.
            out = constant_node(a, id, constant_ids, constant_stems)
        else
            select case (a%kind_of(id))
            case (NK_POW)
                base = fast_node(a, a%arg_of(id, 1), memo, constant_ids, constant_stems, free_known)
                exponent = a%arg_of(id, 2)
                if (a%kind_of(exponent) == NK_RAT .and. a%den_of(exponent) == 2_int64) then
                    out = a%func("sqrt", [base])
                    if (a%num_of(exponent) /= 1_int64) &
                        out = a%pow(out, a%int(a%num_of(exponent)))
                else if (a%kind_of(exponent) == NK_INT .and. &
                        a%kind_of(a%arg_of(id, 1)) == NK_MUL) then
                    out = constants_out_of_power(a, a%arg_of(id, 1), exponent, free_known)
                    if (out /= 0) then
                        out = fast_node(a, out, memo, constant_ids, constant_stems, free_known)
                    else
                        out = a%pow(base, exponent)
                    end if
                else if (base /= a%arg_of(id, 1)) then
                    out = a%pow(base, exponent)
                end if
            case (NK_ADD, NK_MUL)
                ! The symbol-free operands are combined exactly, then
                ! rounded once into one literal.
                allocate (args(0), constants(0))
                do k = 1, a%nargs_of(id)
                    if (symbol_free(a, a%arg_of(id, k), free_known)) then
                        constants = [constants, a%arg_of(id, k)]
                    else
                        args = [args, fast_node(a, a%arg_of(id, k), memo, constant_ids, &
                            constant_stems, free_known)]
                    end if
                end do
                if (size(constants) == 1) then
                    args = [constant_node(a, constants(1), constant_ids, constant_stems), args]
                else if (size(constants) > 1) then
                    if (a%kind_of(id) == NK_ADD) then
                        k = a%add(constants)
                    else
                        k = a%mul(constants)
                    end if
                    args = [constant_node(a, k, constant_ids, constant_stems), args]
                end if
                if (a%kind_of(id) == NK_ADD) then
                    out = a%add(args)
                else
                    out = a%mul(args)
                end if
            case (NK_FUNC)
                allocate (args(a%nargs_of(id)))
                do k = 1, size(args)
                    args(k) = fast_node(a, a%arg_of(id, k), memo, constant_ids, &
                        constant_stems, free_known)
                end do
                if (any(args /= [(a%arg_of(id, k), k = 1, size(args))])) &
                    out = a%func(chars(a%name_of(id)), args)
            end select
        end if
        if (id <= size(memo)) memo(id) = out
    end function fast_node

    !> The number a symbol-free node stands for. A real literal computed from
    !> constants or functions, such as sqrt(2/pi), is recorded with the
    !> mnemonic of that expression, so that it gets a name.
    function constant_node(a, id, constant_ids, constant_stems) result(out)
        type(arena_t), intent(inout), target :: a
        integer, intent(in) :: id
        integer, allocatable, intent(inout) :: constant_ids(:)
        type(str_t), allocatable, intent(inout) :: constant_stems(:)
        integer :: out

        character(:), allocatable :: stem
        logical :: negative

        out = number_node(a, id)
        if (a%kind_of(out) /= NK_REAL .or. a%kind_of(id) == NK_REAL) return
        ! The name holds the magnitude: the printer takes the sign of a
        ! negative factor out and would print a new literal for the rest.
        negative = a%real_of(out) < 0.0_dp
        stem = constant_stem(a, id)
        if (negative) then
            out = a%real(-a%real_of(out))
            if (stem(1:min(4, len(stem))) == "neg_") then
                stem = stem(5:)
            else
                stem = "neg_"//stem
            end if
        end if
        if (.not. any(constant_ids == out)) then
            constant_ids = [constant_ids, out]
            constant_stems = [constant_stems, str(stem)]
        end if
        if (negative) out = a%mul([a%int(-1_int64), out])
    end function constant_node

    function constants_of(spec) result(ids)
        type(kernel_spec_t), intent(in) :: spec
        integer, allocatable :: ids(:)

        allocate (ids(0))
        if (allocated(spec%constant_ids)) ids = spec%constant_ids
    end function constants_of

    !> Value of a symbol-free node in binary64. Exact numbers round once from
    !> their exact value; functions go through the evaluator.
    recursive function real_value(a, id, defined) result(value)
        type(arena_t), intent(inout), target :: a
        integer, intent(in) :: id
        logical, intent(out) :: defined
        real(dp) :: value, part
        integer, allocatable :: args(:)
        type(expr_t) :: e
        type(binding_t) :: none
        integer :: k

        defined = .true.
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_BIG_INT, NK_BIG_RAT)
            value = exact_to_real(chars(a%exact_text_of(id)), defined)
            ! Below the smallest subnormal the nearest binary64 value is zero.
            if (.not. defined) defined = below_subnormal(chars(a%exact_text_of(id)))
            if (.not. defined) return
            if (below_subnormal(chars(a%exact_text_of(id)))) value = 0.0_dp
        case (NK_REAL)
            value = a%real_of(id)
        case (NK_ADD, NK_MUL)
            value = merge(0.0_dp, 1.0_dp, a%kind_of(id) == NK_ADD)
            do k = 1, a%nargs_of(id)
                part = real_value(a, a%arg_of(id, k), defined)
                if (.not. defined) return
                if (a%kind_of(id) == NK_ADD) then
                    value = value + part
                else
                    value = value*part
                end if
            end do
        case (NK_POW)
            value = real_value(a, a%arg_of(id, 1), defined)
            if (.not. defined) return
            part = real_value(a, a%arg_of(id, 2), defined)
            if (.not. defined) return
            if (part == aint(part) .and. abs(part) < 1024.0_dp) then
                value = value**int(part)
            else
                value = value**part
            end if
        case default
            ! Constants and functions: the evaluator, on real arguments.
            if (a%kind_of(id) == NK_FUNC) then
                allocate (args(a%nargs_of(id)))
                do k = 1, size(args)
                    part = real_value(a, a%arg_of(id, k), defined)
                    if (.not. defined) return
                    args(k) = a%real(part)
                end do
                k = a%func(chars(a%name_of(id)), args)
            else
                k = id
            end if
            e%a => a
            e%id = k
            e%generation = a%generation_value()
            value = eval_expr(e, none, defined)
        end select
    end function real_value

    !> Whether the exact rational p/q in decimal text is below 1e-330 in
    !> magnitude, judged from the digit counts.
    pure logical function below_subnormal(text)
        character(*), intent(in) :: text
        integer :: slash, digits_p, digits_q

        below_subnormal = .false.
        slash = index(text, "/")
        if (slash == 0) return
        digits_p = slash - 1
        if (text(1:1) == "-") digits_p = digits_p - 1
        digits_q = len(text) - slash
        below_subnormal = digits_p - digits_q < -330
    end function below_subnormal

    !> Mnemonic of a symbol-free expression, sqrt(2/pi) as sqrt_two_over_pi.
    function constant_stem(a, id) result(stem)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        character(:), allocatable :: stem
        type(fg_str_t), allocatable :: tokens(:)
        logical, allocatable :: known(:)

        allocate (tokens(a%size()))
        allocate (known(a%size()), source=.false.)
        stem = node_stem(a, id, tokens, known)
    end function constant_stem

    !> Whether `id` is a literal number.
    pure logical function is_number(a, id)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_REAL, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL)
            is_number = .true.
        case default
            is_number = .false.
        end select
    end function is_number

    !> Whether the value of `id` depends on no symbol. Function heads with
    !> bindings or unknown meaning count as symbols.
    recursive logical function symbol_free(a, id, known) result(free)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        !> 0 unknown, 1 free, 2 depends on a symbol, so that shared nodes are
        !> visited once; nodes newer than the cache are not cached.
        integer, intent(inout) :: known(:)
        integer :: k

        if (id <= size(known)) then
            if (known(id) /= 0) then
                free = known(id) == 1
                return
            end if
        end if
        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_REAL, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL, NK_CONST)
            free = .true.
        case (NK_ADD, NK_MUL, NK_POW, NK_FUNC)
            free = a%nargs_of(id) > 0
            do k = 1, a%nargs_of(id)
                if (.not. free) exit
                free = symbol_free(a, a%arg_of(id, k), known)
            end do
        case default
            free = .false.
        end select
        if (id <= size(known)) known(id) = merge(1, 2, free)
    end function symbol_free

    !> The value of a symbol-free node as one number: exact when it is a
    !> machine-size integer or rational, otherwise the nearest real; the node
    !> itself when it has no finite real value, as for an unknown function or i.
    function number_node(a, id) result(out)
        type(arena_t), intent(inout), target :: a
        integer, intent(in) :: id
        integer :: out
        type(expr_t) :: e
        type(binding_t) :: none
        real(dp) :: value
        logical :: defined

        out = id
        if (a%kind_of(id) == NK_INT .or. a%kind_of(id) == NK_RAT) return
        e%a => a
        e%id = id
        e%generation = a%generation_value()
        ! Exact numbers are combined exactly and rounded once, so that
        ! 10**400/(10**400 + 1) is 1.0 rather than inf/inf, and 3.0/5.0 is the
        ! binary64 number nearest 3/5 rather than 3.0*(1/5.0).
        e%id = exact_reals(a, id)
        e = tidy_numbers(e)
        select case (a%kind_of(e%id))
        case (NK_INT, NK_RAT)
            out = e%id
            return
        case default
            value = real_value(a, e%id, defined)
        end select
        if (.not. defined) return
        if (.not. ieee_is_finite(value)) return
        if (value == aint(value) .and. abs(value) < 2.0_dp**31) then
            out = a%int(int(value, int64))
        else
            out = a%real(value)
        end if
    end function number_node

    !> `id` with every real m/2**k of machine size, such as 3.0 or 0.5,
    !> replaced by the exact rational of the same value.
    recursive function exact_reals(a, id) result(out)
        type(arena_t), intent(inout) :: a
        integer, intent(in) :: id
        integer :: out, k
        integer, allocatable :: args(:)
        real(dp) :: scaled

        out = id
        select case (a%kind_of(id))
        case (NK_REAL)
            scaled = a%real_of(id)
            ! A zero keeps its sign as a real.
            if (.not. ieee_is_finite(scaled) .or. scaled == 0.0_dp) return
            do k = 0, 61
                if (abs(scaled) >= 2.0_dp**62) return
                if (scaled == aint(scaled)) then
                    out = a%rat(int(scaled, int64), 2_int64**k)
                    return
                end if
                scaled = 2*scaled
            end do
        case (NK_ADD, NK_MUL, NK_POW)
            allocate (args(a%nargs_of(id)))
            do k = 1, size(args)
                args(k) = exact_reals(a, a%arg_of(id, k))
            end do
            if (all(args == [(a%arg_of(id, k), k = 1, size(args))])) return
            select case (a%kind_of(id))
            case (NK_ADD)
                out = a%add(args)
            case (NK_MUL)
                out = a%mul(args)
            case default
                out = a%pow(args(1), args(2))
            end select
        end select
    end function exact_reals

    !> (c*rest)**n as c**n * rest**n for the symbol-free factors c of the
    !> product, zero when it has none or nothing else. c**n then becomes one
    !> number, so x/(4*pi*y) multiplies by 1/(4*pi) instead of dividing.
    function constants_out_of_power(a, product, exponent, free_known) result(out)
        type(arena_t), intent(inout), target :: a
        integer, intent(in) :: product, exponent
        integer, intent(inout) :: free_known(:)
        integer :: out, k
        integer, allocatable :: constants(:), rest(:)

        out = 0
        allocate (constants(0), rest(0))
        do k = 1, a%nargs_of(product)
            if (symbol_free(a, a%arg_of(product, k), free_known)) then
                constants = [constants, a%arg_of(product, k)]
            else
                rest = [rest, a%arg_of(product, k)]
            end if
        end do
        if (size(constants) == 0 .or. size(rest) == 0) return
        if (size(constants) > 1) constants = [a%mul(constants)]
        if (size(rest) > 1) rest = [a%mul(rest)]
        out = a%mul([a%pow(constants(1), exponent), a%pow(rest(1), exponent)])
    end function constants_out_of_power

    !> Name every temporary after the expression it holds (fortgen_mnemonic):
    !> x*y is x_y, sin(x*y) is sin_x_y. Names avoid the arguments, outputs,
    !> locals, kernel and module names, the bound replacements, `extra` and
    !> the reserved words of Fortran, C and Python. temp_prefix goes in front.
    !> A snippet's host may type its temporaries implicitly by their first
    !> letter, as `implicit real(dp) (s-t)` does, so a snippet's names start
    !> with `t_` unless temp_prefix is set.
    subroutine name_temporaries(res, roots, spec, extra)
        type(cse_result_t), intent(inout) :: res
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        type(fg_str_t), intent(in), optional :: extra(:)
        type(arena_t), pointer :: a
        type(name_pool_t) :: pool
        type(fg_str_t), allocatable :: tokens(:)
        logical, allocatable :: known(:)
        character(:), allocatable :: prefix, stem
        integer, allocatable :: label(:)
        integer :: k, j, owner

        if (res%n == 0) return
        a => roots(1)%a
        prefix = chars(spec%temp_prefix)
        if (len(prefix) == 0 .and. spec%mode == KERNEL_SNIPPET) prefix = "t_"
        call mnemonic_reserved_words(pool)
        call reserve_identifiers(pool, chars(spec%name))
        call reserve_identifiers(pool, chars(spec%module_name))
        call reserve_identifiers(pool, chars(spec%special_module))
        call reserve_identifiers(pool, chars(spec%scalar_type))
        call reserve_all(pool, spec%args)
        call reserve_all(pool, spec%arg_types)
        call reserve_all(pool, spec%outputs)
        call reserve_all(pool, spec%output_references)
        call reserve_all(pool, spec%locals)
        if (allocated(spec%bindings)) then
            do k = 1, size(spec%bindings)
                call reserve_identifiers(pool, chars(spec%bindings(k)%replacement))
            end do
        end if
        if (present(extra)) then
            do k = 1, size(extra)
                call reserve_identifiers(pool, fg_chars(extra(k)))
            end do
        end if
        do k = 1, a%size()
            if (a%kind_of(k) == NK_FUNC) call reserve_identifiers(pool, &
                chars(a%name_of(k)))
        end do

        allocate (tokens(a%size()))
        allocate (known(a%size()), source=.false.)
        ! The one root whose value needs each node, or -1 when several do.
        allocate (label(a%size()), source=0)
        do k = 1, size(roots)
            call share(roots(k)%id, k)
        end do
        ! A definition is needed by the roots that need its temporary.
        do k = res%n, 1, -1
            call share(res%definitions(k), label(res%ids(k)))
        end do
        do k = 1, res%n
            owner = label(res%ids(k))
            j = 0
            if (allocated(spec%constant_ids)) &
                j = findloc(spec%constant_ids, res%definitions(k), 1)
            if (j > 0) then
                stem = chars(spec%constant_stems(j))
                owner = 0
            else
                stem = node_stem(a, res%definitions(k), tokens, known)
            end if
            if (owner > 0) stem = mnemonic_owned(stem, root_name(spec, owner))
            res%names(k) = str(pool%claim(prefix//stem))
            tokens(res%ids(k)) = fg_str(stem)
            if (len(prefix) == 0) tokens(res%ids(k)) = fg_str(chars(res%names(k)))
            known(res%ids(k)) = .true.
        end do
    contains
        recursive subroutine share(id, by)
            integer, intent(in) :: id, by
            integer :: before, child

            before = label(id)
            if (before == 0) then
                label(id) = by
            else if (before /= by) then
                label(id) = -1
            end if
            if (label(id) == before) return
            do child = 1, a%nargs_of(id)
                call share(a%arg_of(id, child), label(id))
            end do
        end subroutine share
    end subroutine name_temporaries

    !> The output reference that root k assigns.
    function root_name(spec, k) result(name)
        type(kernel_spec_t), intent(in) :: spec
        integer, intent(in) :: k
        character(:), allocatable :: name

        name = ""
        if (allocated(spec%output_references)) then
            if (k <= size(spec%output_references)) name = chars(spec%output_references(k))
        else if (allocated(spec%outputs)) then
            if (k <= size(spec%outputs)) name = chars(spec%outputs(k))
        end if
    end function root_name

    subroutine reserve_all(pool, names)
        type(name_pool_t), intent(inout) :: pool
        type(str_t), allocatable, intent(in) :: names(:)
        integer :: k

        if (.not. allocated(names)) return
        do k = 1, size(names)
            call reserve_identifiers(pool, chars(names(k)))
        end do
    end subroutine reserve_all

    !> Every identifier in `text`, such as f and vpar in f%vpar.
    subroutine reserve_identifiers(pool, text)
        type(name_pool_t), intent(inout) :: pool
        character(*), intent(in) :: text
        integer :: first, last

        first = 1
        do while (first <= len(text))
            if (.not. identifier_start(text(first:first))) then
                first = first + 1
                cycle
            end if
            last = first
            do while (last < len(text))
                if (.not. identifier_part(text(last + 1:last + 1))) exit
                last = last + 1
            end do
            call pool%reserve(text(first:last))
            first = last + 1
        end do
    contains
        pure logical function identifier_start(c)
            character, intent(in) :: c
            identifier_start = (c >= "a" .and. c <= "z") .or. (c >= "A" .and. c <= "Z")
        end function identifier_start
        pure logical function identifier_part(c)
            character, intent(in) :: c
            identifier_part = identifier_start(c) .or. (c >= "0" .and. c <= "9") .or. &
                c == "_"
        end function identifier_part
    end subroutine reserve_identifiers

    !> Mnemonic of node `id`, from the names of the temporaries below it and
    !> the mnemonics of the other subexpressions, which are memoised.
    recursive function node_stem(a, id, tokens, known) result(stem)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        type(fg_str_t), intent(inout) :: tokens(:)
        logical, intent(inout) :: known(:)
        character(:), allocatable :: stem
        type(fg_str_t), allocatable :: parts(:)
        integer :: k, exponent

        if (known(id)) then
            stem = fg_chars(tokens(id))
            return
        end if
        select case (a%kind_of(id))
        case (NK_INT)
            stem = mnemonic_number(real(a%num_of(id), dp))
        case (NK_RAT)
            stem = mnemonic_number(real(a%num_of(id), dp)/real(a%den_of(id), dp))
        case (NK_REAL)
            stem = mnemonic_number(a%real_of(id))
        case (NK_SYM, NK_CONST)
            stem = mnemonic_token(chars(a%name_of(id)))
        case (NK_ADD, NK_MUL, NK_FUNC)
            allocate (parts(a%nargs_of(id)))
            do k = 1, size(parts)
                parts(k) = fg_str(node_stem(a, a%arg_of(id, k), tokens, known))
            end do
            select case (a%kind_of(id))
            case (NK_ADD); stem = mnemonic_sum(parts)
            case (NK_MUL); stem = mnemonic_product(parts)
            case default; stem = mnemonic_call(chars(a%name_of(id)), parts)
            end select
        case (NK_POW)
            exponent = a%arg_of(id, 2)
            stem = node_stem(a, a%arg_of(id, 1), tokens, known)
            select case (a%kind_of(exponent))
            case (NK_INT)
                stem = mnemonic_power(stem, real(a%num_of(exponent), dp), .true.)
            case (NK_RAT)
                stem = mnemonic_power(stem, real(a%num_of(exponent), dp)/ &
                    real(a%den_of(exponent), dp), .true.)
            case default
                stem = mnemonic_binary(stem, "pow", node_stem(a, exponent, tokens, &
                    known), "power")
            end select
        case default
            stem = "c"
        end select
        tokens(id) = fg_str(stem)
        known(id) = .true.
    end function node_stem

    !> recip_of(b) is the node b**(-1) for every base b of a reciprocal power
    !> reachable from the roots, and zero elsewhere.
    subroutine intern_reciprocals(roots, recip_of)
        type(expr_t), intent(in) :: roots(:)
        integer, allocatable, intent(out) :: recip_of(:)
        type(arena_t), pointer :: a
        logical, allocatable :: visited(:)
        integer, allocatable :: bases(:)
        type(expr_t) :: base, reciprocal
        integer :: k, n

        a => roots(1)%a
        allocate (visited(a%size()), source=.false.)
        allocate (bases(a%size()))
        n = 0
        do k = 1, size(roots)
            call find_bases(roots(k)%id)
        end do
        ! Interning grows the arena, so the map is sized afterwards. A repeated
        ! base interns the same node again.
        base = roots(1)
        do k = 1, n
            base%id = bases(k)
            reciprocal = base**(-1)
            bases(k) = 0
            if (a%kind_of(reciprocal%id) /= NK_POW) cycle
            if (a%arg_of(reciprocal%id, 1) /= base%id) cycle
            bases(k) = reciprocal%id
        end do
        allocate (recip_of(a%size()), source=0)
        do k = 1, n
            if (bases(k) /= 0) recip_of(a%arg_of(bases(k), 1)) = bases(k)
        end do
    contains
        recursive subroutine find_bases(id)
            integer, intent(in) :: id
            integer :: j

            if (visited(id)) return
            visited(id) = .true.
            ! A numeric reciprocal is folded by the compiler and needs no name.
            if (a%kind_of(id) == NK_POW) then
                if (is_reciprocal_power(a, id) .and. &
                    .not. is_number_node(a, reciprocal_base(a, id))) then
                    n = n + 1
                    bases(n) = reciprocal_base(a, id)
                end if
            end if
            do j = 1, a%nargs_of(id)
                call find_bases(a%arg_of(id, j))
            end do
        end subroutine find_bases
    end subroutine intern_reciprocals

    recursive subroutine count_refs(a, id, refs, bindings, recip_of)
        type(arena_t), intent(in)    :: a
        integer,       intent(in)    :: id
        integer,       intent(inout) :: refs(:)
        type(kernel_binding_t), intent(in), optional :: bindings(:)
        integer,       intent(in)    :: recip_of(:)
        integer :: k, reciprocal

        reciprocal = hoisted_reciprocal(a, id, recip_of)
        if (reciprocal > 0) then
            ! b**(-n) prints as r**n with r = b**(-1), so every use is a use
            ! of r and none of b.
            refs(id) = refs(id) + 1
            call count_refs(a, reciprocal, refs, bindings, recip_of)
            return
        end if
        refs(id) = refs(id) + 1
        ! Recurse only the first time. Hash-consing means the subtree below a
        ! shared node is identical on every visit, so descending again would
        ! inflate the counts of everything beneath it.
        if (refs(id) > 1) then
            ! Unless hoisted, a reciprocal power is never named: every use
            ! prints as a division by its base, so a shared reciprocal shares
            ! its base.
            if (is_reciprocal_power(a, id)) then
                if (recip_of(a%arg_of(id, 1)) /= id) &
                    refs(a%arg_of(id, 1)) = refs(a%arg_of(id, 1)) + 1
            else if (is_negated_product(a, id)) then
                ! A sum prints s*(-c) as "- c*s" without the product's name,
                ! so a shared negation shares s.
                refs(a%arg_of(id, 1)) = refs(a%arg_of(id, 1)) + 1
            end if
            return
        end if
        if (binding_omits_arguments(a, id, bindings)) return
        do k = 1, a%nargs_of(id)
            call count_refs(a, a%arg_of(id, k), refs, bindings, recip_of)
        end do
    end subroutine count_refs

    !> The node b**(-1) standing for the reciprocal power `id` = b**(-n),
    !> n > 1, or zero.
    pure function hoisted_reciprocal(a, id, recip_of) result(reciprocal)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id, recip_of(:)
        integer                   :: reciprocal

        reciprocal = 0
        if (a%kind_of(id) /= NK_POW) return
        if (.not. is_reciprocal_power(a, id)) return
        reciprocal = recip_of(reciprocal_base(a, id))
        if (reciprocal == id) reciprocal = 0
    end function hoisted_reciprocal

    !> A product of unit factors and one hoisted reciprocal power prints as
    !> that reciprocal's temporary alone, so naming it would only copy it.
    pure function unit_times_hoisted(a, id, recip_of) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id, recip_of(:)
        logical                   :: yes
        integer :: k, child, hoisted

        yes = .false.
        if (a%kind_of(id) /= NK_MUL) return
        hoisted = 0
        do k = 1, a%nargs_of(id)
            child = a%arg_of(id, k)
            if (a%kind_of(child) == NK_INT) then
                if (a%num_of(child) == 1_int64) cycle
            end if
            if (a%kind_of(child) /= NK_POW) return
            if (.not. is_reciprocal_power(a, child)) return
            if (recip_of(reciprocal_base(a, child)) == 0) return
            hoisted = hoisted + 1
        end do
        yes = hoisted == 1
    end function unit_times_hoisted

    !> A reciprocal power whose base has no hoisted reciprocal prints as a
    !> division, as without hoisting, so a temporary for it would be dead.
    pure function unhoisted_reciprocal(a, id, recip_of) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id, recip_of(:)
        logical                   :: yes

        yes = .false.
        if (a%kind_of(id) /= NK_POW) return
        if (.not. is_reciprocal_power(a, id)) return
        yes = recip_of(reciprocal_base(a, id)) == 0
    end function unhoisted_reciprocal

    pure logical function is_number_node(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id

        select case (a%kind_of(id))
        case (NK_INT, NK_RAT, NK_REAL, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL)
            yes = .true.
        case default
            yes = .false.
        end select
    end function is_number_node

    !> The base b of the reciprocal power `id` = b**(-n), also when written
    !> (b**m)**(-k); the printer applies the same rule.
    pure function reciprocal_base(a, id) result(base)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer                   :: base
        integer :: e_id

        base = a%arg_of(id, 1)
        if (a%kind_of(base) /= NK_POW) return
        e_id = a%arg_of(base, 2)
        if (a%kind_of(e_id) /= NK_INT) return
        if (a%num_of(e_id) <= 0_int64 .or. a%num_of(e_id) > 1024_int64) return
        if (-a%num_of(a%arg_of(id, 2)) > 1024_int64) return
        base = a%arg_of(base, 1)
    end function reciprocal_base

    recursive subroutine collect(a, id, refs, emitted, res, prefix, level, threshold, &
            bindings, recip_of, hoist, always)
        type(arena_t),      intent(in)    :: a
        integer,            intent(in)    :: id
        integer,            intent(in)    :: refs(:)
        logical,            intent(inout) :: emitted(:)
        type(cse_result_t), intent(inout) :: res
        character(*),       intent(in)    :: prefix
        integer,            intent(in)    :: level, threshold
        type(kernel_binding_t), intent(in), optional :: bindings(:)
        integer,            intent(in)    :: recip_of(:)
        logical,            intent(in)    :: hoist
        integer,            intent(in)    :: always(:)
        integer :: k, reciprocal

        if (emitted(id)) return
        emitted(id) = .true.

        reciprocal = hoisted_reciprocal(a, id, recip_of)
        if (reciprocal > 0) then
            call collect(a, reciprocal, refs, emitted, res, prefix, level, &
                threshold, bindings, recip_of, hoist, always)
        else if (.not. binding_omits_arguments(a, id, bindings)) then
            do k = 1, a%nargs_of(id)
                call collect(a, a%arg_of(id, k), refs, emitted, res, prefix, level, &
                    threshold, bindings, recip_of, hoist, always)
            end do
        end if

        if (any(always == id) .or. (refs(id) > 1 .and. &
            worth_naming(a, id, level, threshold, hoist) .and. &
            .not. unit_times_hoisted(a, id, recip_of) .and. &
            .not. unhoisted_reciprocal(a, id, recip_of))) then
            res%n = res%n + 1
            res%ids(res%n) = id
            res%names(res%n) = str(prefix//chars(str(res%n)))
        end if
    end subroutine collect

    !> Compound nodes only. Naming a symbol or a literal would cost a line and
    !> save nothing.
    !>
    !> Reciprocal powers are excluded too. The printer renders x**(-1) as a
    !> division rather than as a power, so a temporary holding one is never
    !> referenced and becomes a dead store -- computed, declared, and unused.
    !> With `hoist`, the printer reuses a named reciprocal power, so it is
    !> worth naming like any other power.
    pure function worth_naming(a, id, level, threshold, hoist) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        integer,       intent(in) :: level, threshold
        logical,       intent(in) :: hoist
        logical                   :: yes
        integer :: k
        yes = .false.
        if (level == CSE_NONE) return
        k = a%kind_of(id)
        yes = k == NK_ADD .or. k == NK_MUL .or. k == NK_POW .or. k == NK_FUNC
        if (k == NK_POW .and. .not. hoist) yes = .not. is_reciprocal_power(a, id)
        if (.not. yes) return
        if (level == CSE_THRESHOLDED) then
            if (rematerialization_cost(a, id) < threshold) yes = .false.
        end if
    end function worth_naming

    !> Count the work needed to recompute one occurrence of a node's tree.
    !> Shared descendants are intentionally charged again: rematerialisation
    !> is the choice to spend ALU work to shorten a live range.
    pure recursive function rematerialization_cost(a, id) result(cost)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        integer :: cost, k, kind

        cost = 0
        kind = a%kind_of(id)
        select case (kind)
        case (NK_INT)
            return
        case (NK_RAT)
            if (a%den_of(id) /= 1_int64) cost = 1
        case (NK_ADD, NK_MUL)
            cost = max(0, a%nargs_of(id) - 1)
        case (NK_POW, NK_FUNC)
            cost = 1
        case default
            return
        end select
        do k = 1, a%nargs_of(id)
            cost = cost + rematerialization_cost(a, a%arg_of(id, k))
        end do
    end function rematerialization_cost

    !> s*(-c), a product of one factor and a negative integer.
    pure function is_negated_product(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes
        integer :: c_id
        yes = .false.
        if (a%kind_of(id) /= NK_MUL) return
        if (a%nargs_of(id) /= 2) return
        c_id = a%arg_of(id, 2)
        if (a%kind_of(c_id) /= NK_INT) return
        yes = a%num_of(c_id) < 0_int64
    end function is_negated_product

    !> A power whose exponent is a negative integer, which the printer emits as
    !> a division.
    pure function is_reciprocal_power(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer,       intent(in) :: id
        logical                   :: yes
        integer :: e_id
        yes = .false.
        ! Callers pass any shared node: only a power has an exponent to read.
        if (a%kind_of(id) /= NK_POW) return
        e_id = a%arg_of(id, 2)
        if (a%kind_of(e_id) /= NK_INT) return
        yes = a%num_of(e_id) < 0_int64
    end function is_reciprocal_power

    !> The assignment statements: every temporary, then every output.
    recursive function emit_statements(roots, spec_in, res, ok, prechecked, real64_alias) result(s)
        type(expr_t),       intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec_in
        type(cse_result_t), intent(in) :: res
        logical, intent(out), optional :: ok
        logical, intent(in), optional :: prechecked
        character(*), intent(in), optional :: real64_alias
        type(str_t)                    :: s

        type(strbuf_t)  :: b
        type(dialect_t) :: d
        type(expr_t)    :: tmp
        type(arena_t), target :: mapped_arena
        type(expr_t), allocatable :: mapped_roots(:)
        type(kernel_spec_t) :: mapped_spec
        type(str_t), allocatable :: original_names(:), emitted_names(:)
        type(str_t), allocatable :: check_names(:)
        logical, allocatable :: changed_names(:)
        character(:), allocatable :: message
        integer :: k, j, first_temporary
        logical :: valid, needs_check
        type(kernel_spec_t) :: spec

        spec = spec_in
        if (.not. allocated(spec%bindings)) call active_bindings(spec%bindings)
        if (spec%ordered_output_dependencies) then
            if (spec%cse_level /= CSE_NONE .or. res%n /= 0) then
                if (present(ok)) ok = .false.
                s = str("")
                return
            end if
            needs_check = .true.
            if (present(prechecked)) then
                if (.not. prechecked) then
                    if (present(ok)) ok = .false.
                    s = str("")
                    return
                end if
                needs_check = .false.
            end if
            if (needs_check) then
                call prepare_fortran_kernel(roots, spec, mapped_arena, mapped_roots, &
                    mapped_spec, original_names, emitted_names, changed_names, &
                    valid, message)
                if (.not. valid) then
                    if (present(ok)) ok = .false.
                    s = str("")
                    return
                end if
                s = emit_statements(mapped_roots, mapped_spec, res, ok, &
                    prechecked=.true., real64_alias=real64_alias)
                return
            end if
        end if

        d = dialect(DIA_FORTRAN)
        d%rational_literals = .not. spec%exact
        if (spec%precision == PRECISION_REAL32 .or. &
            spec%precision == PRECISION_MIXED) then
            d%real_suffix = str("_real32")
            d%int_real_suffix = str(".0_real32")
        else
            d%real_suffix = str("_dp")
            d%int_real_suffix = str(".0_dp")
            if (present(real64_alias)) then
                d%real_suffix = str("_"//real64_alias)
                d%int_real_suffix = str(".0_"//real64_alias)
            end if
        end if
        if (present(prechecked)) then
            valid = prechecked
        else
            call kernel_check_names(spec, check_names)
            valid = fortran_roots_representable(roots, check_names, spec%bindings, &
                complex_values=complex_scalar_type(spec))
        end if
        if (present(ok)) ok = valid
        if (.not. valid) then
            s = str("")
            return
        end if

        if (has_locals(spec)) then
            ! A temporary may read a local, so it follows the local's root.
            first_temporary = 1
            do k = 1, size(roots)
                do j = first_temporary, res%root_end(k)
                    call append_temporary(j)
                end do
                first_temporary = res%root_end(k) + 1
                call append_assignment(b, chars(spec%output_references(k)), &
                    chars(print_expr_sub(roots(k), d, &
                    res%ids(1:res%n), res%names(1:res%n), &
                    prechecked=.true., bindings=spec%bindings)))
            end do
            s = b%to_str()
            return
        end if

        do k = 1, res%n
            call append_temporary(k)
        end do

        do k = 1, size(roots)
            if (allocated(spec%output_references)) then
                call append_assignment(b, chars(spec%output_references(k)), &
                    chars(print_expr_sub(roots(k), d, &
                    res%ids(1:res%n), res%names(1:res%n), &
                    prechecked=.true., bindings=spec%bindings)))
            else
                call append_assignment(b, chars(spec%outputs(k)), &
                    chars(print_expr_sub(roots(k), d, &
                    res%ids(1:res%n), res%names(1:res%n), &
                    prechecked=.true., bindings=spec%bindings)))
            end if
        end do

        s = b%to_str()

    contains

        subroutine append_temporary(k)
            integer, intent(in) :: k

            tmp%a => roots(1)%a
            tmp%id = res%definitions(k)
            tmp%generation = roots(1)%generation
            ! Each temporary may refer to earlier temporaries but not to itself,
            ! so the substitution table is truncated to what precedes it.
            call append_assignment(b, chars(res%names(k)), &
                chars(print_expr_sub(tmp, d, &
                res%ids(1:k - 1), &
                res%names(1:k - 1), prechecked=.true., &
                bindings=spec%bindings, quotient=.true.)))
        end subroutine append_temporary
    end function emit_statements

    pure function has_locals(spec) result(yes)
        type(kernel_spec_t), intent(in) :: spec
        logical :: yes

        yes = .false.
        if (allocated(spec%locals)) yes = size(spec%locals) > 0
    end function has_locals

    !> One assignment, wrapped to the line limit.
    subroutine append_assignment(b, lhs, rhs)
        type(strbuf_t), intent(inout) :: b
        character(*),   intent(in)    :: lhs, rhs
        call append_wrapped(b, "    "//lhs//" = "//rhs)
    end subroutine append_assignment

    !> Emit a statement, breaking it across continuation lines when it exceeds
    !> the limit.
    !>
    !> Breaks are placed at operators and argument separators, never inside a
    !> name or a numeric literal -- splitting `1.0e-8_dp` would change its
    !> value, and splitting an identifier would not compile.
    subroutine append_wrapped(b, text)
        type(strbuf_t), intent(inout) :: b
        character(*),   intent(in)    :: text
        integer :: start, cut, n
        character(:), allocatable :: continuation

        n = len(text)
        start = 1
        ! A directive continues on a line that repeats its sentinel.
        continuation = "        "
        if (index(adjustl(text), "!$omp") == 1) then
            continuation = repeat(" ", len(text) - len_trim(adjustl(text)))//"!$omp& "
        else if (index(adjustl(text), "!$acc") == 1) then
            continuation = repeat(" ", len(text) - len_trim(adjustl(text)))//"!$acc& "
        end if

        do while (n - start + 1 > LINE_LIMIT)
            cut = last_break(text, start, start + LINE_LIMIT - 1)
            if (cut <= start) exit ! nowhere safe to break; emit long
            call b%append(text(start:cut))
            call b%append(" &")
            call b%newline()
            call b%append(continuation)
            start = cut + 1
            if (start <= n) then
                if (text(start:start) == " ") start = start + 1
            end if
        end do

        call b%append(text(start:n))
        call b%newline()
    end subroutine append_wrapped

    !> Rightmost position in [from, to] after which a break is safe.
    pure function last_break(text, from, to) result(cut)
        character(*), intent(in) :: text
        integer,      intent(in) :: from, to
        integer                  :: cut
        integer :: k
        character :: c

        cut = 0
        do k = to, from + 1, -1
            c = text(k:k)
            if (c == "+" .or. c == "-" .or. c == "*" .or. c == "/" .or. &
                c == "," .or. c == ")") then
                ! The exponentiation operator is one two-character token.
                ! Never place a continuation between its two asterisks.
                if (c == "*" .and. ((k > from .and. text(k - 1:k - 1) == "*") .or. &
                    (k < len(text) .and. text(k + 1:k + 1) == "*"))) cycle
                ! A sign belonging to an exponent is part of the literal.
                if ((c == "+" .or. c == "-") .and. k > from) then
                    if (is_exponent_sign(text, k)) cycle
                end if
                cut = k
                return
            end if
        end do
    end function last_break

    !> True when this + or - is the sign of a floating-point exponent, as in
    !> 1.0e-8. Breaking there would silently change the constant.
    pure function is_exponent_sign(text, k) result(yes)
        character(*), intent(in) :: text
        integer,      intent(in) :: k
        logical                  :: yes
        character :: prev
        yes = .false.
        if (k <= 1) return
        prev = text(k - 1:k - 1)
        yes = prev == "e" .or. prev == "E" .or. prev == "d" .or. prev == "D"
    end function is_exponent_sign

    !> A complete kernel: banner, subroutine header, declarations, body.
    function emit_kernel(roots, spec_in, ok, cost_record, message) result(s)
        type(expr_t),        intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec_in
        logical, intent(out), optional :: ok
        type(str_t), intent(out), optional :: cost_record
        character(:), allocatable, intent(out), optional :: message
        type(str_t)                     :: s

        type(strbuf_t)     :: b, body
        type(cse_result_t) :: res
        type(arena_t), target :: mapped_arena
        type(expr_t), allocatable :: mapped_roots(:)
        type(kernel_spec_t) :: mapped_spec
        type(str_t), allocatable :: original_names(:), emitted_names(:), check_names(:)
        logical, allocatable :: changed_names(:)
        logical :: valid, emit_openmp, emit_openacc
        character(:), allocatable :: diagnostic, array_name, statements, kind_alias
        integer :: k, j
        type(kernel_spec_t) :: spec

        spec = spec_in
        if (.not. allocated(spec%bindings)) call active_bindings(spec%bindings)
        if (spec%target == TARGET_METAL_VALUE) then
            s = str("")
            if (present(ok)) ok = .false.
            if (present(message)) message = "kernel emitter: Metal target requires Metal emitter"
            if (present(cost_record)) cost_record = str("")
            return
        end if
        call prepare_fortran_kernel(roots, spec, mapped_arena, mapped_roots, &
            mapped_spec, original_names, emitted_names, changed_names, valid, &
            diagnostic)
        if (present(message)) message = diagnostic
        if (valid .and. (spec%precision == PRECISION_REAL32 .or. &
            spec%precision == PRECISION_MIXED)) then
            call kernel_check_names(mapped_spec, check_names)
            valid = fortran_roots_representable_kind(mapped_roots, real32, &
                check_names, mapped_spec%bindings)
        end if
        if (present(ok)) ok = valid
        if (present(cost_record)) cost_record = str("")
        if (.not. valid) then
            ! a caller that does not ask for ok would write an empty kernel
            if (.not. present(ok)) then
                if (.not. allocated(diagnostic)) diagnostic = ""
                if (len(diagnostic) == 0) diagnostic = "a value is not representable in real32"
                error stop "emit_kernel refused " // chars(spec%name) // ": " // diagnostic
            end if
            s = str("")
            return
        end if
        if (.not. target_is_valid(mapped_spec%target)) then
            error stop "invalid kernel target"
        end if
        if (.not. precision_is_valid(mapped_spec%precision)) then
            error stop "invalid kernel precision"
        end if
        if (mapped_spec%precision /= PRECISION_REAL64 .and. &
            len(chars(mapped_spec%scalar_type)) > 0) then
            error stop "precision choice cannot be combined with scalar_type"
        end if
        if (mapped_spec%cse_level < CSE_NONE .or. mapped_spec%cse_level > CSE_FULL) then
            error stop "invalid kernel CSE level"
        end if
        if (mapped_spec%remat_threshold < 0) then
            error stop "negative rematerialisation threshold"
        end if
        call target_directives(mapped_spec%target, mapped_spec%openmp_declare_target, &
            mapped_spec%openacc_routine_seq, emit_openmp, emit_openacc)
        if (present(cost_record)) cost_record = emit_cost_record(roots)

        if (emit_openmp) then
            if (len(chars(mapped_spec%module_name)) == 0) then
                error stop "OpenMP device emission requires module_name"
            end if
        end if
        if (allocated(mapped_spec%arg_shapes)) then
            if (size(mapped_spec%arg_shapes) /= size(mapped_spec%args)) then
                error stop "arg_shapes must match args"
            end if
        end if
        if (allocated(mapped_spec%arg_types)) then
            if (size(mapped_spec%arg_types) /= size(mapped_spec%args)) then
                error stop "arg_types must match args"
            end if
            do k = 1, size(mapped_spec%arg_types)
                if (len_trim(chars(mapped_spec%arg_types(k))) == 0) then
                    error stop "arg_types entries must not be empty"
                end if
            end do
        end if
        if (allocated(mapped_spec%arg_intents)) then
            if (size(mapped_spec%arg_intents) /= size(mapped_spec%args)) then
                error stop "arg_intents must match args"
            end if
            do k = 1, size(mapped_spec%arg_intents)
                if (chars(mapped_spec%arg_intents(k)) /= "in" .and. &
                    chars(mapped_spec%arg_intents(k)) /= "inout") then
                    error stop "arg_intents entries must be in or inout"
                end if
            end do
        end if
        if (allocated(mapped_spec%output_shapes)) then
            if (size(mapped_spec%output_shapes) /= size(mapped_spec%outputs)) then
                error stop "output_shapes must match outputs"
            end if
        end if
        if (allocated(mapped_spec%output_references)) then
            if (size(mapped_spec%output_references) /= size(mapped_roots)) then
                error stop "output_references must match expressions"
            end if
        else if (size(mapped_spec%outputs) /= size(mapped_roots)) then
            error stop "outputs must match expressions without output_references"
        end if
        if (mapped_spec%elemental_procedure) then
            if (allocated(mapped_spec%arg_shapes) .or. &
                allocated(mapped_spec%output_shapes)) then
                error stop "elemental procedures require scalar arguments"
            end if
        end if

        call plan_temporaries(mapped_roots, mapped_spec, res)
        if (.not. mapped_spec%array_temporaries) &
            call name_temporaries(res, mapped_roots, mapped_spec)

        if (has_locals(mapped_spec)) then
            do k = 1, res%n
                if (any([(same_fortran_name(chars(res%names(k)), &
                    chars(mapped_spec%locals(j))), j=1, size(mapped_spec%locals))])) then
                    if (present(ok)) ok = .false.
                    if (present(message)) message = &
                        "kernel emitter: local collides with a temporary: "// &
                        chars(res%names(k))
                    s = str("")
                    return
                end if
            end do
        end if

        if (mapped_spec%array_temporaries .and. res%n > 0) then
            array_name = temporary_array_name(mapped_spec)
            valid = .not. same_fortran_name(array_name, chars(mapped_spec%name))
            if (mapped_spec%precision /= PRECISION_REAL64) then
                if (same_fortran_name(array_name, "real32")) valid = .false.
            end if
            if (mapped_spec%precision == PRECISION_MIXED) then
                if (same_fortran_name(array_name, "real64")) valid = .false.
            end if
            do k = 1, size(mapped_spec%args)
                if (same_fortran_name(array_name, chars(mapped_spec%args(k)))) &
                    valid = .false.
            end do
            do k = 1, size(mapped_spec%outputs)
                if (same_fortran_name(array_name, chars(mapped_spec%outputs(k)))) &
                    valid = .false.
            end do
            if (.not. valid) then
                if (.not. present(ok)) error stop "emit_kernel refused " // &
                    chars(spec%name) // ": temporary array name collides with a " // &
                    "procedure, argument or kind"
                ok = .false.
                if (present(message)) message = &
                    "temporary array name collides with a procedure, argument or kind"
                s = str("")
                return
            end if
            do k = 1, res%n
                res%names(k) = str(array_name//"("//chars(str(k))//")")
            end do
        end if

        ! The statements are printed once, and the check reads the same text
        ! that the kernel contains.
        if (mapped_spec%mode == KERNEL_SNIPPET) then
            statements = chars(emit_statements(mapped_roots, mapped_spec, res, &
                prechecked=.true.))
        else
            kind_alias = "dp"
            if (mapped_spec%precision == PRECISION_REAL64) &
                kind_alias = real64_kind_alias(mapped_spec, res)
            statements = chars(emit_statements(mapped_roots, mapped_spec, res, &
                prechecked=.true., real64_alias=kind_alias))
        end if
        if (statements_checkable(mapped_spec)) then
            call check_printed(roots, mapped_spec, statements, original_names, &
                emitted_names, changed_names, valid, diagnostic)
            if (.not. valid) then
                if (.not. present(ok)) error stop "emit_kernel refused " // &
                    chars(spec%name) // ": " // diagnostic
                ok = .false.
                if (present(message)) message = diagnostic
                s = str("")
                return
            end if
        end if

        call append_banner(b, mapped_spec, original_names, emitted_names, changed_names)

        if (mapped_spec%mode == KERNEL_SNIPPET) then
            ! Bare statements over host-scope names. No header, no declarations:
            ! the including scope owns them.
            call b%append(statements)
            s = b%to_str()
            return
        end if

        if (len(chars(mapped_spec%module_name)) > 0) then
            call b%append("module ")
            call b%append(chars(mapped_spec%module_name))
            call b%newline()
            call b%append("    implicit none")
            call b%newline()
            call b%append("    private")
            call b%newline()
            call b%append("    public :: ")
            call b%append(chars(mapped_spec%name))
            call b%newline()
            call b%append("contains")
            call b%newline()
            call b%newline()
            call append_subroutine(body, mapped_roots, mapped_spec, res, &
                emit_openmp, emit_openacc, statements)
            call append_indented(b, chars(body%to_str()))
            call b%newline()
            call b%append("end module ")
            call b%append(chars(mapped_spec%module_name))
            call b%newline()
        else
            call append_subroutine(b, mapped_roots, mapped_spec, res, &
                emit_openmp, emit_openacc, statements)
        end if

        s = b%to_str()
    end function emit_kernel

    !> Fortran source of subroutine `name` that computes `values` from the
    !> symbols `args` into the outputs named in `outputs`, separated by blanks.
    !> `exact` keeps the expressions as written instead of the fastest form.
    !> The header names `generator`, by default the running program. A kernel
    !> that cannot be emitted stops with the reason.
    function kernel(name, values, args, outputs, exact, generator) result(source)
        character(*), intent(in) :: name, outputs
        type(expr_t), intent(in) :: values(:), args(:)
        logical, intent(in), optional :: exact
        character(*), intent(in), optional :: generator
        character(:), allocatable :: source
        type(kernel_spec_t) :: spec
        character(4096) :: program_path
        integer :: k, slash

        spec%name = str(name)
        allocate (spec%args(size(args)))
        do k = 1, size(args)
            if (args(k)%kind() /= NK_SYM) error stop "kernel " // name // &
                ": argument " // itoa(k) // " is not a symbol"
            spec%args(k) = args(k)%name()
        end do
        spec%outputs = words(outputs)
        if (size(spec%outputs) /= size(values)) error stop "kernel " // name // &
            ": " // itoa(size(values)) // " values but " // &
            itoa(size(spec%outputs)) // " output names"
        if (present(exact)) spec%exact = exact
        if (present(generator)) then
            spec%generator = str(generator)
        else
            call get_command_argument(0, program_path)
            slash = index(program_path, "/", back=.true.)
            spec%generator = str(trim(program_path(slash + 1:)))
        end if
        source = chars(emit_kernel(values, spec))
    end function kernel

    !> Batch form of `emit_kernel` over FortGen's batch layout:
    !> `name_batch(batch_n, groups..., uniforms...)` passes the group columns
    !> to the internal procedure `name_columns`, which takes one rank-one
    !> dummy per varying argument and output and evaluates the leaf's
    !> statements in its loop over the points. The loop contains no call, and
    !> distinct dummies cannot alias, so compilers vectorise it at their
    !> default settings. `threaded` runs the loop on a thread team; leave it
    !> off when the caller is inside its own parallel region.
    function emit_kernel_batch(roots, spec_in, layout, ok, message, threaded) result(s)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec_in
        type(batch_layout_t), intent(in) :: layout
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        logical, intent(in), optional :: threaded
        type(str_t) :: s

        type(strbuf_t) :: b, body, header
        type(cse_result_t) :: res
        type(arena_t), target :: mapped_arena
        type(expr_t), allocatable :: mapped_roots(:)
        type(kernel_spec_t) :: mapped_spec, spec
        type(str_t), allocatable :: original_names(:), emitted_names(:), check_names(:)
        type(str_t), allocatable :: varying(:), loads(:)
        logical, allocatable :: changed_names(:)
        character(:), allocatable :: name, inner, kind_alias, input_type, output_type, pure_prefix
        character(:), allocatable :: prefix, statements
        integer :: k, j, g, n_varying
        logical :: team

        s = str("")
        ok = .false.
        team = .false.
        if (present(threaded)) team = threaded
        spec = spec_in
        if (.not. allocated(spec%bindings)) call active_bindings(spec%bindings)
        message = "kernel emitter: batch kernels take scalar real arguments and outputs"
        if (allocated(spec%arg_shapes) .or. allocated(spec%output_shapes) .or. &
            allocated(spec%output_references) .or. allocated(spec%arg_types) .or. &
            allocated(spec%arg_intents) .or. has_locals(spec) .or. &
            len(chars(spec%scalar_type)) > 0 .or. spec%array_temporaries .or. &
            spec%mode /= KERNEL_SUBROUTINE .or. spec%ordered_output_dependencies) return
        message = "kernel emitter: batch kernels need a host Fortran target"
        if (spec%target /= TARGET_DEFAULT .and. spec%target /= TARGET_FORTRAN_CPU) return
        message = "kernel emitter: name is too long for the _columns suffix"
        if (len(chars(spec%name)) + 8 > 63) return
        call prepare_fortran_kernel(roots, spec, mapped_arena, mapped_roots, mapped_spec, &
            original_names, emitted_names, changed_names, ok, message)
        if (.not. ok) return
        ok = .false.
        if (mapped_spec%precision == PRECISION_REAL32 .or. &
            mapped_spec%precision == PRECISION_MIXED) then
            call kernel_check_names(mapped_spec, check_names)
            if (.not. fortran_roots_representable_kind(mapped_roots, real32, &
                check_names, mapped_spec%bindings)) then
                message = "kernel emitter: roots are not representable in real32"
                return
            end if
        end if
        name = chars(mapped_spec%name)//"_batch"
        inner = chars(mapped_spec%name)//"_columns"
        call validate_batch_layout(layout, [(fg_str(chars(mapped_spec%args(k))), &
            k = 1, size(mapped_spec%args))], [(fg_str(chars(mapped_spec%outputs(k))), &
            k = 1, size(mapped_spec%outputs))], &
            [character(len=64) :: "batch_n", "batch_i", "batch_lo", "batch_hi", name, inner], &
            ok, message)
        if (.not. ok) return
        ok = .false.
        n_varying = count(layout%arg_group /= 0)
        do k = 1, size(mapped_spec%args) + size(mapped_spec%outputs)
            if (k <= size(mapped_spec%args)) then
                prefix = chars(mapped_spec%args(k))
            else
                prefix = chars(mapped_spec%outputs(k - size(mapped_spec%args)))
            end if
            if (same_fortran_name(prefix, "batch_n") .or. &
                same_fortran_name(prefix, "batch_i") .or. &
                same_fortran_name(prefix, "batch_lo") .or. &
                same_fortran_name(prefix, "batch_hi") .or. column_name(prefix)) then
                message = "kernel emitter: name is reserved by the batch loop: "//prefix
                return
            end if
        end do

        call plan_temporaries(mapped_roots, mapped_spec, res)
        call name_temporaries(res, mapped_roots, mapped_spec, &
            [fg_str("batch_n"), fg_str("batch_i"), fg_str(name), fg_str(inner), &
            layout%names])
        do k = 1, res%n
            if (column_name(chars(res%names(k)))) then
                message = "kernel emitter: temporary prefix collides with batch columns"
                return
            end if
        end do
        kind_alias = "dp"
        if (mapped_spec%precision == PRECISION_REAL64) &
            kind_alias = real64_kind_alias(mapped_spec, res)
        if (mapped_spec%precision == PRECISION_REAL64) then
            input_type = "real("//kind_alias//")"
            output_type = input_type
        else
            input_type = "real(real32)"
            output_type = "real(real32)"
            if (mapped_spec%precision == PRECISION_MIXED) output_type = "real(real64)"
        end if
        pure_prefix = ""
        if (mapped_spec%pure_procedure) pure_prefix = "pure "

        ! The statements read each varying argument from a local scalar of its
        ! own name and write each output to its column dummy fs_o<k>.
        allocate (mapped_spec%output_references(size(mapped_spec%outputs)))
        do k = 1, size(mapped_spec%outputs)
            mapped_spec%output_references(k) = str("fs_o"//chars(str(k))//"(batch_i)")
        end do
        statements = chars(emit_statements(mapped_roots, mapped_spec, res, &
            prechecked=.true., real64_alias=kind_alias))
        deallocate (mapped_spec%output_references)

        call append_banner(b, mapped_spec, original_names, emitted_names, changed_names)
        if (len(chars(mapped_spec%module_name)) > 0) then
            call b%append("module "//chars(mapped_spec%module_name))
            call b%newline()
            call b%append("    implicit none")
            call b%newline()
            call b%append("    private")
            call b%newline()
            call b%append("    public :: "//name)
            call b%newline()
            call b%append("contains")
            call b%newline()
            call b%newline()
        end if

        if (team) then
            call header%append("subroutine "//name//"(batch_n")
        else
            call header%append(pure_prefix//"subroutine "//name//"(batch_n")
        end if
        do g = 1, size(layout%names)
            call header%append(", "//fg_chars(layout%names(g)))
        end do
        do j = 1, size(mapped_spec%args)
            if (layout%arg_group(j) == 0) call header%append(", "//chars(mapped_spec%args(j)))
        end do
        call header%append(")")
        call append_wrapped(body, chars(header%to_str()))
        call append_kind_use(body, mapped_spec%precision, kind_alias)
        call append_special_use(body, mapped_roots, res, mapped_spec)
        call body%append("    implicit none")
        call body%newline()
        call body%append("    integer, intent(in) :: batch_n")
        call body%newline()
        do g = 1, size(layout%names)
            call header%reset()
            if (layout%roles(g) == GROUP_INPUT) then
                call header%append("    "//input_type//", intent(in) :: ")
            else
                call header%append("    "//output_type//", intent(out) :: ")
            end if
            call header%append(fg_chars(layout%names(g))//"(batch_n")
            if (layout%widths(g) > 0) call header%append(", "//chars(str(layout%widths(g))))
            call header%append(")")
            call append_wrapped(body, chars(header%to_str()))
        end do
        do j = 1, size(mapped_spec%args)
            if (layout%arg_group(j) /= 0) cycle
            call body%append("    "//input_type//", intent(in) :: "//chars(mapped_spec%args(j)))
            call body%newline()
        end do
        if (team) then
            ! Threads take disjoint blocks of rows; each block runs the pure
            ! column kernel.
            call body%append("    integer :: batch_lo, batch_hi")
            call body%newline()
            call body%newline()
            call header%reset()
            call header%append("    !$omp parallel do schedule(static) default(none) "// &
                "private(batch_hi) shared(batch_n")
            do g = 1, size(layout%names)
                call header%append(", "//fg_chars(layout%names(g)))
            end do
            do j = 1, size(mapped_spec%args)
                if (layout%arg_group(j) == 0) call header%append(", "// &
                    chars(mapped_spec%args(j)))
            end do
            call header%append(")")
            call append_wrapped(body, chars(header%to_str()))
            call body%append("    do batch_lo = 1, batch_n, 1024")
            call body%newline()
            call body%append("        batch_hi = min(batch_n, batch_lo + 1023)")
            call body%newline()
            call append_inner_call("        ", "batch_hi - batch_lo + 1", "batch_lo:batch_hi")
            call body%append("    end do")
            call body%newline()
            call body%append("    !$omp end parallel do")
            call body%newline()
        else
            call body%newline()
            ! Columns of a group are contiguous sections and pass without a copy.
            call append_inner_call("    ", "batch_n", ":")
        end if
        call body%newline()
        call body%append("contains")
        call body%newline()
        call body%newline()

        call header%reset()
        call header%append("    "//pure_prefix//"subroutine "//inner//"(batch_n")
        do j = 1, size(mapped_spec%args)
            if (layout%arg_group(j) == 0) then
                call header%append(", "//chars(mapped_spec%args(j)))
            else
                call header%append(", fs_a"//chars(str(j)))
            end if
        end do
        do k = 1, size(mapped_spec%outputs)
            call header%append(", fs_o"//chars(str(k)))
        end do
        call header%append(")")
        call append_wrapped(body, chars(header%to_str()))
        call body%append("        integer, intent(in) :: batch_n")
        call body%newline()
        allocate (varying(n_varying), loads(n_varying))
        n_varying = 0
        do j = 1, size(mapped_spec%args)
            if (layout%arg_group(j) == 0) then
                call body%append("        "//input_type//", intent(in) :: "// &
                    chars(mapped_spec%args(j)))
            else
                n_varying = n_varying + 1
                varying(n_varying) = mapped_spec%args(j)
                loads(n_varying) = str("fs_a"//chars(str(j)))
                call body%append("        "//input_type//", intent(in) :: fs_a"// &
                    chars(str(j))//"(batch_n)")
            end if
            call body%newline()
        end do
        do k = 1, size(mapped_spec%outputs)
            call body%append("        "//output_type//", intent(out) :: fs_o"// &
                chars(str(k))//"(batch_n)")
            call body%newline()
        end do
        call body%append("        integer :: batch_i")
        call body%newline()
        call declare_indented(input_type, varying)
        if (res%n > 0) then
            if (mapped_spec%precision == PRECISION_REAL64) then
                call declare_indented(input_type, res%names(1:res%n))
            else
                call declare_indented("real(real32)", res%names(1:res%n))
            end if
        end if
        call body%newline()
        call body%append("        do batch_i = 1, batch_n")
        call body%newline()
        do k = 1, n_varying
            call body%append("            "//chars(varying(k))//" = "//chars(loads(k))// &
                "(batch_i)")
            call body%newline()
        end do
        call append_shifted(statements)
        call body%append("        end do")
        call body%newline()
        call body%append("    end subroutine "//inner)
        call body%newline()
        call body%append("end subroutine "//name)
        call body%newline()

        if (len(chars(mapped_spec%module_name)) > 0) then
            call append_indented(b, chars(body%to_str()))
            call b%newline()
            call b%append("end module "//chars(mapped_spec%module_name))
            call b%newline()
        else
            call b%append(chars(body%to_str()))
        end if
        s = b%to_str()
        ok = .true.
        message = ""

    contains

        pure logical function column_name(text)
            character(*), intent(in) :: text
            column_name = .false.
            if (len(text) < 5) return
            if (text(1:4) /= "fs_a" .and. text(1:4) /= "fs_o" .and. &
                text(1:4) /= "FS_A" .and. text(1:4) /= "FS_O") return
            column_name = verify(text(5:), "0123456789") == 0
        end function column_name

        function section(group, column, rows) result(text)
            integer, intent(in) :: group, column
            character(*), intent(in) :: rows
            character(:), allocatable :: text
            if (layout%widths(group) == 0) then
                text = fg_chars(layout%names(group))
                if (rows /= ":") text = text//"("//rows//")"
            else
                text = fg_chars(layout%names(group))//"("//rows//", "//chars(str(column))//")"
            end if
        end function section

        subroutine append_inner_call(indent, n, rows)
            character(*), intent(in) :: indent, n, rows
            integer :: jj, kk, gg

            call header%reset()
            call header%append(indent//"call "//inner//"("//n)
            do jj = 1, size(mapped_spec%args)
                gg = layout%arg_group(jj)
                if (gg == 0) then
                    call header%append(", "//chars(mapped_spec%args(jj)))
                else
                    call header%append(", "//section(gg, layout%arg_column(jj), rows))
                end if
            end do
            do kk = 1, size(mapped_spec%outputs)
                call header%append(", "//section(layout%output_group(kk), &
                    layout%output_column(kk), rows))
            end do
            call header%append(")")
            call append_wrapped(body, chars(header%to_str()))
        end subroutine append_inner_call

        subroutine declare_indented(scalar_type, names)
            character(*), intent(in) :: scalar_type
            type(str_t), intent(in) :: names(:)
            type(strbuf_t) :: inner_buffer
            integer :: first

            ! At most 256 names per declaration: Fortran 2018 allows 255
            ! continuation lines.
            do first = 1, size(names), 256
                call inner_buffer%reset()
                call declare(inner_buffer, scalar_type, "", &
                    names(first:min(first + 255, size(names))))
                call append_shifted(chars(inner_buffer%to_str()), "    ")
            end do
        end subroutine declare_indented

        subroutine append_shifted(text, indent)
            character(*), intent(in) :: text
            character(*), intent(in), optional :: indent
            character(:), allocatable :: pad
            integer :: first, k

            pad = "        "
            if (present(indent)) pad = indent
            first = 1
            do k = 1, len(text)
                if (text(k:k) /= new_line("a")) cycle
                if (k > first) call body%append(pad//text(first:k - 1))
                call body%newline()
                first = k + 1
            end do
            if (first <= len(text)) then
                call body%append(pad//text(first:))
                call body%newline()
            end if
        end subroutine append_shifted
    end function emit_kernel_batch

    subroutine append_kind_use(b, precision, kind_alias)
        type(strbuf_t), intent(inout) :: b
        integer, intent(in) :: precision
        character(*), intent(in) :: kind_alias

        if (precision == PRECISION_REAL32) then
            call b%append("    use, intrinsic :: iso_fortran_env, only: real32")
        else if (precision == PRECISION_MIXED) then
            call b%append("    use, intrinsic :: iso_fortran_env, only: real32, real64")
        else
            call b%append("    use, intrinsic :: iso_fortran_env, only: "// &
                kind_alias//" => real64")
        end if
        call b%newline()
    end subroutine append_kind_use

    function symbol_matches_argument(symbol_name, argument_name) result(matches)
        character(*), intent(in) :: symbol_name, argument_name
        logical :: matches
        integer :: argument_length, symbol_length

        argument_length = len_trim(argument_name)
        symbol_length = len_trim(symbol_name)
        matches = same_fortran_name(symbol_name(:symbol_length), &
            argument_name(:argument_length))
        if (matches) return
        matches = symbol_length > argument_length + 2
        if (.not. matches) return
        matches = same_fortran_name(symbol_name(:argument_length), &
            argument_name(:argument_length))
        if (.not. matches) return
        matches = symbol_name(argument_length + 1:argument_length + 1) == "(" .and. &
            symbol_name(symbol_length:symbol_length) == ")"
    end function symbol_matches_argument

    !> Name of output k for messages, its index when the spec has no names.
    function output_label(spec, k) result(label)
        type(kernel_spec_t), intent(in) :: spec
        integer, intent(in) :: k
        character(:), allocatable :: label
        character(12) :: index_text

        write (index_text, '(i0)') k
        label = trim(index_text)
        if (.not. allocated(spec%outputs)) return
        if (k <= size(spec%outputs)) label = trim(chars(spec%outputs(k)))
    end function output_label

    !> Kernels whose printed statements read back as scalar real64
    !> assignments, each output computed from the arguments alone.
    logical function statements_checkable(spec)
        type(kernel_spec_t), intent(in) :: spec

        statements_checkable = spec%check_rewrites .and. &
            spec%precision == PRECISION_REAL64 .and. &
            len(chars(spec%scalar_type)) == 0 .and. .not. has_locals(spec) .and. &
            .not. spec%ordered_output_dependencies .and. .not. spec%array_temporaries
    end function statements_checkable

    !> Read the printed statements back and compare each output with its
    !> expression before the rewrites.
    subroutine check_printed(roots, spec, statements, original_names, &
            emitted_names, changed_names, ok, message)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        character(*), intent(in) :: statements
        type(str_t), intent(in) :: original_names(:), emitted_names(:)
        logical, intent(in) :: changed_names(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t), allocatable :: targets(:)

        if (allocated(spec%output_references)) then
            targets = spec%output_references
        else
            targets = spec%outputs
        end if
        call check_statements(roots, targets, statements, &
            pack(emitted_names, changed_names), pack(original_names, changed_names), &
            ok, message)
    end subroutine check_printed

    subroutine prepare_fortran_kernel(roots, spec, mapped_arena, mapped_roots, &
            mapped_spec, original_names, emitted_names, changed_names, ok, message)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        type(arena_t), target, intent(out) :: mapped_arena
        type(expr_t), allocatable, intent(out) :: mapped_roots(:)
        type(kernel_spec_t), intent(out) :: mapped_spec
        type(str_t), allocatable, intent(out) :: original_names(:), emitted_names(:)
        logical, allocatable, intent(out) :: changed_names(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        integer :: k, n_args, n_outputs
        type(str_t), allocatable :: output_targets(:), mapped_targets(:), check_names(:)
        logical, allocatable :: visited(:)
        logical :: map_ok, same

        ok = .false.
        message = ""
        mapped_spec = spec
        allocate (mapped_roots(size(roots)))
        if (.not. allocated(spec%args)) then
            message = "kernel emitter: argument names are not allocated"
            return
        end if
        if (.not. allocated(spec%outputs)) then
            message = "kernel emitter: output names are not allocated"
            return
        end if
        n_args = size(spec%args)
        n_outputs = size(spec%outputs)
        allocate (original_names(n_args + n_outputs))
        allocate (emitted_names(n_args + n_outputs))
        original_names(1:n_args) = spec%args
        if (n_outputs > 0) original_names(n_args + 1:) = spec%outputs
        do k = 1, size(original_names)
            original_names(k) = str(trim(chars(original_names(k))))
        end do
        call map_fortran_names(original_names, emitted_names, changed_names, &
            map_ok, message)
        if (.not. map_ok) return
        mapped_spec%args = emitted_names(1:n_args)
        if (n_outputs > 0) mapped_spec%outputs = emitted_names(n_args + 1:)
        if (spec%ordered_output_dependencies) then
            call prepare_ordered_output_targets(spec, mapped_spec, size(roots), &
                output_targets, mapped_targets, ok, message)
            if (.not. ok) return
        end if
        if (.not. valid_fortran_name(chars(spec%name))) then
            message = "kernel emitter: kernel name is not a valid Fortran identifier: "// &
                chars(spec%name)
            return
        end if
        if (len(chars(spec%temp_prefix)) > 0 .and. &
            .not. valid_fortran_name(chars(spec%temp_prefix))) then
            message = "kernel emitter: temporary prefix is not a valid Fortran identifier: "// &
                chars(spec%temp_prefix)
            return
        end if
        if (size(roots) > 0) then
            mapped_arena = roots(1)%a
            mapped_roots = roots
            do k = 1, size(mapped_roots)
                mapped_roots(k)%a => mapped_arena
                if (spec%exact) then
                    mapped_roots(k) = tidy_numbers(mapped_roots(k))
                else
                    mapped_roots(k) = fast_form(mapped_roots(k), &
                        mapped_spec%constant_ids, mapped_spec%constant_stems)
                end if
            end do
            if (spec%check_rewrites) then
                call check_rewrites(roots, mapped_roots, &
                    [(str(output_label(spec, k)), k=1, size(roots))], same, message)
                if (.not. same) return
            end if
            allocate (visited(mapped_arena%n_nodes), source=.false.)
            if (has_locals(spec)) then
                call map_local_roots(roots, spec, mapped_spec, mapped_arena, &
                    ok, message)
                if (.not. ok) return
                call kernel_check_names(mapped_spec, check_names)
                if (.not. fortran_roots_representable(mapped_roots, check_names, &
                    mapped_spec%bindings, &
                    complex_values=complex_scalar_type(mapped_spec))) then
                    ok = .false.
                    message = "kernel emitter: expression contains a value not "// &
                        "representable in Fortran"
                end if
                return
            end if
            do k = 1, size(roots)
                if (spec%ordered_output_dependencies) then
                    call map_fortran_kernel_node(mapped_arena, roots(1)%a, &
                        roots(k)%id, spec%args, mapped_spec%args, visited, ok, message, &
                        output_targets, mapped_targets, k - 1, bindings=spec%bindings)
                else
                    call map_fortran_kernel_node(mapped_arena, roots(1)%a, &
                        roots(k)%id, spec%args, mapped_spec%args, visited, ok, &
                        message, bindings=spec%bindings)
                end if
                if (.not. ok) return
            end do
        end if
        call kernel_check_names(mapped_spec, check_names)
        if (.not. fortran_roots_representable(mapped_roots, check_names, &
            mapped_spec%bindings, complex_values=complex_scalar_type(mapped_spec))) then
            ok = .false.
            message = "kernel emitter: expression contains a value not representable in Fortran"
            return
        end if
        ok = .true.
    end subroutine prepare_fortran_kernel

    !> Map the symbols of kernels with locals. Root k sees the arguments and
    !> the locals assigned by roots 1..k-1; every symbol is visited afresh per
    !> root, so a local read before its assignment is refused.
    subroutine map_local_roots(roots, spec, mapped_spec, mapped_arena, ok, message)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        type(kernel_spec_t), intent(inout) :: mapped_spec
        type(arena_t), intent(inout) :: mapped_arena
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t), allocatable :: visible(:), mapped_visible(:)
        logical, allocatable :: visited(:)
        integer :: k, j, assigned

        ok = .false.
        message = ""
        if (spec%ordered_output_dependencies) then
            message = "kernel emitter: locals cannot be combined with "// &
                "ordered_output_dependencies"
            return
        end if
        if (.not. allocated(spec%output_references)) then
            message = "kernel emitter: locals require output_references"
            return
        end if
        if (size(spec%output_references) /= size(roots)) then
            message = "kernel emitter: output_references must match expressions"
            return
        end if
        do j = 1, size(spec%locals)
            if (.not. valid_fortran_name(chars(spec%locals(j)))) then
                message = "kernel emitter: local is not a valid Fortran identifier: "// &
                    chars(spec%locals(j))
                return
            end if
            do k = 1, size(mapped_spec%args)
                if (same_fortran_name(chars(spec%locals(j)), &
                    chars(mapped_spec%args(k)))) then
                    message = "kernel emitter: local collides with an argument: "// &
                        chars(spec%locals(j))
                    return
                end if
            end do
            do k = 1, size(mapped_spec%outputs)
                if (same_fortran_name(chars(spec%locals(j)), &
                    chars(mapped_spec%outputs(k)))) then
                    message = "kernel emitter: local collides with an output: "// &
                        chars(spec%locals(j))
                    return
                end if
            end do
            assigned = count([(same_fortran_name(chars(spec%locals(j)), &
                chars(spec%output_references(k))), k=1, size(roots))])
            if (assigned /= 1) then
                message = "kernel emitter: a local must be assigned by exactly "// &
                    "one root: "//chars(spec%locals(j))
                return
            end if
        end do

        allocate (visible(0), mapped_visible(0))
        do k = 1, size(roots)
            allocate (visited(mapped_arena%n_nodes), source=.false.)
            call map_fortran_kernel_node(mapped_arena, roots(1)%a, roots(k)%id, &
                [spec%args, visible], [mapped_spec%args, mapped_visible], visited, &
                ok, message, bindings=spec%bindings)
            deallocate (visited)
            if (.not. ok) return
            do j = 1, size(spec%locals)
                if (.not. same_fortran_name(chars(spec%locals(j)), &
                    chars(spec%output_references(k)))) cycle
                visible = [visible, spec%locals(j)]
                mapped_visible = [mapped_visible, spec%locals(j)]
            end do
        end do
        ok = .true.
    end subroutine map_local_roots

    subroutine kernel_check_names(spec, names)
        type(kernel_spec_t), intent(in) :: spec
        type(str_t), allocatable, intent(out) :: names(:)
        integer :: n_args, n_outputs

        n_args = size(spec%args)
        n_outputs = 0
        if (spec%ordered_output_dependencies) n_outputs = size(spec%outputs)
        allocate (names(n_args + n_outputs))
        names(:n_args) = spec%args
        if (n_outputs > 0) names(n_args + 1:) = spec%outputs
        if (has_locals(spec)) names = [names, spec%locals]
    end subroutine kernel_check_names

    subroutine prepare_ordered_output_targets(spec, mapped_spec, n_roots, targets, &
            mapped_targets, ok, message)
        type(kernel_spec_t), intent(in) :: spec
        type(kernel_spec_t), intent(inout) :: mapped_spec
        integer, intent(in) :: n_roots
        type(str_t), allocatable, intent(out) :: targets(:), mapped_targets(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: raw, base, suffix, shape_text
        integer :: k, j, owner, rank, shape_rank

        ok = .false.
        message = ""
        if (spec%cse_level /= CSE_NONE) then
            message = "kernel emitter: ordered output dependencies require CSE_NONE"
            return
        end if
        if (allocated(spec%output_references)) then
            if (size(spec%output_references) /= n_roots) then
                message = "kernel emitter: output_references must match expressions"
                return
            end if
        else if (size(spec%outputs) /= n_roots) then
            message = "kernel emitter: outputs must match expressions without output_references"
            return
        end if
        if (allocated(spec%output_shapes)) then
            if (size(spec%output_shapes) /= size(spec%outputs)) then
                message = "kernel emitter: output_shapes must match outputs"
                return
            end if
        end if
        do j = 1, size(spec%outputs)
            raw = trim(chars(spec%outputs(j)))
            if (same_fortran_name(raw, "True") .or. same_fortran_name(raw, "False")) then
                message = "kernel emitter: ordered output name conflicts with a Boolean atom: "//raw
                return
            end if
        end do
        allocate (targets(n_roots), mapped_targets(n_roots))
        do k = 1, n_roots
            if (allocated(spec%output_references)) then
                raw = chars(spec%output_references(k))
            else
                raw = chars(spec%outputs(k))
            end if
            call parse_fixed_output_reference(raw, base, suffix, rank, ok)
            if (.not. ok) then
                message = "kernel emitter: ordered output target requires a scalar name "// &
                    "or fixed positive integer subscripts: "//raw
                return
            end if
            owner = 0
            do j = 1, size(spec%outputs)
                if (base /= trim(chars(spec%outputs(j)))) cycle
                owner = j
                exit
            end do
            if (owner == 0) then
                do j = 1, size(spec%outputs)
                    if (.not. same_fortran_name(base, trim(chars(spec%outputs(j))))) cycle
                    owner = j
                    exit
                end do
            end if
            if (owner == 0) then
                ok = .false.
                message = "kernel emitter: ordered output target is not a declared output: "//raw
                return
            end if
            shape_rank = 0
            if (allocated(spec%output_shapes)) then
                shape_text = trim(chars(spec%output_shapes(owner)))
                call output_shape_rank(shape_text, shape_rank, ok)
                if (.not. ok) then
                    message = "kernel emitter: invalid ordered output shape: "//shape_text
                    return
                end if
            end if
            if (rank /= shape_rank) then
                ok = .false.
                message = "kernel emitter: ordered output target rank differs from its "// &
                    "declaration: "//raw
                return
            end if
            if (rank > 0) then
                if (.not. ordered_target_within_known_bounds(shape_text, suffix)) then
                    ok = .false.
                    message = "kernel emitter: ordered output target is outside its "// &
                        "declared bounds: "//raw
                    return
                end if
            end if
            targets(k) = str(trim(chars(spec%outputs(owner)))//suffix)
            mapped_targets(k) = str(chars(mapped_spec%outputs(owner))//suffix)
            do j = 1, k - 1
                if (.not. same_fortran_name(chars(mapped_targets(k)), &
                    chars(mapped_targets(j)))) cycle
                ok = .false.
                message = "kernel emitter: ordered output target is assigned more than once: "//raw
                return
            end do
        end do
        mapped_spec%output_references = mapped_targets
        ok = .true.
    end subroutine prepare_ordered_output_targets

    ! Normalize only fixed scalar element names. Expressions, sections and
    ! dynamic subscripts cannot alias a previously written target implicitly.
    subroutine parse_fixed_output_reference(raw, base, suffix, rank, ok)
        character(*), intent(in) :: raw
        character(:), allocatable, intent(out) :: base, suffix
        integer, intent(out) :: rank
        logical, intent(out) :: ok
        character(:), allocatable :: compact, part
        integer :: k, opening, first, last, digit

        compact = ""
        base = ""
        suffix = ""
        rank = 0
        ok = .false.
        do k = 1, len_trim(raw)
            if (raw(k:k) == " " .or. iachar(raw(k:k)) == 9) cycle
            compact = compact//raw(k:k)
        end do
        opening = index(compact, "(")
        if (opening == 0) then
            base = compact
            ok = valid_fortran_name(base)
            return
        end if
        if (opening <= 1) return
        base = compact(:opening - 1)
        if (.not. valid_fortran_name(base)) return
        if (len(compact) <= opening + 1) return
        if (compact(len(compact):) /= ")") return
        first = opening + 1
        suffix = "("
        do
            last = first
            do while (last < len(compact))
                if (compact(last:last) == ",") exit
                if (compact(last:last) < "0" .or. compact(last:last) > "9") return
                last = last + 1
            end do
            if (last == first) return
            part = compact(first:last - 1)
            digit = 1
            do while (digit < len(part))
                if (part(digit:digit) /= "0") exit
                digit = digit + 1
            end do
            part = part(digit:)
            if (part == "0") return
            if (rank > 0) suffix = suffix//","
            suffix = suffix//part
            rank = rank + 1
            if (last == len(compact)) exit
            first = last + 1
        end do
        suffix = suffix//")"
        ok = .true.
    end subroutine parse_fixed_output_reference

    subroutine output_shape_rank(shape_text, rank, ok)
        character(*), intent(in) :: shape_text
        integer, intent(out) :: rank
        logical, intent(out) :: ok
        integer :: k, depth

        rank = 0
        ok = .true.
        if (len_trim(shape_text) == 0) return
        ok = .false.
        if (len(shape_text) < 3) return
        if (shape_text(1:1) /= "(" .or. &
            shape_text(len(shape_text):) /= ")") return
        depth = 0
        rank = 1
        do k = 1, len(shape_text)
            select case (shape_text(k:k))
            case ("(")
                depth = depth + 1
            case (")")
                depth = depth - 1
                if (depth == 0 .and. k < len(shape_text)) return
                if (depth < 0) return
            case (",")
                if (depth == 1) rank = rank + 1
            end select
        end do
        ok = depth == 0
    end subroutine output_shape_rank

    logical function ordered_target_within_known_bounds(shape_text, suffix) result(ok)
        character(*), intent(in) :: shape_text, suffix
        character(:), allocatable :: dimension, index_text
        integer :: k, depth, first, index_first, index_last, colon, ios
        integer(int64) :: subscript, lower, upper
        logical :: lower_known, upper_known

        ok = .false.
        depth = 1
        first = 2
        index_first = 2
        do k = 2, len(shape_text)
            select case (shape_text(k:k))
            case ("(")
                depth = depth + 1
            case (")")
                depth = depth - 1
            end select
            if (depth /= 0) then
                if (shape_text(k:k) /= "," .or. depth /= 1) cycle
            end if
            dimension = shape_text(first:k - 1)
            index_last = index_first
            do while (index_last < len(suffix))
                if (suffix(index_last:index_last) == ",") exit
                index_last = index_last + 1
            end do
            index_text = suffix(index_first:index_last - 1)
            read (index_text, *, iostat=ios) subscript
            if (ios /= 0) return
            colon = index(dimension, ":")
            if (colon == 0) then
                lower = 1_int64
                lower_known = .true.
                call literal_integer_bound(dimension, upper, upper_known)
            else
                call literal_integer_bound(dimension(:colon - 1), lower, lower_known)
                call literal_integer_bound(dimension(colon + 1:), upper, upper_known)
            end if
            if (lower_known) then
                if (subscript < lower) return
            end if
            if (upper_known) then
                if (subscript > upper) return
            end if
            first = k + 1
            index_first = index_last + 1
        end do
        ok = .true.
    end function ordered_target_within_known_bounds

    subroutine literal_integer_bound(text, value, known)
        character(*), intent(in) :: text
        integer(int64), intent(out) :: value
        logical, intent(out) :: known
        character(:), allocatable :: token
        integer :: k, first, ios

        value = 0_int64
        known = .false.
        token = trim(adjustl(text))
        if (len(token) == 0) return
        first = 1
        if (token(1:1) == "+" .or. token(1:1) == "-") first = 2
        if (first > len(token)) return
        do k = first, len(token)
            if (token(k:k) < "0" .or. token(k:k) > "9") return
        end do
        read (token, *, iostat=ios) value
        known = ios == 0
    end subroutine literal_integer_bound

    ! Keep historical source unchanged unless an emitted identifier shadows
    ! the imported kind. Check the mapped interface and actual CSE names.
    function real64_kind_alias(spec, res) result(alias)
        type(kernel_spec_t), intent(in) :: spec
        type(cse_result_t), intent(in) :: res
        character(:), allocatable :: alias
        character(20) :: suffix
        integer :: k, attempt
        logical :: used

        alias = "dp"
        attempt = 0
        do
            used = same_fortran_name(alias, chars(spec%name)) .or. &
                same_fortran_name(alias, chars(spec%module_name))
            if (spec%array_temporaries) then
                used = used .or. same_fortran_name(alias, temporary_array_name(spec))
            end if
            do k = 1, size(spec%args)
                used = used .or. same_fortran_name(alias, chars(spec%args(k)))
            end do
            do k = 1, size(spec%outputs)
                used = used .or. same_fortran_name(alias, chars(spec%outputs(k)))
            end do
            do k = 1, res%n
                used = used .or. same_fortran_name(alias, chars(res%names(k)))
            end do
            if (.not. used) return
            alias = "fortsym_real64"
            if (attempt > 0) then
                write (suffix, "(i0)") attempt
                alias = alias//"_"//trim(suffix)
            end if
            attempt = attempt + 1
        end do
    end function real64_kind_alias

    logical function complex_scalar_type(spec) result(is_complex)
        type(kernel_spec_t), intent(in) :: spec
        character(:), allocatable :: declaration
        integer :: paren

        declaration = trim(adjustl(chars(spec%scalar_type)))
        paren = index(declaration, "(")
        if (paren > 0) declaration = trim(declaration(:paren - 1))
        is_complex = same_fortran_name(declaration, "complex")
    end function complex_scalar_type

    ! Explicit real(dp)/complex(dp) declaration policies refer to the same
    ! kind as default declarations. Replace whole identifiers, ignoring case.
    function aliased_kind_type(declaration, alias) result(mapped)
        character(*), intent(in) :: declaration, alias
        character(:), allocatable :: mapped
        type(strbuf_t) :: b
        integer :: first, last

        if (alias == "dp") then
            mapped = declaration
            return
        end if
        first = 1
        do while (first <= len(declaration))
            last = first
            do while (last <= len(declaration))
                if (index("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"// &
                    "0123456789_", declaration(last:last)) == 0) exit
                last = last + 1
            end do
            if (last == first) then
                call b%append(declaration(first:first))
                first = first + 1
            else
                if (same_fortran_name(declaration(first:last - 1), "dp")) then
                    call b%append(alias)
                else
                    call b%append(declaration(first:last - 1))
                end if
                first = last
            end if
        end do
        mapped = chars(b%to_str())
    end function aliased_kind_type

    recursive subroutine map_fortran_kernel_node(mapped_arena, original_arena, id, &
            args, mapped_args, visited, ok, message, output_targets, mapped_targets, &
            assigned_count, bindings)
        type(arena_t), intent(inout) :: mapped_arena
        type(arena_t), intent(in) :: original_arena
        integer, intent(in) :: id
        type(str_t), intent(in) :: args(:), mapped_args(:)
        logical, intent(inout) :: visited(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t), intent(in), optional :: output_targets(:), mapped_targets(:)
        integer, intent(in), optional :: assigned_count
        type(kernel_binding_t), intent(in), optional :: bindings(:)

        integer :: k, j, node_name, first_arg
        character(:), allocatable :: raw_name, emitted_name, base, suffix, target
        logical :: found, reference_ok
        integer :: rank

        ok = .false.
        message = ""
        if (visited(id)) then
            ok = .true.
            return
        end if
        visited(id) = .true.
        ! A binding without `%args%` prints no call arguments, so their symbols
        ! need not be inputs.
        if (binding_omits_arguments(mapped_arena, id, bindings)) then
            ok = .true.
            return
        end if
        first_arg = 1
        if (is_derivative_function(mapped_arena, id)) first_arg = 2
        do k = first_arg, mapped_arena%nargs_of(id)
            call map_fortran_kernel_node(mapped_arena, original_arena, &
                mapped_arena%arg_of(id, k), args, mapped_args, visited, ok, message, &
                output_targets, mapped_targets, assigned_count, bindings)
            if (.not. ok) return
        end do
        if (mapped_arena%kind_of(id) /= NK_SYM) then
            ok = .true.
            return
        end if

        raw_name = chars(original_arena%name_of(id))
        if (raw_name == "True" .or. raw_name == "False") then
            ok = .true.
            return
        end if
        found = .false.
        do j = 1, size(args)
            if (.not. symbol_matches_argument_exact(raw_name, chars(args(j)))) cycle
            emitted_name = map_symbol_name(raw_name, chars(args(j)), &
                chars(mapped_args(j)))
            found = .true.
            exit
        end do
        if (.not. found .and. present(output_targets) .and. present(mapped_targets) .and. &
            present(assigned_count)) then
            call parse_fixed_output_reference(raw_name, base, suffix, rank, reference_ok)
            if (reference_ok) then
                target = base//suffix
                do j = 1, size(output_targets)
                    if (target /= chars(output_targets(j))) cycle
                    if (j > assigned_count) then
                        message = "kernel emitter: output target is read before assignment: "// &
                            raw_name
                        return
                    end if
                    emitted_name = chars(mapped_targets(j))
                    found = .true.
                    exit
                end do
            end if
        end if
        if (.not. found) then
            do j = 1, size(args)
                if (.not. symbol_matches_argument(raw_name, chars(args(j)))) cycle
                emitted_name = map_symbol_name(raw_name, chars(args(j)), &
                    chars(mapped_args(j)))
                found = .true.
                exit
            end do
        end if
        if (.not. found .and. present(output_targets) .and. present(mapped_targets) .and. &
            present(assigned_count)) then
            if (reference_ok) then
                do j = 1, size(output_targets)
                    if (.not. same_fortran_name(target, chars(output_targets(j)))) cycle
                    if (j > assigned_count) then
                        message = "kernel emitter: output target is read before assignment: "// &
                            raw_name
                        return
                    end if
                    emitted_name = chars(mapped_targets(j))
                    found = .true.
                    exit
                end do
            end if
        end if
        if (.not. found) then
            if (present(output_targets)) then
                message = "kernel emitter: symbol is neither an input nor a previously "// &
                    "assigned output target: "//raw_name
            else if (.not. valid_fortran_name(raw_name)) then
                message = "kernel emitter: symbol name is not a valid Fortran identifier: "// &
                    raw_name
            else
                message = "kernel emitter: symbol is not a declared input argument: "// &
                    raw_name
            end if
            return
        end if
        if (emitted_name /= raw_name) then
            node_name = append_mapped_arena_name(mapped_arena, emitted_name)
            mapped_arena%nodes(id)%name = node_name
        end if
        ok = .true.
    end subroutine map_fortran_kernel_node

    logical function is_derivative_function(a, id) result(yes)
        type(arena_t), intent(in) :: a
        integer, intent(in) :: id
        character(:), allocatable :: name
        integer :: order, ios

        yes = .false.
        if (a%kind_of(id) /= NK_FUNC) return
        name = chars(a%name_of(id))
        if (len(name) <= 10) return
        if (name(:10) /= "Derivative") return
        read (name(11:), *, iostat=ios) order
        yes = ios == 0 .and. order > 0
    end function is_derivative_function

    function symbol_matches_argument_exact(symbol_name, argument_name) result(matches)
        character(*), intent(in) :: symbol_name, argument_name
        logical :: matches
        integer :: argument_length, symbol_length

        argument_length = len_trim(argument_name)
        symbol_length = len_trim(symbol_name)
        matches = symbol_length == argument_length .and. &
            symbol_name(:symbol_length) == argument_name(:argument_length)
        if (matches) return
        matches = symbol_length > argument_length + 2
        if (.not. matches) return
        matches = symbol_name(:argument_length) == argument_name(:argument_length) .and. &
            symbol_name(argument_length + 1:argument_length + 1) == "(" .and. &
            symbol_name(symbol_length:symbol_length) == ")"
    end function symbol_matches_argument_exact

    function map_symbol_name(symbol_name, argument_name, emitted_argument) result(name)
        character(*), intent(in) :: symbol_name, argument_name, emitted_argument
        character(:), allocatable :: name
        integer :: argument_length, symbol_length

        argument_length = len_trim(argument_name)
        symbol_length = len_trim(symbol_name)
        if (symbol_length == argument_length) then
            name = emitted_argument
        else
            name = emitted_argument//symbol_name(argument_length + 1:symbol_length)
        end if
    end function map_symbol_name

    function append_mapped_arena_name(arena, name) result(index)
        type(arena_t), intent(inout) :: arena
        character(*), intent(in) :: name
        type(str_t), allocatable :: names(:)
        integer :: index, capacity

        if (arena%n_names >= size(arena%names)) then
            capacity = max(1, 2 * size(arena%names))
            allocate (names(capacity))
            if (arena%n_names > 0) names(1:arena%n_names) = &
                arena%names(1:arena%n_names)
            call move_alloc(names, arena%names)
        end if
        arena%n_names = arena%n_names + 1
        index = arena%n_names
        arena%names(index) = str(name)
    end function append_mapped_arena_name

    function temporary_array_name(spec) result(name)
        type(kernel_spec_t), intent(in) :: spec
        character(:), allocatable :: name
        name = chars(spec%temp_prefix)
        if (len(name) == 0) name = "t"
    end function temporary_array_name

    subroutine append_subroutine(b, roots, spec, res, emit_openmp, emit_openacc, &
            statements)
        type(strbuf_t), intent(inout) :: b
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t), intent(in) :: spec
        type(cse_result_t), intent(in) :: res
        logical, intent(in) :: emit_openmp, emit_openacc
        character(*), intent(in), optional :: statements
        type(strbuf_t) :: header
        character(:), allocatable :: scalar_type, input_type, output_type
        character(:), allocatable :: temporary_type
        character(:), allocatable :: kind_alias, argument_type, intent
        integer :: k
        type(str_t) :: array_names(1), array_shapes(1)

        kind_alias = "dp"
        if (spec%precision == PRECISION_REAL64) then
            kind_alias = real64_kind_alias(spec, res)
        end if
        scalar_type = aliased_kind_type(chars(spec%scalar_type), kind_alias)
        if (len(scalar_type) == 0) then
            if (spec%precision == PRECISION_REAL32 .or. &
                spec%precision == PRECISION_MIXED) then
                input_type = "real(real32)"
                temporary_type = "real(real32)"
            else
                input_type = "real("//kind_alias//")"
                temporary_type = input_type
            end if
            if (spec%precision == PRECISION_MIXED) then
                output_type = "real(real64)"
            else
                output_type = input_type
            end if
        else
            input_type = scalar_type
            output_type = scalar_type
            temporary_type = scalar_type
        end if

        if (spec%nvfortran_inline) then
            call b%append("!NVF$ INLINE")
            call b%newline()
        end if
        if (spec%pure_procedure) call header%append("pure ")
        if (spec%elemental_procedure) call header%append("elemental ")
        call header%append("subroutine ")
        call header%append(chars(spec%name))
        call header%append("(")
        do k = 1, size(spec%args)
            if (k > 1) call header%append(", ")
            call header%append(chars(spec%args(k)))
        end do
        do k = 1, size(spec%outputs)
            call header%append(", ")
            call header%append(chars(spec%outputs(k)))
        end do
        call header%append(")")
        call append_wrapped(b, chars(header%to_str()))

        if (.not. spec%module_member .or. spec%precision /= PRECISION_REAL64 &
            .or. kind_alias /= "dp") call append_kind_use(b, spec%precision, kind_alias)
        call append_special_use(b, roots, res, spec)
        if (.not. spec%module_member) then
            call b%append("    implicit none")
            call b%newline()
        end if

        if (allocated(spec%arg_types) .or. allocated(spec%arg_intents)) then
            do k = 1, size(spec%args)
                argument_type = input_type
                if (allocated(spec%arg_types)) &
                    argument_type = aliased_kind_type(chars(spec%arg_types(k)), kind_alias)
                intent = "intent(in)"
                if (allocated(spec%arg_intents)) &
                    intent = "intent("//chars(spec%arg_intents(k))//")"
                if (allocated(spec%arg_shapes)) then
                    call declare(b, argument_type, intent, &
                        spec%args(k:k), spec%arg_shapes(k:k))
                else
                    call declare(b, argument_type, intent, &
                        spec%args(k:k))
                end if
            end do
        else if (allocated(spec%arg_shapes)) then
            call declare(b, input_type, "intent(in)", spec%args, spec%arg_shapes)
        else
            call declare(b, input_type, "intent(in)", spec%args)
        end if
        if (allocated(spec%output_shapes)) then
            call declare( &
                b, output_type, "intent(out)", spec%outputs, spec%output_shapes)
        else
            call declare(b, output_type, "intent(out)", spec%outputs)
        end if

        if (has_locals(spec)) then
            do k = 1, size(spec%locals), 256
                call declare(b, temporary_type, "", &
                    spec%locals(k:min(k + 255, size(spec%locals))))
            end do
        end if
        if (res%n > 0) then
            ! Temporaries are declared explicitly, never left to an implicit
            ! typing rule.
            ! Bound declarations even for thousands of CSE temporaries:
            ! Fortran 2018 allows at most 255 continuation lines.
            if (spec%array_temporaries) then
                array_names(1) = str(temporary_array_name(spec))
                array_shapes(1) = str("("//chars(str(res%n))//")")
                call declare(b, temporary_type, "", array_names, array_shapes)
            else
                do k = 1, res%n, 256
                    call declare(b, temporary_type, "", &
                        res%names(k:min(k+255,res%n)))
                end do
            end if
        end if

        if (emit_openmp) then
            call b%append("    !$omp declare target")
            call b%newline()
        end if
        if (emit_openacc) then
            call b%append("    !$acc routine seq")
            call b%newline()
        end if

        call b%newline()
        if (present(statements)) then
            call b%append(statements)
        else
            call b%append(chars(emit_statements(roots, spec, res, &
                prechecked=.true., real64_alias=kind_alias)))
        end if
        call b%newline()
        call b%append("end subroutine ")
        call b%append(chars(spec%name))
        call b%newline()
    end subroutine append_subroutine

    subroutine append_indented(b, text)
        type(strbuf_t), intent(inout) :: b
        character(*), intent(in) :: text
        integer :: first, k

        first = 1
        do k = 1, len(text)
            if (text(k:k) /= new_line("a")) cycle
            if (k > first) then
                call b%append("    ")
                call b%append(text(first:k - 1))
            end if
            call b%newline()
            first = k + 1
        end do
        if (first <= len(text)) then
            call b%append("    ")
            call b%append(text(first:))
        end if
    end subroutine append_indented

    subroutine declare(b, scalar_type, attribute, names, shapes)
        type(strbuf_t), intent(inout) :: b
        character(*),   intent(in)    :: scalar_type
        character(*),   intent(in)    :: attribute
        type(str_t),    intent(in)    :: names(:)
        type(str_t),    intent(in), optional :: shapes(:)
        type(strbuf_t) :: declaration
        integer :: k

        if (size(names) == 0) return

        call declaration%append("    ")
        call declaration%append(scalar_type)
        if (len(attribute) > 0) then
            call declaration%append(", ")
            call declaration%append(attribute)
        end if
        call declaration%append(" :: ")
        do k = 1, size(names)
            if (k > 1) call declaration%append(", ")
            call declaration%append(chars(names(k)))
            if (present(shapes)) call declaration%append(chars(shapes(k)))
        end do
        call append_wrapped(b, chars(declaration%to_str()))
    end subroutine declare

    !> Provenance banner.
    !>
    !> The one thing that must never be lost is how to regenerate this file.
    !> KiLCA's generated kernels in this ecosystem carry an "automatically
    !> generated" note and no generator, so they can no longer be reproduced or
    !> trusted; naming the generator here, plus the CI job that reruns it, is
    !> what keeps that from happening again.
    subroutine append_banner(b, spec, original_names, emitted_names, changed_names)
        type(strbuf_t),      intent(inout) :: b
        type(kernel_spec_t), intent(in)    :: spec
        type(str_t), intent(in), optional :: original_names(:), emitted_names(:)
        logical, intent(in), optional :: changed_names(:)
        integer :: k

        if (.not. spec%module_member) then
            call b%append("! Generated by fortsym. Do not edit.")
            call b%newline()
            call b%append("! Generator: ")
            call b%append(chars(spec%generator))
            call b%newline()
            if (len(chars(spec%generator_revision)) > 0) then
                call b%append("! Generator revision: ")
                call b%append(chars(spec%generator_revision))
                call b%newline()
            end if
            call b%append("! Regenerate with: ")
            if (len(chars(spec%regenerate_command)) > 0) then
                call b%append(chars(spec%regenerate_command))
            else
                call b%append("fo exec ")
                call b%append(chars(spec%generator))
            end if
            call b%newline()
        end if
        if (present(original_names) .and. present(emitted_names) .and. &
            present(changed_names)) then
            do k = 1, size(original_names)
                if (.not. changed_names(k)) cycle
                call b%append("! Fortran symbol name mapping: ")
                call b%append(chars(original_names(k)))
                call b%append(" -> ")
                call b%append(chars(emitted_names(k)))
                call b%newline()
            end do
        end if
        call b%newline()
    end subroutine append_banner

end module fortsym_kernel
