module fortsym_public_capi
    ! The public C ABI.  The older fortsym_capi module is an internal binding to
    ! SymEngine; this module is the ownership boundary for fortsym's own arena.
    use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, &
        c_int, c_int64_t, c_null_char, c_null_ptr, c_ptr, c_size_t, c_loc, &
        c_f_pointer
    use fortsym_assumption_export, only: exportable_assumptions
    use fortsym_derivation, only: derivation_t
    use fortsym_string, only: str_t, str
    use fortsym_arena, only: arena_t, NK_INT, NK_RAT, NK_REAL, &
        NK_CONST, NK_ADD, NK_MUL, NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT, &
        NK_BIG_REAL
    use fortsym_expr, only: expr_t, sym, num, rat, exact, real_expr, const, &
        func, func_in, is_valid, same_arena, operator(+), operator(-), &
        operator(*), operator(/), operator(**)
    use fortsym_print, only: print_expr
    use fortsym_subs, only: subs, subs_many
    use fortsym_eval, only: collect_free_symbols
    use fortsym_predicates, only: predicate_is_number => is_number, &
        predicate_is_algebraic => is_algebraic
    use fortsym_diff, only: diff
    use fortsym_chart, only: chart_t, chart_create, DIM, sqrtg, jacobian, &
        covariant_basis, reciprocal_basis, grad, divergence, div_density, &
        surface_measure, field_line_derivative, &
        curl, curl_density, laplacian
    use fortsym_chart_map, only: chart_map_t, chart_map_create, compose_maps, &
        map_valid, map_jacobian, inverse_jacobian, transform_tensor, transform_form
    use fortsym_magnetic, only: b_cov, b_density, b_flux_form, b_con_form, b_density_form, &
        h_cov, h_con, b_fourier, &
        b_fourier_density, flux_surface_t, flux_surface, flux_surface_valid, &
        flux_surface_average, &
        j_fourier
    use fortsym_flux, only: flux_coordinate_t, flux_coordinates, &
        flux_coordinate_valid, flux_normal_residual, &
        straight_field_line_residual, clebsch_residuals, boozer_residuals, &
        hamada_residuals, &
        FLUX_CLEBSCH, FLUX_BOOZER, FLUX_HAMADA, CLEBSCH_RESIDUAL_COUNT, &
        BOOZER_RESIDUAL_COUNT, HAMADA_RESIDUAL_COUNT
    use fortsym_magnetic_weak, only: fourier_constitutive, fourier_weak_form, &
        fourier_source, fourier_load, &
        reluctivity_density, &
        current_compatibility, &
        fourier_longitudinal_residual, fourier_transverse_residual, &
        fourier_longitudinal_flux, fourier_transverse_flux, &
        fourier_longitudinal_boundary_flux, fourier_transverse_boundary_flux, &
        fourier_transverse_boundary_contraction, &
        fourier_constitutive_t, fourier_weak_form_t, &
        fourier_source_t, fourier_load_t, &
        FOURIER_LONGITUDINAL, FOURIER_TRANSVERSE, SPACE_NODAL, SPACE_EDGE, &
        TRACE_NORMAL, TRACE_TANGENTIAL
    use fortsym_metric, only: metric_t, metric_create, metric_valid, &
        metric_covariant, metric_contravariant, metric_sqrtg, metric_signature, &
        metric_surface_measure, metric_orientation, metric_inner, &
        metric_grad, metric_divergence, &
        metric_laplacian
    use fortsym_volume, only: metric_volume_density, metric_levi_civita
    use fortsym_relativity, only: SPACETIME_DIM, spacetime_metric_t, &
        spacetime_metric_create, spacetime_metric_valid, &
        spacetime_metric_dimension, &
        spacetime_metric_sqrtg, spacetime_metric_contravariant, &
        spacetime_metric_flat, spacetime_metric_sharp, &
        spacetime_metric_grad, spacetime_metric_divergence, &
        spacetime_metric_laplacian, &
        spacetime_christoffel, spacetime_riemann, spacetime_ricci, &
        spacetime_scalar_curvature, spacetime_einstein, &
        spacetime_geodesic_residual
    use fortsym_spacetime_form, only: spacetime_form_t, spacetime_form_scalar, &
        spacetime_form_one, &
        spacetime_form_two, spacetime_form_three, spacetime_form_four, &
        spacetime_form_component, spacetime_form_valid, spacetime_d, &
        spacetime_wedge, spacetime_hodge, spacetime_codifferential, &
        spacetime_volume_form
    use fortsym_spacetime_form, only: spacetime_interior, spacetime_lie, &
        spacetime_laplace_de_rham
    use fortsym_spacetime_form_tensor, only: spacetime_form_from_tensor, &
        spacetime_tensor_from_form
    use fortsym_spacetime_tensor, only: spacetime_tensor_t, &
        SPACETIME_TENSOR_MAX_RANK, &
        spacetime_tensor_vector, &
        spacetime_tensor_from_storage, spacetime_tensor_valid, &
        spacetime_tensor_dimension, spacetime_tensor_component_flat, &
        spacetime_tensor_raise_native => spacetime_tensor_raise, &
        spacetime_tensor_lower_native => spacetime_tensor_lower, &
        spacetime_tensor_density_factor_native => spacetime_tensor_density_factor, &
        spacetime_tensor_permute_native => spacetime_tensor_permute, &
        spacetime_tensor_contract_native => spacetime_tensor_contract, &
        spacetime_tensor_declare_symmetry_native => &
        spacetime_tensor_declare_symmetry, &
        spacetime_tensor_symmetrize_native => spacetime_tensor_symmetrize, &
        spacetime_tensor_antisymmetrize_native => &
        spacetime_tensor_antisymmetrize, &
        SPACETIME_SYMMETRIC, SPACETIME_ANTISYMMETRIC, &
        spacetime_tensor_product_native => spacetime_tensor_product, &
        spacetime_tensor_covariant_diff_native => spacetime_tensor_covariant_diff, &
        spacetime_tensor_covariant_divergence_native => &
        spacetime_tensor_covariant_divergence, &
        spacetime_tensor_lie_native => spacetime_tensor_lie_derivative
    use fortsym_maxwell, only: maxwell_field_strength, maxwell_gauge_transform, &
        maxwell_residual
    use fortsym_tensor, only: tensor_t, MAX_RANK, tensor_from_components, &
        tensor_from_storage, tensor_component, tensor_valid, metric_covariant_tensor, &
        metric_contravariant_tensor, density_tensor => density, &
        density_factor_tensor => density_factor, &
        tensor_product_native => tensor_product, contract_slots, &
        raise_tensor => raise, lower_tensor => lower, permute_tensor => permute, &
        symmetrize_tensor => symmetrize, antisymmetrize_tensor => antisymmetrize, &
        declare_symmetry, SYMMETRIC, ANTISYMMETRIC
    use fortsym_tensor, only: tensor_lie_derivative
    use fortsym_connection, only: covariant_diff, covariant_divergence, &
        connection_t, connection_create, connection_valid, torsion, nonmetricity, &
        geodesic_residual, christoffel_tensor, &
        riemann_tensor, first_bianchi_residual, second_bianchi_residual, &
        ricci_tensor, &
        scalar_curvature, einstein_tensor
    use fortsym_form, only: form_t, form_scalar, form_one, form_two, form_three, &
        form_zero, &
        form_component, form_valid, add_forms, subtract_forms, negate_form, &
        wedge, exterior_diff, hodge_star, codifferential, laplace_de_rham, &
        interior_product, lie_derivative, flat, sharp, scale_form, volume_form
    use fortsym_form_tensor, only: form_from_tensor, tensor_from_form
    use fortsym_assume_api, only: assumption_context_t, init_assumption_context, &
        clone_assumption_context, record_assumption, &
        record_relation, &
        assumption_has, &
        FACT_REAL, FACT_ZERO, FACT_NEGATIVE, FACT_NONPOSITIVE, FACT_POSITIVE, &
        FACT_NONNEGATIVE, FACT_NONZERO, FACT_INTEGER, FACT_RATIONAL, &
        FACT_ALGEBRAIC
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_engine, only: engine_result_t, VERDICT_UNKNOWN, VERDICT_TRUE, &
        VERDICT_FALSE
    use fortsym_poly, only: poly_together, poly_cancel, poly_apart, poly_collect
    use fortsym_poly, only: poly_coefficient, poly_exponent, poly_gcd_expr, &
        poly_divide
    use fortsym_integrate_adapter, only: verified_antiderivative
    use fortsym_defint, only: definite_integral
    use fortsym_limit_adapter, only: calculate_limit
    use fortsym_limits, only: limit_point_t, limit_value_t, finite_point, &
        plus_infinity, minus_infinity, LIMIT_FINITE, LIMIT_PLUS_INF, &
        LIMIT_MINUS_INF, FROM_BELOW, TWO_SIDED, FROM_ABOVE
    use fortsym_series_adapter, only: calculate_series, &
        calculate_series_coeff
    use fortsym_solve_adapter, only: calculate_solve, calculate_solveset
    use fortsym_ode, only: solve_ode
    use fortsym_inequality, only: solve_univariate_inequality
    use fortsym_sums, only: sum_closed_form, product_closed_form
    use fortsym_linsolve_adapter, only: calculate_linsolve, &
        calculate_parametric_linsolve
    use fortsym_matrix_adapter, only: calculate_matrix_det, calculate_matrix_trace, &
        calculate_matrix_is_diagonal, calculate_matrix_is_zero_matrix, &
        calculate_matrix_is_upper, calculate_matrix_is_lower, &
        calculate_matrix_is_upper_hessenberg, calculate_matrix_is_lower_hessenberg, &
        calculate_matrix_is_identity, &
        calculate_matrix_is_echelon, &
        calculate_matrix_is_hermitian, &
        calculate_matrix_is_anti_symmetric, &
        calculate_matrix_is_symbolic, &
        calculate_matrix_is_symmetric, calculate_matrix_rank, &
        calculate_matrix_inverse, calculate_matrix_transpose, &
        calculate_matrix_conjugate, calculate_matrix_adjoint, &
        calculate_matrix_multiply_elementwise, calculate_matrix_add, &
        calculate_matrix_negate, calculate_matrix_divide, &
        calculate_matrix_null_space, calculate_matrix_rref, &
        calculate_matrix_multiply, calculate_matrix_minor
    use fortsym_complexdom, only: complex_re_part => re_part, &
        complex_im_part => im_part, complex_conjugate => conjugate, &
        complex_arg_of => arg_of, complex_abs_of => abs_of, &
        complex_expand_expr => complex_expand
    use fortsym_kernel_ir, only: kernel_ir_t, lower_kernel_ir
    use fortsym_kernel_emit, only: kernel_emit_spec_t, emit_fortran_kernel_ir, &
        emit_cuda_device_ir, emit_python_kernel_ir, emit_warp_kernel_ir, &
        emit_warp_grad_ir, emit_framework_kernel_ir, emit_framework_grad_ir, &
        emit_fortad_rule_ir, FRAMEWORK_JAX, FRAMEWORK_TORCH, KERNEL_TARGET_FORTRAN_CPU => TARGET_FORTRAN_CPU, &
        KERNEL_TARGET_CUDA => TARGET_CUDA, KERNEL_TARGET_DEFAULT => TARGET_DEFAULT
    use fortsym_string, only: kernel_str => str, kernel_chars => chars, &
        kernel_str_t => str_t
    implicit none
    private

    integer(c_int), parameter, public :: FORTSYM_OK = 0_c_int
    integer(c_int), parameter, public :: FORTSYM_INVALID_ARGUMENT = 1_c_int
    integer(c_int), parameter, public :: FORTSYM_INVALID_HANDLE = 2_c_int
    integer(c_int), parameter, public :: FORTSYM_FOREIGN_ARENA = 3_c_int
    integer(c_int), parameter, public :: FORTSYM_PARSE_ERROR = 4_c_int
    integer(c_int), parameter, public :: FORTSYM_UNSUPPORTED = 5_c_int
    integer(c_int), parameter, public :: FORTSYM_RESOURCE_LIMIT = 6_c_int
    integer(c_int), parameter, public :: FORTSYM_CONFLICT = 7_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_FORTRAN = 1_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_CUDA = 2_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_PYTHON = 3_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_WARP = 4_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_WARP_GRAD = 5_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_JAX = 6_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_JAX_GRAD = 7_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_TORCH = 8_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_TORCH_GRAD = 9_c_int
    integer(c_int), parameter, public :: FORTSYM_KERNEL_FORTAD_RULE = 10_c_int
    integer, parameter :: MAX_KERNEL_NAME = 4096
    integer, parameter :: MAX_COMPONENTS = DIM**MAX_RANK
    integer, parameter :: SPACETIME_TENSOR_COMPONENTS = &
        SPACETIME_DIM**SPACETIME_TENSOR_MAX_RANK
    integer, parameter :: FORM_COMPONENTS = 2**DIM
    integer, parameter :: FORM_MAX_DEGREE = DIM + 1
    integer, parameter :: MAX_LINSOLVE_DIM = 64

    type :: assumption_frame_t
        type(assumption_context_t), pointer :: context => null()
        type(assumption_frame_t), pointer :: previous => null()
    end type assumption_frame_t

    type :: arena_owner_t
        type(arena_t) :: value
        type(derivation_t), allocatable :: derivation
        type(assumption_context_t), pointer :: assumptions => null()
        type(assumption_frame_t), pointer :: assumption_stack => null()
        type(native_engine_t) :: engine
        integer       :: references = 1
    end type arena_owner_t

    type :: expr_owner_t
        type(arena_owner_t), pointer :: arena => null()
        integer                       :: id = 0
    end type expr_owner_t

    public :: c_derivation_begin, c_derivation_observe, c_derivation_assume, &
        c_derivation_directive, c_derivation_export, c_derivation_end
    public :: fortsym_abi_version, fortsym_arena_new, fortsym_arena_free
    public :: fortsym_int, fortsym_rational, fortsym_real, fortsym_exact
    public :: fortsym_symbol, c_fortsym_assume, fortsym_assume_relation, &
        fortsym_assumption_push, &
        fortsym_assumption_pop, fortsym_assumption_has, &
        fortsym_constant
    public :: fortsym_add, fortsym_subtract, fortsym_multiply, fortsym_divide
    public :: fortsym_power, fortsym_add_many, fortsym_function, fortsym_relation
    public :: fortsym_substitute, fortsym_substitute_many, fortsym_differentiate, &
        fortsym_expr_free
    public :: fortsym_expand, fortsym_simplify, fortsym_factor, &
        fortsym_together, fortsym_cancel, fortsym_apart, fortsym_collect, &
        fortsym_poly_coefficient, fortsym_poly_exponent, fortsym_poly_gcd, &
        fortsym_poly_quotient, fortsym_poly_remainder, &
        c_integrate, c_definite_integral, c_limit, c_series, c_series_coeff
    public :: fortsym_sum_closed_form, fortsym_product_closed_form
    public :: fortsym_solve, fortsym_solveset, fortsym_solve_ode, &
        fortsym_solve_univariate_inequality, &
        fortsym_linsolve, &
        fortsym_linsolve_parametric, fortsym_matrix_det, fortsym_matrix_minor, &
        fortsym_matrix_trace, &
        fortsym_matrix_is_diagonal, fortsym_matrix_is_zero_matrix, &
        fortsym_matrix_is_upper, fortsym_matrix_is_lower, &
        fortsym_matrix_is_upper_hessenberg, fortsym_matrix_is_lower_hessenberg, &
        fortsym_matrix_is_identity, &
        fortsym_matrix_is_echelon, &
        fortsym_matrix_is_hermitian, &
        fortsym_matrix_is_anti_symmetric, &
        fortsym_matrix_is_symbolic, &
        fortsym_matrix_is_symmetric, &
        fortsym_matrix_rank, fortsym_matrix_inverse, fortsym_matrix_transpose, &
        fortsym_matrix_conjugate, fortsym_matrix_adjoint, &
        fortsym_matrix_multiply_elementwise, &
        fortsym_matrix_add, fortsym_matrix_subtract, fortsym_matrix_negate, &
        fortsym_matrix_divide, &
        fortsym_matrix_nullspace, fortsym_matrix_rref
    public :: fortsym_matrix_multiply
    public :: fortsym_chart_sqrtg, fortsym_chart_surface_measure, &
        fortsym_chart_flux_surface_average, &
        fortsym_chart_jacobian, &
        fortsym_chart_covariant_basis, fortsym_chart_reciprocal_basis, &
        fortsym_chart_grad, fortsym_chart_divergence, fortsym_chart_div_density, &
        fortsym_chart_field_line_derivative, &
        fortsym_chart_curl, fortsym_chart_curl_density, &
        fortsym_chart_laplacian, &
        fortsym_chart_map_jacobian, fortsym_chart_map_inverse_jacobian, &
        fortsym_chart_map_tensor, fortsym_chart_map_form, fortsym_chart_map_compose, &
        fortsym_chart_b_cov, fortsym_chart_b_density, fortsym_chart_b_flux_form, &
        fortsym_chart_b_con_form, fortsym_chart_b_density_form, &
        fortsym_chart_flux_normal_residual, &
        fortsym_chart_straight_field_line_residual, &
        fortsym_chart_clebsch_residuals, &
        fortsym_chart_boozer_residuals, &
        fortsym_chart_hamada_residuals, &
        fortsym_chart_h_cov, fortsym_chart_h_con, &
        fortsym_chart_b_fourier, fortsym_chart_b_fourier_density, &
        fortsym_chart_j_fourier, &
        fortsym_chart_reluctivity_density_scalar, &
        fortsym_chart_reluctivity_density_matrix, &
        fortsym_chart_fourier_weak_form, &
        fortsym_chart_fourier_source, fortsym_chart_fourier_load, &
        fortsym_chart_fourier_longitudinal_flux, &
        fortsym_chart_fourier_transverse_flux, &
        fortsym_chart_fourier_longitudinal_boundary_flux, &
        fortsym_chart_fourier_transverse_boundary_flux, &
        fortsym_chart_fourier_transverse_boundary_contraction, &
        fortsym_chart_fourier_longitudinal_residual, &
        fortsym_chart_fourier_transverse_residual, &
        fortsym_chart_current_compatibility, &
        fortsym_metric_sqrtg, fortsym_metric_surface_measure, &
        fortsym_metric_contravariant, &
        fortsym_metric_inner, &
        fortsym_metric_grad, fortsym_metric_divergence, fortsym_metric_laplacian, &
        fortsym_metric_volume_density, fortsym_metric_levi_civita, &
        fortsym_chart_metric_covariant, fortsym_chart_metric_contravariant, &
        fortsym_chart_christoffel, fortsym_chart_covariant_diff, &
        fortsym_chart_covariant_divergence, &
        fortsym_chart_tensor_raise, fortsym_chart_tensor_lower, &
        fortsym_chart_tensor_density, fortsym_chart_tensor_density_factor, &
        fortsym_chart_tensor_permute, &
        fortsym_chart_tensor_contract, fortsym_chart_tensor_product, &
        fortsym_chart_tensor_symmetrize, &
        fortsym_chart_tensor_declare_symmetry, &
        fortsym_chart_tensor_lie, &
        fortsym_chart_connection_torsion, &
        fortsym_chart_connection_nonmetricity, &
        fortsym_chart_connection_covariant_diff, &
        fortsym_chart_connection_covariant_divergence, &
        fortsym_chart_connection_riemann, &
        fortsym_chart_connection_geodesic_residual, &
        fortsym_chart_riemann, fortsym_chart_first_bianchi_residual, &
        fortsym_chart_second_bianchi_residual, fortsym_chart_geodesic_residual, &
        fortsym_chart_ricci, &
        fortsym_chart_scalar_curvature, fortsym_chart_einstein, &
        fortsym_chart_form_add, fortsym_chart_form_subtract, &
        fortsym_chart_form_negate, fortsym_chart_form_scale, &
        fortsym_chart_form_d, fortsym_chart_form_closed, fortsym_chart_form_wedge, &
        fortsym_chart_form_star, fortsym_chart_form_codifferential, &
        fortsym_chart_form_laplace_de_rham, fortsym_chart_form_interior, &
        fortsym_chart_form_lie, fortsym_chart_form_flat, &
        fortsym_chart_form_sharp, fortsym_chart_form_volume, &
        fortsym_chart_form_from_tensor, fortsym_chart_tensor_from_form, &
        fortsym_chart_form_star_metric, fortsym_chart_form_codifferential_metric, &
        fortsym_chart_form_laplace_de_rham_metric, fortsym_spacetime_metric_sqrtg, &
        fortsym_spacetime_metric_contravariant, fortsym_spacetime_metric_flat, &
        fortsym_spacetime_metric_sharp, fortsym_spacetime_metric_grad, &
        fortsym_spacetime_metric_divergence, fortsym_spacetime_metric_laplacian, &
        fortsym_spacetime_tensor_raise, fortsym_spacetime_tensor_lower, &
        fortsym_spacetime_tensor_density_factor, &
        fortsym_spacetime_tensor_permute, fortsym_spacetime_tensor_contract, &
        fortsym_spacetime_tensor_declare_symmetry, &
        fortsym_spacetime_tensor_symmetrize, &
        fortsym_spacetime_tensor_product, &
        fortsym_spacetime_tensor_covariant_diff, &
        fortsym_spacetime_tensor_covariant_divergence, &
        fortsym_spacetime_tensor_lie, &
        fortsym_spacetime_christoffel, &
        fortsym_spacetime_riemann, fortsym_spacetime_ricci, &
        fortsym_spacetime_scalar_curvature, fortsym_spacetime_einstein, &
        fortsym_spacetime_geodesic_residual, &
        fortsym_spacetime_form_d, fortsym_spacetime_form_closed, &
        fortsym_spacetime_form_wedge, fortsym_spacetime_form_volume, &
        fortsym_spacetime_form_from_tensor, fortsym_spacetime_tensor_from_form, &
        fortsym_spacetime_form_star, fortsym_spacetime_form_codifferential, &
        fortsym_spacetime_form_interior, fortsym_spacetime_form_lie, &
        fortsym_spacetime_form_laplace_de_rham, fortsym_spacetime_field_strength, &
        fortsym_spacetime_gauge_transform, fortsym_spacetime_maxwell_residual
    public :: fortsym_complex_operation
    public :: fortsym_zero_test
    public :: fortsym_expr_kind, fortsym_expr_arity, fortsym_expr_argument
    public :: fortsym_expr_equal, fortsym_expr_node_count, &
        fortsym_expr_operation_count, fortsym_expr_free_symbols, &
        fortsym_expr_text, fortsym_emit_kernel
    public :: fortsym_expr_name, fortsym_expr_exact_text
    public :: fortsym_expr_int_value, fortsym_expr_real_value
    public :: fortsym_expr_is_number, fortsym_expr_is_algebraic

contains

    function c_derivation_begin(raw, hash, budget, message, capacity) &
            bind(c,name="fortsym_derivation_begin") result(status)
        type(c_ptr), value :: raw
        character(c_char), intent(in) :: hash(*)
        integer(c_int), value :: budget
        character(c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        call get_arena(raw,a,status,message,capacity)
        if (status/=FORTSYM_OK) return
        if (allocated(a%derivation) .or. budget<0 .or. budget>100000) then
            call fail_reason(status,message,capacity,FORTSYM_INVALID_ARGUMENT, &
                'derivation session already active or invalid budget')
            return
        end if
        if (associated(a%assumptions)) then
            if (.not. exportable_assumptions(a%assumptions,a%value)) then
                call fail_reason(status,message,capacity,FORTSYM_UNSUPPORTED, &
                    'derivation: unsupported initial assumption context')
                return
            end if
        end if
        allocate(a%derivation)
        call a%derivation%init(a%value,from_c_string(hash),int(budget))
        if (associated(a%assumptions)) &
            call clone_assumption_context(a%derivation%context,a%assumptions)
        if (len(a%derivation%failure)>0) call fail_reason(status,message, &
            capacity,FORTSYM_INVALID_ARGUMENT,a%derivation%failure)
    end function

    function c_derivation_end(raw,message,capacity) &
            bind(c,name="fortsym_derivation_end") result(status)
        type(c_ptr), value :: raw
        character(c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        call get_arena(raw,a,status,message,capacity)
        if (status/=FORTSYM_OK) return
        if (allocated(a%derivation)) deallocate(a%derivation)
    end function

    function c_derivation_observe(raw,operation,inputs,input_steps,count,observed,literal, &
            output_step,message,capacity) bind(c,name="fortsym_derivation_observe") result(status)
        type(c_ptr), value :: raw, observed
        type(c_ptr), intent(in) :: inputs(*)
        integer(c_int), intent(in) :: input_steps(*)
        integer(c_int), intent(out) :: output_step
        integer(c_size_t), value :: count
        character(c_char), intent(in) :: operation(*),literal(*)
        character(c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(expr_t), allocatable :: values(:)
        type(expr_t) :: value
        logical :: ok
        integer :: k
        character(:), allocatable :: why
        output_step=0_c_int
        call get_arena(raw,a,status,message,capacity)
        if (status/=FORTSYM_OK) return
        if (.not. allocated(a%derivation) .or. count>64_c_size_t) then
            call fail(status,message,capacity,FORTSYM_INVALID_ARGUMENT)
            return
        end if
        allocate(values(int(count)))
        do k=1,int(count)
            call get_expr(inputs(k),owner,values(k),status,message,capacity)
            if (status/=FORTSYM_OK) return
        end do
        call get_expr(observed,owner,value,status,message,capacity)
        if (status/=FORTSYM_OK) return
        call a%derivation%observe(from_c_string(operation),values,value, &
            from_c_string(literal),ok,why,int(input_steps(:int(count))))
        if (.not. ok) call fail_reason(status,message,capacity, &
            FORTSYM_UNSUPPORTED,why)
        if (ok) output_step=int(a%derivation%n,c_int)
    end function

    function c_derivation_assume(raw,expression,step,facts,message,capacity) &
            bind(c,name="fortsym_derivation_assume") result(status)
        type(c_ptr), value :: raw, expression
        integer(c_int), value :: facts,step
        character(c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: value
        logical :: ok
        character(:), allocatable :: why
        call get_arena(raw,a,status,message,capacity)
        if (status/=FORTSYM_OK) return
        if (.not. allocated(a%derivation)) then
            call fail(status,message,capacity,FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_expr(expression,owner,value,status,message,capacity)
        if (status/=FORTSYM_OK) return
        call a%derivation%assume(value,int(facts),ok,why,int(step))
        if (.not. ok) call fail_reason(status,message,capacity,FORTSYM_UNSUPPORTED,why)
    end function

    function c_derivation_directive(raw,operation,expression,step,label,message,capacity) &
            bind(c,name="fortsym_derivation_directive") result(status)
        type(c_ptr), value :: raw, expression
        integer(c_int), value :: step
        character(c_char), intent(in) :: operation(*),label(*)
        character(c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: value
        logical :: ok
        character(:), allocatable :: why, op
        call get_arena(raw,a,status,message,capacity)
        if (status/=FORTSYM_OK) return
        if (.not. allocated(a%derivation)) then
            call fail(status,message,capacity,FORTSYM_INVALID_ARGUMENT)
            return
        end if
        op=from_c_string(operation)
        if (op=='refuse') then
            call a%derivation%refuse(from_c_string(label))
            call fail_reason(status,message,capacity,FORTSYM_UNSUPPORTED, &
                a%derivation%failure)
            return
        end if
        call get_expr(expression,owner,value,status,message,capacity)
        if (status/=FORTSYM_OK) return
        select case(op)
        case('name')
            call a%derivation%name(value,from_c_string(label),ok,why,int(step))
        case('condition_nonzero')
            call a%derivation%condition(value,from_c_string(label),ok,why,int(step))
        case('zero','unknown')
            call a%derivation%check(value,op,from_c_string(label),ok,why,int(step))
        case default
            call a%derivation%refuse('unsupported directive: '//op)
            ok=.false.
            why=a%derivation%failure
        end select
        if (.not. ok) call fail_reason(status,message,capacity,FORTSYM_UNSUPPORTED,why)
    end function

    function c_derivation_export(raw,buffer,capacity,required,message,message_capacity) &
            bind(c,name="fortsym_derivation_export") result(status)
        type(c_ptr), value :: raw
        character(c_char), intent(out) :: buffer(*),message(*)
        integer(c_size_t), value :: capacity,message_capacity
        integer(c_size_t), intent(out) :: required
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        character(:), allocatable :: source,why
        logical :: ok
        required=0_c_size_t
        call get_arena(raw,a,status,message,message_capacity)
        if (status/=FORTSYM_OK) return
        if (.not. allocated(a%derivation)) then
            call fail(status,message,message_capacity,FORTSYM_INVALID_ARGUMENT)
            return
        end if
        source=a%derivation%export_sympy(ok,why)
        if (.not. ok) then
            call fail_reason(status,message,message_capacity,FORTSYM_UNSUPPORTED,why)
            return
        end if
        call put_text(str(source),buffer,capacity,required,status,message,message_capacity)
    end function


    function fortsym_abi_version() bind(c, name="fortsym_abi_version") result(v)
        integer(c_int) :: v
        v = 103_c_int
    end function fortsym_abi_version

    function fortsym_arena_new(out, message, capacity) &
            bind(c, name="fortsym_arena_new") result(status)
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a

        ! `out` is a pointer-to-pointer in C and therefore arrives as a C
        ! address, not as a Fortran VALUE result.  The helper writes it below.
        status = FORTSYM_INVALID_ARGUMENT
        call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
        if (.not. c_associated(out)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        allocate (a)
        call a%value%init()
        allocate (a%assumptions)
        call init_assumption_context(a%assumptions, a%value)
        a%engine = make_native_engine(a%value)
        call c_store_pointer(out, c_loc(a))
        status = FORTSYM_OK
    end function fortsym_arena_new

    subroutine fortsym_arena_free(raw) bind(c, name="fortsym_arena_free")
        type(c_ptr), value :: raw
        type(arena_owner_t), pointer :: a

        if (.not. c_associated(raw)) return
        call c_f_pointer(raw, a)
        if (.not. associated(a)) return
        call release_arena(a)
    end subroutine fortsym_arena_free

    function fortsym_int(raw, value, out, message, capacity) &
            bind(c, name="fortsym_int") result(status)
        type(c_ptr), value :: raw, out
        integer(c_int64_t), value :: value
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = num(a%value, int(value, kind=8))
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_int

    function fortsym_rational(raw, numerator, denominator, out, message, capacity) &
            bind(c, name="fortsym_rational") result(status)
        type(c_ptr), value :: raw, out
        integer(c_int64_t), value :: numerator, denominator
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (denominator == 0_c_int64_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        e = rat(a%value, int(numerator, kind=8), int(denominator, kind=8))
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_rational

    function fortsym_real(raw, value, out, message, capacity) &
            bind(c, name="fortsym_real") result(status)
        type(c_ptr), value :: raw, out
        real(c_double), value :: value
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = real_expr(a%value, value)
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_real

    function fortsym_exact(raw, value, out, message, capacity) &
            bind(c, name="fortsym_exact") result(status)
        type(c_ptr), value :: raw, out
        character(kind=c_char), intent(in) :: value(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e
        character(:), allocatable :: text
        logical :: ok

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        text = from_c_string(value)
        e = exact(a%value, text, ok)
        if (.not. ok) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_exact

    function fortsym_symbol(raw, name, out, message, capacity) &
            bind(c, name="fortsym_symbol") result(status)
        type(c_ptr), value :: raw, out
        character(kind=c_char), intent(in) :: name(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (len(from_c_string(name)) == 0) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        e = sym(a%value, from_c_string(name))
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_symbol

    function c_fortsym_assume(raw, expression_raw, fact, message, capacity) &
            bind(c, name="fortsym_assume") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), value :: fact
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        character(:), allocatable :: why
        logical :: fact_ok

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (fact /= FACT_REAL .and. fact /= FACT_ZERO .and. &
            fact /= FACT_NEGATIVE .and. fact /= FACT_NONPOSITIVE .and. &
            fact /= FACT_POSITIVE .and. fact /= FACT_NONNEGATIVE .and. &
            fact /= FACT_NONZERO .and. fact /= FACT_INTEGER .and. &
            fact /= FACT_RATIONAL .and. fact /= FACT_ALGEBRAIC) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call record_assumption(a%assumptions, expression, int(fact), &
            fact_ok, why)
        if (.not. fact_ok) then
            call fail_reason(status, message, capacity, FORTSYM_CONFLICT, why)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end function c_fortsym_assume

    function fortsym_assume_relation(raw, relation_raw, message, capacity) &
            bind(c, name="fortsym_assume_relation") result(status)
        type(c_ptr), value :: raw, relation_raw
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, relation_arena
        type(expr_owner_t), pointer :: relation_owner
        type(expr_t) :: relation
        character(:), allocatable :: why
        logical :: ok

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(relation_raw, relation_owner, relation, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        relation_arena => relation_owner%arena
        if (.not. associated(relation_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call record_relation(a%assumptions, relation, ok, why)
        if (.not. ok) then
            if (index(why, "contradictory assumptions:") == 1) then
                call fail_reason(status, message, capacity, FORTSYM_CONFLICT, why)
            else
                call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            end if
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end function fortsym_assume_relation

    function fortsym_assumption_push(raw, message, capacity) &
            bind(c, name="fortsym_assumption_push") result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(assumption_frame_t), pointer :: frame

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return

        allocate (frame)
        frame%context => a%assumptions
        frame%previous => a%assumption_stack
        allocate (a%assumptions)
        call clone_assumption_context(a%assumptions, frame%context)
        a%assumption_stack => frame
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end function fortsym_assumption_push

    function fortsym_assumption_pop(raw, message, capacity) &
            bind(c, name="fortsym_assumption_pop") result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(assumption_frame_t), pointer :: frame
        type(assumption_context_t), pointer :: current

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(a%assumption_stack)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if

        frame => a%assumption_stack
        current => a%assumptions
        if (associated(current)) deallocate (current)
        a%assumptions => frame%context
        a%assumption_stack => frame%previous
        nullify (frame%context, frame%previous)
        deallocate (frame)
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end function fortsym_assumption_pop

    function fortsym_assumption_has(raw, expression_raw, fact, known, &
            message, capacity) bind(c, name="fortsym_assumption_has") &
            result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), value :: fact
        integer(c_int), intent(out) :: known
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: fact_known

        known = 0_c_int
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (fact /= FACT_REAL .and. fact /= FACT_ZERO .and. &
            fact /= FACT_NEGATIVE .and. fact /= FACT_NONPOSITIVE .and. &
            fact /= FACT_POSITIVE .and. fact /= FACT_NONNEGATIVE .and. &
            fact /= FACT_NONZERO .and. fact /= FACT_INTEGER .and. &
            fact /= FACT_RATIONAL .and. fact /= FACT_ALGEBRAIC) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call assumption_has(a%assumptions, expression, int(fact), fact_known)
        if (fact_known) known = 1_c_int
        status = FORTSYM_OK
    end function fortsym_assumption_has

    function fortsym_constant(raw, name, out, message, capacity) &
            bind(c, name="fortsym_constant") result(status)
        type(c_ptr), value :: raw, out
        character(kind=c_char), intent(in) :: name(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (len(from_c_string(name)) == 0) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        e = const(a%value, from_c_string(name))
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_constant

    function fortsym_add(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_add") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, e

        call begin_output(out, message, capacity)
        call get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = left + right
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_add

    function fortsym_subtract(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_subtract") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, e

        call begin_output(out, message, capacity)
        call get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = left - right
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_subtract

    function fortsym_multiply(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_multiply") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, e

        call begin_output(out, message, capacity)
        call get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = left*right
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_multiply

    function fortsym_divide(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_divide") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, e

        call begin_output(out, message, capacity)
        call get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = left/right
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_divide

    function fortsym_power(raw, base_raw, exponent_raw, out, message, capacity) &
            bind(c, name="fortsym_power") result(status)
        type(c_ptr), value :: raw, base_raw, exponent_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: bp, ep
        type(expr_t) :: base, exponent, e

        call begin_output(out, message, capacity)
        call get_binary(raw, base_raw, exponent_raw, a, bp, ep, base, exponent, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        e = base**exponent
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_power

    function fortsym_add_many(raw, args, count, out, message, capacity) &
            bind(c, name="fortsym_add_many") result(status)
        type(c_ptr), value :: raw, out
        type(c_ptr), intent(in) :: args(*)
        integer(c_size_t), value :: count, capacity
        character(kind=c_char), intent(out) :: message(*)
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: p
        type(expr_t), allocatable :: values(:)
        type(expr_t) :: e
        integer :: k, n

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (count == 0_c_size_t .or. count > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        n = int(count)
        allocate (values(n))
        do k = 1, n
            call get_expr(args(k), p, values(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(p%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        e = values(1)
        do k = 2, n
            e = e + values(k)
        end do
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_add_many

    function fortsym_function(raw, name, args, count, out, message, capacity) &
            bind(c, name="fortsym_function") result(status)
        type(c_ptr), value :: raw, out
        character(kind=c_char), intent(in) :: name(*)
        type(c_ptr), intent(in) :: args(*)
        integer(c_size_t), value :: count, capacity
        character(kind=c_char), intent(out) :: message(*)
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: p
        type(expr_t), allocatable :: values(:)
        type(expr_t) :: e
        character(:), allocatable :: head
        integer :: k, n

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        head = from_c_string(name)
        if (len(head) == 0) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (count > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        n = int(count)
        allocate (values(n))
        do k = 1, n
            call get_expr(args(k), p, values(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(p%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        if (n == 0) then
            e = func_in(a%value, head)
        else
            e = func(head, values)
        end if
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_function

    function fortsym_relation(raw, left_raw, right_raw, relation_kind, out, &
            message, capacity) bind(c, name="fortsym_relation") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        integer(c_int), value :: relation_kind
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, relation
        character(:), allocatable :: name
        integer :: ids(2)

        call begin_output(out, message, capacity)
        call get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        select case (relation_kind)
        case (1_c_int)
            name = "Equal"
        case (2_c_int)
            name = "Unequal"
        case (3_c_int)
            name = "Less"
        case (4_c_int)
            name = "LessEqual"
        case (5_c_int)
            name = "Greater"
        case (6_c_int)
            name = "GreaterEqual"
        case default
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end select
        ids(1) = left%id
        ids(2) = right%id
        relation%a => a%value
        relation%id = a%value%func(name, ids)
        relation%generation = left%generation
        call make_handle(a, relation, out, status, message, capacity)
    end function fortsym_relation

    function fortsym_substitute(raw, expression_raw, old_raw, new_raw, out, &
            message, capacity) bind(c, name="fortsym_substitute") result(status)
        type(c_ptr), value :: raw, expression_raw, old_raw, new_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, op, np
        type(expr_t) :: expression, old_expression, new_expression, e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(old_raw, op, old_expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(new_raw, np, new_expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a) .or. &
            .not. associated(op%arena, a) .or. .not. associated(np%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        e = subs(expression, old_expression, new_expression)
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_substitute

    function fortsym_substitute_many(raw, expression_raw, old_raw, new_raw, &
            count, out, message, capacity) bind(c, &
            name="fortsym_substitute_many") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        type(c_ptr), intent(in) :: old_raw(*), new_raw(*)
        integer(c_size_t), value :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, op, np
        type(expr_t) :: expression, e
        type(expr_t), allocatable :: old_values(:), new_values(:)
        integer :: k, n

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (count > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        n = int(count)
        allocate (old_values(n), new_values(n))
        do k = 1, n
            call get_expr(old_raw(k), op, old_values(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(op%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(new_raw(k), np, new_values(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(np%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        e = subs_many(expression, old_values, new_values)
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_substitute_many

    function fortsym_differentiate(raw, expression_raw, variable_raw, out, &
            message, capacity) bind(c, name="fortsym_differentiate") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable, e

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a) .or. .not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        e = diff(expression, variable)
        call make_handle(a, e, out, status, message, capacity)
    end function fortsym_differentiate

    function fortsym_chart_sqrtg(raw, coordinates, position, dimension, out, &
            message, capacity) bind(c, name="fortsym_chart_sqrtg") result(status)
        type(c_ptr), value :: raw, out
        type(c_ptr), value :: coordinates, position
        integer(c_size_t), value :: dimension
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, dimension, chart, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = sqrtg(chart)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_sqrtg

    function fortsym_chart_surface_measure(raw, coordinates, position, &
            normal_index, out, message, capacity) bind(c, &
            name="fortsym_chart_surface_measure") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        integer(c_int), value :: normal_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (normal_index < 1_c_int .or. normal_index > int(DIM, c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = surface_measure(chart, int(normal_index))
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_surface_measure

    function fortsym_chart_flux_surface_average(raw, coordinates, position, &
            label_index, scalar, out, message, capacity) bind(c, &
            name="fortsym_chart_flux_surface_average") result(status)
        type(c_ptr), value :: raw, coordinates, position, scalar, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(flux_surface_t) :: surface
        type(expr_t) :: input, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        surface = flux_surface(chart, int(label_index))
        if (.not. flux_surface_valid(surface)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_scalar_input(a, scalar, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call flux_surface_average(surface, input, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_flux_surface_average

    function fortsym_chart_jacobian(raw, coordinates, position, dimension, out, &
            message, capacity) bind(c, name="fortsym_chart_jacobian") result(status)
        type(c_ptr), value :: raw, out
        type(c_ptr), value :: coordinates, position
        integer(c_size_t), value :: dimension
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, dimension, chart, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = jacobian(chart)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_jacobian

    function fortsym_chart_grad(raw, coordinates, position, scalar, out, &
            message, capacity) bind(c, name="fortsym_chart_grad") result(status)
        type(c_ptr), value :: raw, coordinates, position, scalar, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input, value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, scalar, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = grad(chart, input)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_grad

    function fortsym_chart_divergence(raw, coordinates, position, vector, out, &
            message, capacity) bind(c, name="fortsym_chart_divergence") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = divergence(chart, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_divergence

    function fortsym_chart_div_density(raw, coordinates, position, vector, out, &
            message, capacity) bind(c, name="fortsym_chart_div_density") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = div_density(chart, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_div_density

    function fortsym_chart_field_line_derivative(raw, coordinates, position, &
            vector, scalar, out, message, capacity) bind(c, &
            name="fortsym_chart_field_line_derivative") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, scalar, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: vector_value(DIM), scalar_value, value

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, vector_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, scalar, scalar_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = field_line_derivative(chart, vector_value, scalar_value)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_field_line_derivative

    function fortsym_chart_curl(raw, coordinates, position, covector, out, &
            message, capacity) bind(c, name="fortsym_chart_curl") result(status)
        type(c_ptr), value :: raw, coordinates, position, covector, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, covector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = curl(chart, input)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_curl

    function fortsym_chart_curl_density(raw, coordinates, position, covector, out, &
            message, capacity) bind(c, name="fortsym_chart_curl_density") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, covector, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, covector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = curl_density(chart, input)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_curl_density

    function fortsym_chart_laplacian(raw, coordinates, position, scalar, out, &
            message, capacity) bind(c, name="fortsym_chart_laplacian") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, scalar, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, scalar, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = laplacian(chart, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_laplacian

    function fortsym_chart_covariant_basis(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_covariant_basis") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value(DIM, DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = covariant_basis(chart)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_covariant_basis

    function fortsym_chart_reciprocal_basis(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_reciprocal_basis") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value(DIM, DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = reciprocal_basis(chart)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_reciprocal_basis

    function fortsym_chart_map_jacobian(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, out, message, &
            capacity) bind(c, name="fortsym_chart_map_jacobian") result(status)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: target_coordinates, target_position, forward, inverse
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_map_t) :: map
        type(expr_t) :: value(DIM, DIM)

        call get_chart_map_inputs(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, map, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = map_jacobian(map)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_map_jacobian

    function fortsym_chart_map_inverse_jacobian(raw, source_coordinates, &
            source_position, target_coordinates, target_position, forward, &
            inverse, out, message, capacity) bind(c, &
            name="fortsym_chart_map_inverse_jacobian") result(status)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: target_coordinates, target_position, forward, inverse
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_map_t) :: map
        type(expr_t) :: value(DIM, DIM)

        call get_chart_map_inputs(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, map, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = inverse_jacobian(map)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_map_inverse_jacobian

    function fortsym_chart_map_tensor(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, components, &
            rank, variance, density_weight, out, message, capacity) bind(c, &
            name="fortsym_chart_map_tensor") result(status)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: target_coordinates, target_position, forward, inverse
        type(c_ptr), value :: components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_map_t) :: map
        type(tensor_t) :: input, value

        call get_chart_map_inputs(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, map, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_for_chart(map%source, a, components, rank, variance, &
            density_weight, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = transform_tensor(map, input)
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_map_tensor

    function fortsym_chart_map_form(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, components, &
            degree, out, message, capacity) bind(c, &
            name="fortsym_chart_map_form") result(status)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: target_coordinates, target_position, forward, inverse
        type(c_ptr), value :: components, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_map_t) :: map
        type(form_t) :: input, value

        call get_chart_map_inputs(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, map, a, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(map%source, a, components, degree, input, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        value = transform_form(map, input)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_map_form

    function fortsym_chart_map_compose(raw, source_coordinates, source_position, &
            middle_coordinates, middle_position, target_coordinates, target_position, &
            first_forward, first_inverse, following_forward, following_inverse, &
            forward_out, inverse_out, message, capacity) bind(c, &
            name="fortsym_chart_map_compose") result(status)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: middle_coordinates, middle_position
        type(c_ptr), value :: target_coordinates, target_position
        type(c_ptr), value :: first_forward, first_inverse
        type(c_ptr), value :: following_forward, following_inverse
        type(c_ptr), value :: forward_out, inverse_out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, following_a
        type(chart_map_t) :: first, following, result

        call get_chart_map_inputs(raw, source_coordinates, source_position, &
            middle_coordinates, middle_position, first_forward, first_inverse, &
            first, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_map_inputs(raw, middle_coordinates, middle_position, &
            target_coordinates, target_position, following_forward, &
            following_inverse, following, following_a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(following_a, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        result = compose_maps(first, following)
        if (.not. associated(result%source%a)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_expr_array(a, result%forward, forward_out, DIM, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        call make_expr_array(a, result%inverse, inverse_out, DIM, status, &
            message, capacity)
    end function fortsym_chart_map_compose

    function fortsym_chart_metric_covariant(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_metric_covariant") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_covariant_tensor(chart)
        call make_tensor_array(a, value, 2, out, status, message, capacity)
    end function fortsym_chart_metric_covariant

    function fortsym_chart_metric_contravariant(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_metric_contravariant") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_contravariant_tensor(chart)
        call make_tensor_array(a, value, 2, out, status, message, capacity)
    end function fortsym_chart_metric_contravariant

    function fortsym_chart_christoffel(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_christoffel") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = christoffel_tensor(chart)
        call make_tensor_array(a, value, 3, out, status, message, capacity)
    end function fortsym_chart_christoffel

    function fortsym_chart_covariant_diff(raw, coordinates, position, components, &
            rank, variance, density_weight, out, message, capacity) &
            bind(c, name="fortsym_chart_covariant_diff") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value
        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = covariant_diff(chart, input)
        call make_tensor_array(a, value, int(rank) + 1, out, status, message, &
            capacity)
    end function fortsym_chart_covariant_diff

    function fortsym_chart_covariant_divergence(raw, coordinates, position, &
            components, rank, variance, density_weight, out, message, capacity) &
            bind(c, name="fortsym_chart_covariant_divergence") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = covariant_divergence(chart, input)
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank) - 1, out, status, message, &
            capacity)
    end function fortsym_chart_covariant_divergence

    function fortsym_chart_tensor_raise(raw, coordinates, position, components, &
            rank, variance, density_weight, slot, out, message, capacity) &
            bind(c, name="fortsym_chart_tensor_raise") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank, slot
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (slot < 1_c_size_t .or. slot > rank) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = raise_tensor(chart, input, int(slot))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_raise

    function fortsym_chart_tensor_lower(raw, coordinates, position, components, &
            rank, variance, density_weight, slot, out, message, capacity) &
            bind(c, name="fortsym_chart_tensor_lower") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank, slot
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (slot < 1_c_size_t .or. slot > rank) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = lower_tensor(chart, input, int(slot))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_lower

    function fortsym_chart_tensor_density(raw, coordinates, position, components, &
            rank, variance, density_weight, new_density_weight, out, message, &
            capacity) bind(c, name="fortsym_chart_tensor_density") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight, new_density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = density_tensor(input, int(new_density_weight))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_density

    function fortsym_chart_tensor_density_factor(raw, coordinates, position, &
            components, rank, variance, density_weight, factor, out, message, &
            capacity) bind(c, name="fortsym_chart_tensor_density_factor") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, &
            factor, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value
        type(expr_t) :: factor_value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, factor, factor_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = density_factor_tensor(input, factor_value)
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_density_factor

    function fortsym_chart_tensor_permute(raw, coordinates, position, components, &
            rank, variance, density_weight, order, out, message, capacity) &
            bind(c, name="fortsym_chart_tensor_permute") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, order, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value
        integer(c_int), pointer :: order_values(:)
        integer :: order_fortran(MAX_RANK), shape(1), k

        if (rank < 1_c_size_t .or. rank > int(MAX_RANK, c_size_t) .or. &
            .not. c_associated(order)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape(1) = int(rank)
        call c_f_pointer(order, order_values, shape)
        order_fortran = 0
        do k = 1, int(rank)
            order_fortran(k) = int(order_values(k))
        end do
        value = permute_tensor(input, order_fortran(1:int(rank)))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_permute

    function fortsym_chart_tensor_contract(raw, coordinates, position, components, &
            rank, variance, density_weight, first_slot, second_slot, out, &
            message, capacity) bind(c, name="fortsym_chart_tensor_contract") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank, first_slot, second_slot
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank < 2_c_size_t .or. first_slot < 1_c_size_t .or. &
            first_slot > rank .or. second_slot < 1_c_size_t .or. &
            second_slot > rank .or. first_slot == second_slot) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = contract_slots(input, int(first_slot), int(second_slot))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank) - 2, out, status, message, &
            capacity)
    end function fortsym_chart_tensor_contract

    function fortsym_chart_tensor_product(raw, coordinates, position, &
            left_components, left_rank, left_variance, left_density_weight, &
            right_components, right_rank, right_variance, &
            right_density_weight, out, message, capacity) bind(c, &
            name="fortsym_chart_tensor_product") result(status)
        type(c_ptr), value :: raw, coordinates, position, left_components, &
            left_variance, right_components, right_variance, out
        integer(c_size_t), value :: left_rank, right_rank
        integer(c_int), value :: left_density_weight, right_density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: left, right, value

        call get_chart_tensor_input(raw, coordinates, position, left_components, &
            left_rank, left_variance, left_density_weight, chart, a, left, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_input(raw, coordinates, position, right_components, &
            right_rank, right_variance, right_density_weight, chart, a, right, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (left_rank + right_rank > int(MAX_RANK, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = tensor_product_native(left, right)
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(left_rank + right_rank), out, &
            status, message, capacity)
    end function fortsym_chart_tensor_product

    function fortsym_chart_tensor_symmetrize(raw, coordinates, position, components, &
            rank, variance, density_weight, first_slot, second_slot, &
            antisymmetric, out, message, capacity) bind(c, &
            name="fortsym_chart_tensor_symmetrize") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank, first_slot, second_slot
        integer(c_int), value :: density_weight, antisymmetric
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (first_slot < 1_c_size_t .or. first_slot > rank .or. &
            second_slot < 1_c_size_t .or. second_slot > rank .or. &
            first_slot == second_slot) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (antisymmetric == 0) then
            value = symmetrize_tensor(input, int(first_slot), int(second_slot))
        else
            value = antisymmetrize_tensor(input, int(first_slot), int(second_slot))
        end if
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_symmetrize

    function fortsym_chart_tensor_declare_symmetry(raw, coordinates, position, &
            components, rank, variance, density_weight, first_slot, second_slot, &
            symmetry, out, message, capacity) bind(c, &
            name="fortsym_chart_tensor_declare_symmetry") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank, first_slot, second_slot
        integer(c_int), value :: density_weight, symmetry
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input, value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (first_slot < 1_c_size_t .or. first_slot > rank .or. &
            second_slot < 1_c_size_t .or. second_slot > rank .or. &
            first_slot == second_slot .or. &
            (symmetry /= int(SYMMETRIC, c_int) .and. &
            symmetry /= int(ANTISYMMETRIC, c_int))) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = declare_symmetry(input, int(first_slot), int(second_slot), &
            int(symmetry))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_declare_symmetry

    function fortsym_chart_tensor_lie(raw, coordinates, position, &
            vector_components, vector_rank, vector_variance, &
            vector_density_weight, components, rank, variance, density_weight, &
            out, message, capacity) bind(c, name="fortsym_chart_tensor_lie") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector_components, &
            vector_variance, components, variance, out
        integer(c_size_t), value :: vector_rank, rank
        integer(c_int), value :: vector_density_weight, density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: vector_value, input, value

        call get_chart_tensor_input(raw, coordinates, position, &
            vector_components, vector_rank, vector_variance, &
            vector_density_weight, chart, a, vector_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (vector_rank /= 1_c_size_t .or. vector_density_weight /= 0_c_int .or. &
            vector_value%variance(1) /= 1) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = tensor_lie_derivative(chart, vector_value, input)
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_tensor_array(a, value, int(rank), out, status, message, capacity)
    end function fortsym_chart_tensor_lie

    function fortsym_chart_connection_torsion(raw, coordinates, position, &
            components, out, message, capacity) bind(c, &
            name="fortsym_chart_connection_torsion") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(tensor_t) :: value

        call get_chart_connection_input(raw, coordinates, position, components, &
            chart, a, connection, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = torsion(connection)
        call make_tensor_array(a, value, 3, out, status, message, capacity)
    end function fortsym_chart_connection_torsion

    function fortsym_chart_connection_nonmetricity(raw, coordinates, position, &
            components, metric_components, signature, orientation, out, message, &
            capacity) bind(c, name="fortsym_chart_connection_nonmetricity") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, components, &
            metric_components, signature, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(metric_t) :: metric
        type(expr_t) :: metric_values(DIM, DIM), coordinate_values(DIM)
        integer :: metric_signature_values(DIM)
        type(tensor_t) :: value

        call get_chart_connection_input(raw, coordinates, position, components, &
            chart, a, connection, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_metric_input(raw, metric_components, signature, orientation, a, &
            metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        metric_values = metric_covariant(metric)
        metric_signature_values = metric_signature(metric)
        coordinate_values = chart%u
        metric = metric_create(metric_values, metric_signature_values, &
            metric_orientation(metric), coordinate_values)
        if (.not. metric_valid(metric)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = nonmetricity(connection, metric)
        call make_tensor_array(a, value, 3, out, status, message, capacity)
    end function fortsym_chart_connection_nonmetricity

    function fortsym_chart_connection_covariant_diff(raw, coordinates, position, &
            connection_components, components, rank, variance, density_weight, &
            out, message, capacity) bind(c, &
            name="fortsym_chart_connection_covariant_diff") result(status)
        type(c_ptr), value :: raw, coordinates, position, connection_components, &
            components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(tensor_t) :: input, value

        call get_chart_connection_input(raw, coordinates, position, &
            connection_components, chart, a, connection, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_for_chart(chart, a, components, rank, variance, &
            density_weight, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = covariant_diff(connection, input)
        call make_tensor_array(a, value, int(rank) + 1, out, status, message, &
            capacity)
    end function fortsym_chart_connection_covariant_diff

    function fortsym_chart_connection_riemann(raw, coordinates, position, &
            components, convention, out, message, capacity) bind(c, &
            name="fortsym_chart_connection_riemann") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, out
        integer(c_int), value :: convention
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(tensor_t) :: value

        call get_chart_connection_input(raw, coordinates, position, components, &
            chart, a, connection, status, message, capacity, convention)
        if (status /= FORTSYM_OK) return
        value = riemann_tensor(connection)
        call make_tensor_array(a, value, 4, out, status, message, capacity)
    end function fortsym_chart_connection_riemann

    function fortsym_chart_connection_geodesic_residual(raw, coordinates, &
            position, components, curve, parameter, out, message, capacity) &
            bind(c, name="fortsym_chart_connection_geodesic_residual") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, components, curve, &
            parameter, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(expr_t) :: curve_value(DIM), parameter_value, value(DIM)
        type(c_ptr), pointer :: curve_values(:)
        integer :: i, shape(1)

        call get_chart_connection_input(raw, coordinates, position, components, &
            chart, a, connection, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. c_associated(curve) .or. .not. c_associated(parameter)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM
        call c_f_pointer(curve, curve_values, shape)
        do i = 1, DIM
            call get_expr(curve_values(i), owner, curve_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call get_expr(parameter, owner, parameter_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = geodesic_residual(connection, curve_value, parameter_value)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_connection_geodesic_residual

    function fortsym_chart_connection_covariant_divergence(raw, coordinates, &
            position, connection_components, components, rank, variance, &
            density_weight, out, message, capacity) bind(c, &
            name="fortsym_chart_connection_covariant_divergence") result(status)
        type(c_ptr), value :: raw, coordinates, position, connection_components, &
            components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(connection_t) :: connection
        type(tensor_t) :: input, value

        if (rank < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_chart_connection_input(raw, coordinates, position, &
            connection_components, chart, a, connection, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_for_chart(chart, a, components, rank, variance, &
            density_weight, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = covariant_divergence(connection, input)
        call make_tensor_array(a, value, int(rank) - 1, out, status, message, &
            capacity)
    end function fortsym_chart_connection_covariant_divergence

    function fortsym_chart_riemann(raw, coordinates, position, out, message, &
            capacity) bind(c, name="fortsym_chart_riemann") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = riemann_tensor(chart)
        call make_tensor_array(a, value, 4, out, status, message, capacity)
    end function fortsym_chart_riemann

    function fortsym_chart_first_bianchi_residual(raw, coordinates, position, &
            out, message, capacity) bind(c, &
            name="fortsym_chart_first_bianchi_residual") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = first_bianchi_residual(chart)
        call make_tensor_array(a, value, 4, out, status, message, capacity)
    end function fortsym_chart_first_bianchi_residual

    function fortsym_chart_second_bianchi_residual(raw, coordinates, position, &
            out, message, capacity) bind(c, &
            name="fortsym_chart_second_bianchi_residual") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = second_bianchi_residual(chart)
        call make_tensor_array(a, value, 5, out, status, message, capacity)
    end function fortsym_chart_second_bianchi_residual

    function fortsym_chart_geodesic_residual(raw, coordinates, position, curve, &
            parameter, out, message, capacity) bind(c, &
            name="fortsym_chart_geodesic_residual") result(status)
        type(c_ptr), value :: raw, coordinates, position, curve, parameter, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: curve_value(DIM), parameter_value, value(DIM)
        type(c_ptr), pointer :: curve_values(:)
        integer :: i, shape(1)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. c_associated(curve) .or. .not. c_associated(parameter)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM
        call c_f_pointer(curve, curve_values, shape)
        do i = 1, DIM
            call get_expr(curve_values(i), owner, curve_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call get_expr(parameter, owner, parameter_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = geodesic_residual(chart, curve_value, parameter_value)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_geodesic_residual

    function fortsym_chart_ricci(raw, coordinates, position, out, message, &
            capacity) bind(c, name="fortsym_chart_ricci") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = ricci_tensor(chart)
        call make_tensor_array(a, value, 2, out, status, message, capacity)
    end function fortsym_chart_ricci

    function fortsym_chart_scalar_curvature(raw, coordinates, position, out, &
            message, capacity) bind(c, name="fortsym_chart_scalar_curvature") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = scalar_curvature(chart)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_scalar_curvature

    function fortsym_chart_einstein(raw, coordinates, position, out, message, &
            capacity) bind(c, name="fortsym_chart_einstein") result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = einstein_tensor(chart)
        call make_tensor_array(a, value, 2, out, status, message, capacity)
    end function fortsym_chart_einstein

    function fortsym_chart_form_add(raw, coordinates, position, left, &
            left_degree, right, right_degree, out, message, capacity) &
            bind(c, name="fortsym_chart_form_add") result(status)
        type(c_ptr), value :: raw, coordinates, position, left, right, out
        integer(c_size_t), value :: left_degree, right_degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: left_value, right_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, left, left_degree, left_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, right, right_degree, right_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        value = add_forms(left_value, right_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_add

    function fortsym_chart_form_from_tensor(raw, coordinates, position, &
            components, rank, variance, density_weight, out, message, capacity) &
            bind(c, name="fortsym_chart_form_from_tensor") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, variance, out
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(tensor_t) :: input
        type(form_t) :: value

        call get_chart_tensor_input(raw, coordinates, position, components, rank, &
            variance, density_weight, chart, a, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = form_from_tensor(input)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_from_tensor

    function fortsym_chart_tensor_from_form(raw, coordinates, position, &
            components, degree, out, message, capacity) bind(c, &
            name="fortsym_chart_tensor_from_form") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input
        type(tensor_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, components, degree, input, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        value = tensor_from_form(chart, input)
        call make_tensor_array(a, value, int(degree), out, status, message, capacity)
    end function fortsym_chart_tensor_from_form

    function fortsym_chart_form_subtract(raw, coordinates, position, left, &
            left_degree, right, right_degree, out, message, capacity) &
            bind(c, name="fortsym_chart_form_subtract") result(status)
        type(c_ptr), value :: raw, coordinates, position, left, right, out
        integer(c_size_t), value :: left_degree, right_degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: left_value, right_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, left, left_degree, left_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, right, right_degree, right_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        value = subtract_forms(left_value, right_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_subtract

    function fortsym_chart_form_negate(raw, coordinates, position, input, degree, &
            out, message, capacity) bind(c, name="fortsym_chart_form_negate") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = negate_form(input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_negate

    function fortsym_chart_form_scale(raw, coordinates, position, input, degree, &
            factor, out, message, capacity) bind(c, name="fortsym_chart_form_scale") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, input, factor, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(form_t) :: input_value, value
        type(expr_t) :: factor_value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(factor, owner, factor_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = scale_form(input_value, factor_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_scale

    function fortsym_chart_form_d(raw, coordinates, position, input, degree, out, &
            message, capacity) bind(c, name="fortsym_chart_form_d") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = exterior_diff(chart, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_d

    function fortsym_chart_form_closed(raw, coordinates, position, input, degree, &
            verdict, message, capacity) bind(c, name="fortsym_chart_form_closed") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, input
        integer(c_size_t), value :: degree
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value
        type(engine_result_t) :: checked
        integer :: mask

        verdict = int(VERDICT_UNKNOWN, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        value = exterior_diff(chart, input_value)
        if (.not. form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call prepare_native_engine(a)
        verdict = int(VERDICT_TRUE, c_int)
        do mask = 0, 2**DIM - 1
            checked = a%engine%zero_test(value%component(mask))
            if (.not. checked%ok) then
                verdict = int(VERDICT_UNKNOWN, c_int)
                return
            end if
            if (checked%verdict == VERDICT_FALSE) then
                verdict = int(VERDICT_FALSE, c_int)
                return
            end if
            if (checked%verdict /= VERDICT_TRUE) then
                verdict = int(VERDICT_UNKNOWN, c_int)
            end if
        end do
    end function fortsym_chart_form_closed

    function fortsym_chart_form_wedge(raw, coordinates, position, left, &
            left_degree, right, right_degree, out, message, capacity) &
            bind(c, name="fortsym_chart_form_wedge") result(status)
        type(c_ptr), value :: raw, coordinates, position, left, right, out
        integer(c_size_t), value :: left_degree, right_degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: left_value, right_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, left, left_degree, left_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, right, right_degree, right_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        value = wedge(left_value, right_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_wedge

    function fortsym_chart_form_star(raw, coordinates, position, input, degree, out, &
            message, capacity) bind(c, name="fortsym_chart_form_star") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = hodge_star(chart, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_star

    function fortsym_chart_form_codifferential(raw, coordinates, position, input, &
            degree, out, message, capacity) bind(c, &
            name="fortsym_chart_form_codifferential") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = codifferential(chart, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_codifferential

    function fortsym_chart_form_laplace_de_rham(raw, coordinates, position, input, &
            degree, out, message, capacity) bind(c, &
            name="fortsym_chart_form_laplace_de_rham") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = laplace_de_rham(chart, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_laplace_de_rham

    function fortsym_chart_form_interior(raw, coordinates, position, vector, input, &
            degree, out, message, capacity) bind(c, name="fortsym_chart_form_interior") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value
        type(expr_t) :: vector_value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, vector_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = interior_product(chart, vector_value, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_interior

    function fortsym_chart_form_lie(raw, coordinates, position, vector, input, degree, &
            out, message, capacity) bind(c, name="fortsym_chart_form_lie") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value, value
        type(expr_t) :: vector_value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, vector_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = lie_derivative(chart, vector_value, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_lie

    function fortsym_chart_form_flat(raw, coordinates, position, vector, out, &
            message, capacity) bind(c, name="fortsym_chart_form_flat") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: value
        type(expr_t) :: vector_value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, vector_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = flat(chart, vector_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_flat

    function fortsym_chart_form_sharp(raw, coordinates, position, input, degree, out, &
            message, capacity) bind(c, name="fortsym_chart_form_sharp") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value
        type(expr_t) :: value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = sharp(chart, input_value)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_chart_form_sharp

    function fortsym_chart_form_volume(raw, coordinates, position, orientation, &
            out, message, capacity) bind(c, name="fortsym_chart_form_volume") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: value

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (orientation /= 1_c_int .and. orientation /= -1_c_int) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = volume_form(chart, int(orientation))
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_volume

    function fortsym_chart_b_cov(raw, coordinates, position, vector, out, &
            message, capacity) bind(c, name="fortsym_chart_b_cov") result(status)
        type(c_ptr), value :: raw, out
        type(c_ptr), value :: coordinates, position, vector
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(DIM)
        type(c_ptr), pointer :: output(:), vector_values(:)
        integer :: k, shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call c_f_pointer(vector, vector_values, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(vector_values(k), owner, input(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = b_cov(chart, input)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_b_cov

    function fortsym_chart_b_density(raw, coordinates, position, vector, out, &
            message, capacity) bind(c, name="fortsym_chart_b_density") result(status)
        type(c_ptr), value :: raw, out
        type(c_ptr), value :: coordinates, position, vector
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(DIM)
        type(c_ptr), pointer :: output(:), vector_values(:)
        integer :: k, shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call c_f_pointer(vector, vector_values, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(vector_values(k), owner, input(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = b_density(chart, input)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_b_density

    function fortsym_chart_b_flux_form(raw, coordinates, position, vector, orientation, &
            out, message, capacity) bind(c, name="fortsym_chart_b_flux_form") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM)
        type(form_t) :: value
        type(c_ptr), pointer :: output(:)
        integer :: shape(1)

        shape(1) = 8
        call c_f_pointer(out, output, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (orientation /= 1_c_int .and. orientation /= -1_c_int) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = b_flux_form(chart, input, int(orientation))
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_b_flux_form

    function fortsym_chart_b_con_form(raw, coordinates, position, input, degree, &
            orientation, out, message, capacity) bind(c, &
            name="fortsym_chart_b_con_form") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value
        type(expr_t) :: value(DIM)
        type(c_ptr), pointer :: output(:)
        integer :: shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (degree /= 2_c_size_t .or. (orientation /= 1_c_int .and. &
            orientation /= -1_c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_form_input(chart, a, input, degree, input_value, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        value = b_con_form(chart, input_value, int(orientation))
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_b_con_form

    function fortsym_chart_b_density_form(raw, coordinates, position, input, degree, &
            orientation, out, message, capacity) bind(c, &
            name="fortsym_chart_b_density_form") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_size_t), value :: degree
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(form_t) :: input_value
        type(tensor_t) :: value
        type(expr_t) :: components(DIM)
        type(c_ptr), pointer :: output(:)
        integer :: shape(1), indices(1), k

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (degree /= 2_c_size_t .or. (orientation /= 1_c_int .and. &
            orientation /= -1_c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_form_input(chart, a, input, degree, input_value, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        value = b_density_form(chart, input_value, int(orientation))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        do k = 1, DIM
            indices(1) = k
            components(k) = tensor_component(value, indices)
        end do
        call make_array_handles(a, components, output, status, message, capacity)
    end function fortsym_chart_b_density_form

    function fortsym_chart_flux_normal_residual(raw, coordinates, position, &
            vector, label_index, out, message, capacity) bind(c, &
            name="fortsym_chart_flux_normal_residual") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value
        type(flux_coordinate_t) :: owner

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        owner = flux_coordinates(chart, int(label_index))
        if (.not. flux_coordinate_valid(owner)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = flux_normal_residual(owner, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_flux_normal_residual

    function fortsym_chart_straight_field_line_residual(raw, coordinates, &
            position, vector, label_index, rotational_transform, out, message, &
            capacity) bind(c, name="fortsym_chart_straight_field_line_residual") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, &
            rotational_transform, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), iota, value
        type(flux_coordinate_t) :: owner

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, rotational_transform, iota, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        owner = flux_coordinates(chart, int(label_index))
        if (.not. flux_coordinate_valid(owner)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = straight_field_line_residual(owner, input, iota)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_straight_field_line_residual

    function fortsym_chart_clebsch_residuals(raw, coordinates, position, &
            vector, alpha, beta, label_index, out, message, capacity) bind(c, &
            name="fortsym_chart_clebsch_residuals") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, alpha, beta, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), alpha_value, beta_value
        type(expr_t) :: value(CLEBSCH_RESIDUAL_COUNT)
        type(flux_coordinate_t) :: owner

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, alpha, alpha_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, beta, beta_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        owner = flux_coordinates(chart, int(label_index), FLUX_CLEBSCH)
        if (.not. flux_coordinate_valid(owner)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = clebsch_residuals(owner, input, alpha_value, beta_value)
        call make_expr_array(a, value, out, CLEBSCH_RESIDUAL_COUNT, status, &
            message, capacity)
    end function fortsym_chart_clebsch_residuals

    function fortsym_chart_boozer_residuals(raw, coordinates, position, vector, &
            label_index, out, message, capacity) bind(c, &
            name="fortsym_chart_boozer_residuals") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: covariant(DIM), value(BOOZER_RESIDUAL_COUNT)
        type(flux_coordinate_t) :: owner

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, covariant, status, message, capacity)
        if (status /= FORTSYM_OK) return
        owner = flux_coordinates(chart, int(label_index), FLUX_BOOZER)
        if (.not. flux_coordinate_valid(owner)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = boozer_residuals(owner, covariant)
        call make_expr_array(a, value, out, BOOZER_RESIDUAL_COUNT, status, &
            message, capacity)
    end function fortsym_chart_boozer_residuals

    function fortsym_chart_hamada_residuals(raw, coordinates, position, vector, &
            label_index, out, message, capacity) bind(c, &
            name="fortsym_chart_hamada_residuals") result(status)
        type(c_ptr), value :: raw, coordinates, position, vector, out
        integer(c_int), value :: label_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(HAMADA_RESIDUAL_COUNT)
        type(flux_coordinate_t) :: owner

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        owner = flux_coordinates(chart, int(label_index), FLUX_HAMADA)
        if (.not. flux_coordinate_valid(owner)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = hamada_residuals(owner, input)
        call make_expr_array(a, value, out, HAMADA_RESIDUAL_COUNT, status, &
            message, capacity)
    end function fortsym_chart_hamada_residuals

    function fortsym_chart_h_cov(raw, coordinates, position, reluctivity, vector, &
            out, message, capacity) bind(c, name="fortsym_chart_h_cov") &
            result(status)
        type(c_ptr), value :: raw, reluctivity, vector, out
        type(c_ptr), value :: coordinates, position
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), nu(DIM, DIM), value(DIM)
        type(c_ptr), pointer :: output(:), vector_values(:), nu_values(:)
        integer :: i, j, flat, shape_vector(1), shape_matrix(1)

        shape_vector(1) = DIM
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(out, output, shape_vector)
        call c_f_pointer(vector, vector_values, shape_vector)
        call c_f_pointer(reluctivity, nu_values, shape_matrix)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, DIM
            call get_expr(vector_values(i), owner, input(i), status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(nu_values(flat), owner, nu(i, j), status, &
                    message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        value = h_cov(chart, nu, input)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_h_cov

    function fortsym_chart_h_con(raw, coordinates, position, covariant, out, &
            message, capacity) bind(c, name="fortsym_chart_h_con") result(status)
        type(c_ptr), value :: raw, coordinates, position, covariant, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value(DIM)
        type(c_ptr), pointer :: output(:), covariant_values(:)
        integer :: k, shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call c_f_pointer(covariant, covariant_values, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(covariant_values(k), owner, input(k), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = h_con(chart, input)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_h_con

    function fortsym_chart_b_fourier(raw, coordinates, position, potential, &
            mode, out, message, capacity) bind(c, name="fortsym_chart_b_fourier") &
            result(status)
        type(c_ptr), value :: raw, mode, out
        type(c_ptr), value :: coordinates, position, potential
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), mode_value, value(DIM)
        type(c_ptr), pointer :: output(:), potential_values(:)
        integer :: k, shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call c_f_pointer(potential, potential_values, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(potential_values(k), owner, input(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call get_expr(mode, owner, mode_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = b_fourier(chart, input, mode_value)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_b_fourier

    function fortsym_chart_b_fourier_density(raw, coordinates, position, &
            potential, mode, out, message, capacity) bind(c, &
            name="fortsym_chart_b_fourier_density") result(status)
        type(c_ptr), value :: raw, mode, out
        type(c_ptr), value :: coordinates, position, potential
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), mode_value, value(DIM)
        type(c_ptr), pointer :: output(:), potential_values(:)
        integer :: k, shape(1)

        shape(1) = DIM
        call c_f_pointer(out, output, shape)
        call c_f_pointer(potential, potential_values, shape)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(potential_values(k), owner, input(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call get_expr(mode, owner, mode_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = b_fourier_density(chart, input, mode_value)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_b_fourier_density

    function fortsym_chart_j_fourier(raw, coordinates, position, reluctivity, &
            potential, mode, out, message, capacity) bind(c, &
            name="fortsym_chart_j_fourier") result(status)
        type(c_ptr), value :: raw, reluctivity, potential, mode, out
        type(c_ptr), value :: coordinates, position
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), nu(DIM, DIM), mode_value, value(DIM)
        type(c_ptr), pointer :: output(:), potential_values(:), nu_values(:)
        integer :: i, j, flat, shape_vector(1), shape_matrix(1)

        shape_vector(1) = DIM
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(out, output, shape_vector)
        call c_f_pointer(potential, potential_values, shape_vector)
        call c_f_pointer(reluctivity, nu_values, shape_matrix)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, DIM
            call get_expr(potential_values(i), owner, input(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(nu_values(flat), owner, nu(i, j), status, &
                    message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        call get_expr(mode, owner, mode_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = j_fourier(chart, nu, input, mode_value)
        call make_array_handles(a, value, output, status, message, capacity)
    end function fortsym_chart_j_fourier

    function fortsym_chart_reluctivity_density_scalar(raw, coordinates, &
            position, physical, out, message, capacity) bind(c, &
            name="fortsym_chart_reluctivity_density_scalar") result(status)
        type(c_ptr), value :: raw, coordinates, position, physical, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: physical_value, value(DIM, DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(physical, owner, physical_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call reluctivity_density(chart, physical_value, value)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_reluctivity_density_scalar

    function fortsym_chart_reluctivity_density_matrix(raw, coordinates, &
            position, physical, out, message, capacity) bind(c, &
            name="fortsym_chart_reluctivity_density_matrix") result(status)
        type(c_ptr), value :: raw, coordinates, position, physical, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: physical_value(DIM, DIM), value(DIM, DIM)
        type(c_ptr), pointer :: physical_values(:)
        integer :: i, j, flat, shape_matrix(1)

        if (.not. c_associated(physical)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(physical, physical_values, shape_matrix)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(physical_values(flat), owner, &
                    physical_value(i, j), status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        call reluctivity_density(chart, physical_value, value)
        call make_chart_matrix_array(a, value, out, status, message, capacity)
    end function fortsym_chart_reluctivity_density_matrix

    function fortsym_chart_fourier_weak_form(raw, coordinates, position, &
            reluctivity, mode, branch, trial_space, test_space, &
            trial_components, test_components, boundary_trace, &
            longitudinal_diffusion, &
            transverse_curl_coefficient, transverse_mass, &
            message, capacity) bind(c, name="fortsym_chart_fourier_weak_form") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity
        integer(c_int), value :: mode
        integer(c_int), intent(out) :: branch, trial_space, test_space
        integer(c_int), intent(out) :: trial_components, test_components
        integer(c_int), intent(out) :: boundary_trace
        type(c_ptr), value :: longitudinal_diffusion
        type(c_ptr), value :: transverse_curl_coefficient, transverse_mass
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), value_curl
        type(expr_t) :: value_diffusion(4), value_mass(4)
        type(fourier_constitutive_t) :: material
        type(fourier_weak_form_t) :: form
        type(c_ptr), pointer :: reluctivity_values(:)
        integer :: i, j, flat, shape_matrix(1)

        branch = 0_c_int
        trial_space = 0_c_int
        test_space = 0_c_int
        trial_components = 0_c_int
        test_components = 0_c_int
        boundary_trace = 0_c_int
        call prepare_expr_array(longitudinal_diffusion, 4, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call begin_output(transverse_curl_coefficient, message, capacity)
        call prepare_expr_array(transverse_mass, 4, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        form = fourier_weak_form(chart, material, int(mode))
        if (.not. form%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        branch = int(form%branch, c_int)
        trial_space = int(form%trial_space, c_int)
        test_space = int(form%test_space, c_int)
        trial_components = int(form%trial_components, c_int)
        test_components = int(form%test_components, c_int)
        boundary_trace = int(form%boundary_trace, c_int)
        value_curl = form%transverse_curl_coefficient
        flat = 0
        do j = 1, 2
            do i = 1, 2
                flat = flat + 1
                value_diffusion(flat) = form%longitudinal_diffusion(i, j)
                value_mass(flat) = form%transverse_mass(i, j)
            end do
        end do
        call make_handle(a, value_curl, transverse_curl_coefficient, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        call make_expr_array(a, value_diffusion, longitudinal_diffusion, 4, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call make_expr_array(a, value_mass, transverse_mass, 4, status, &
            message, capacity)
    end function fortsym_chart_fourier_weak_form

    function fortsym_chart_fourier_source(raw, coordinates, position, current, &
            mode, branch, components, out, message, capacity) bind(c, &
            name="fortsym_chart_fourier_source") result(status)
        type(c_ptr), value :: raw, coordinates, position, current, out
        integer(c_int), value :: mode
        integer(c_int), intent(out) :: branch, components
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: source_value, source_pair(2)
        type(fourier_source_t) :: source
        type(c_ptr), pointer :: current_values(:)
        integer :: shape(1)

        branch = 0_c_int
        components = 0_c_int
        call prepare_expr_array(out, 2, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape(1) = 2
        call c_f_pointer(current, current_values, shape)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(current_values(1), owner, source_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (mode == 0) then
            source = fourier_source(chart, source_value, int(mode))
        else
            call get_expr(current_values(2), owner, source_pair(2), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            source_pair(1) = source_value
            source = fourier_source(chart, source_pair, int(mode))
        end if
        if (.not. source%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        branch = int(source%branch, c_int)
        components = int(source%components, c_int)
        call make_expr_array(a, source%value, out, 2, status, message, capacity)
    end function fortsym_chart_fourier_source

    function fortsym_chart_fourier_load(raw, coordinates, position, input, &
            trace, mode, branch, components, out, message, capacity) bind(c, &
            name="fortsym_chart_fourier_load") result(status)
        type(c_ptr), value :: raw, coordinates, position, input, out
        integer(c_int), value :: trace, mode
        integer(c_int), intent(out) :: branch, components
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: load_value, load_pair(2)
        type(fourier_load_t) :: load
        type(c_ptr), pointer :: input_values(:)
        integer :: shape(1)

        branch = 0_c_int
        components = 0_c_int
        call prepare_expr_array(out, 2, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape(1) = 2
        call c_f_pointer(input, input_values, shape)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(input_values(1), owner, load_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (mode == 0) then
            load = fourier_load(chart, load_value, int(trace), int(mode))
        else
            call get_expr(input_values(2), owner, load_pair(2), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            load_pair(1) = load_value
            load = fourier_load(chart, load_pair, int(trace), int(mode))
        end if
        if (.not. load%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        branch = int(load%branch, c_int)
        components = int(load%components, c_int)
        call make_expr_array(a, load%value, out, 2, status, message, capacity)
    end function fortsym_chart_fourier_load

    function fortsym_chart_fourier_longitudinal_flux(raw, coordinates, position, &
            reluctivity, potential, component, out, message, capacity) &
            bind(c, name="fortsym_chart_fourier_longitudinal_flux") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        integer(c_int), value :: component
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), potential_value, value
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:)
        integer :: i, j, flat, shape_matrix(1)

        call begin_output(out, message, capacity)
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(potential, owner, potential_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = fourier_longitudinal_flux(chart, material, potential_value, &
            int(component))
        if (.not. is_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_fourier_longitudinal_flux

    function fortsym_chart_fourier_transverse_flux(raw, coordinates, position, &
            reluctivity, potential, out, message, capacity) &
            bind(c, name="fortsym_chart_fourier_transverse_flux") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), input(2), value
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:), potential_values(:)
        integer :: i, j, flat, shape_matrix(1), shape_pair(1)

        call begin_output(out, message, capacity)
        shape_matrix(1) = DIM*DIM
        shape_pair(1) = 2
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call c_f_pointer(potential, potential_values, shape_pair)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, 2
            call get_expr(potential_values(i), owner, input(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = fourier_transverse_flux(chart, material, input)
        if (.not. is_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_fourier_transverse_flux

    function fortsym_chart_fourier_longitudinal_boundary_flux(raw, coordinates, &
            position, reluctivity, potential, normal, out, message, capacity) &
            bind(c, name="fortsym_chart_fourier_longitudinal_boundary_flux") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: normal, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), normal_value(2), potential_value, value
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:), normal_values(:)
        integer :: i, j, flat, shape_matrix(1), shape_pair(1)

        call begin_output(out, message, capacity)
        shape_matrix(1) = DIM*DIM
        shape_pair(1) = 2
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call c_f_pointer(normal, normal_values, shape_pair)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(potential, owner, potential_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        do i = 1, 2
            call get_expr(normal_values(i), owner, normal_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = fourier_longitudinal_boundary_flux(chart, material, &
            potential_value, normal_value)
        if (.not. is_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_fourier_longitudinal_boundary_flux

    function fortsym_chart_fourier_transverse_boundary_flux(raw, coordinates, &
            position, reluctivity, potential, normal, out, message, capacity) &
            bind(c, name="fortsym_chart_fourier_transverse_boundary_flux") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: normal, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), input(2), normal_value(2), value(2)
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:), potential_values(:)
        type(c_ptr), pointer :: normal_values(:)
        integer :: i, j, flat, shape_matrix(1), shape_pair(1)

        call prepare_expr_array(out, 2, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape_matrix(1) = DIM*DIM
        shape_pair(1) = 2
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call c_f_pointer(potential, potential_values, shape_pair)
        call c_f_pointer(normal, normal_values, shape_pair)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, 2
            call get_expr(potential_values(i), owner, input(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(normal_values(i), owner, normal_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call fourier_transverse_boundary_flux(chart, material, input, &
            normal_value, value)
        call make_expr_array(a, value, out, 2, status, message, capacity)
    end function fortsym_chart_fourier_transverse_boundary_flux

    function fortsym_chart_fourier_transverse_boundary_contraction(raw, &
            coordinates, position, reluctivity, potential, normal, test, out, &
            message, capacity) bind(c, &
            name="fortsym_chart_fourier_transverse_boundary_contraction") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: normal, test, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), input(2), normal_value(2), test_value(2)
        type(expr_t) :: value
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:), potential_values(:)
        type(c_ptr), pointer :: normal_values(:), test_values(:)
        integer :: i, j, flat, shape_matrix(1), shape_pair(1)

        call begin_output(out, message, capacity)
        shape_matrix(1) = DIM*DIM
        shape_pair(1) = 2
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call c_f_pointer(potential, potential_values, shape_pair)
        call c_f_pointer(normal, normal_values, shape_pair)
        call c_f_pointer(test, test_values, shape_pair)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, 2
            call get_expr(potential_values(i), owner, input(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(normal_values(i), owner, normal_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(test_values(i), owner, test_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = fourier_transverse_boundary_contraction(chart, material, input, &
            normal_value, test_value)
        if (.not. is_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_fourier_transverse_boundary_contraction

    function fortsym_chart_fourier_longitudinal_residual(raw, coordinates, &
            position, reluctivity, potential, current, out, message, capacity) &
            bind(c, name="fortsym_chart_fourier_longitudinal_residual") &
            result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: current, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), value
        type(expr_t) :: potential_value, current_value
        type(c_ptr), pointer :: reluctivity_values(:)
        integer :: i, j, flat, shape_matrix(1)

        call begin_output(out, message, capacity)
        shape_matrix(1) = DIM*DIM
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(potential, owner, potential_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call get_expr(current, owner, current_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        value = fourier_longitudinal_residual(chart, fourier_constitutive(chart, nu), &
            potential_value, current_value)
        if (.not. is_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_fourier_longitudinal_residual

    function fortsym_chart_fourier_transverse_residual(raw, coordinates, &
            position, reluctivity, potential, current, mode, out, message, &
            capacity) bind(c, &
            name="fortsym_chart_fourier_transverse_residual") result(status)
        type(c_ptr), value :: raw, coordinates, position, reluctivity, potential
        type(c_ptr), value :: current, mode, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: nu(DIM, DIM), input(2), source(2), value(2)
        type(expr_t) :: mode_value
        type(fourier_constitutive_t) :: material
        type(c_ptr), pointer :: reluctivity_values(:), potential_values(:)
        type(c_ptr), pointer :: current_values(:), output(:)
        integer :: i, j, flat, shape_matrix(1), shape_pair(1)

        shape_matrix(1) = DIM*DIM
        shape_pair(1) = 2
        call c_f_pointer(reluctivity, reluctivity_values, shape_matrix)
        call c_f_pointer(potential, potential_values, shape_pair)
        call c_f_pointer(current, current_values, shape_pair)
        call c_f_pointer(out, output, shape_pair)
        call clear_array_outputs(output)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do i = 1, 2
            call get_expr(potential_values(i), owner, input(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(current_values(i), owner, source(i), status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(reluctivity_values(flat), owner, nu(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        call get_expr(mode, owner, mode_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        material = fourier_constitutive(chart, nu)
        if (.not. material%valid) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = fourier_transverse_residual(chart, material, input, source, &
            mode_value)
        call make_expr_array(a, value, out, 2, status, message, capacity)
    end function fortsym_chart_fourier_transverse_residual

    function fortsym_chart_current_compatibility(raw, coordinates, position, &
            current, mode, out, message, capacity) bind(c, &
            name="fortsym_chart_current_compatibility") result(status)
        type(c_ptr), value :: raw, coordinates, position, current, out
        integer(c_int), value :: mode
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(chart_t) :: chart
        type(expr_t) :: input(DIM), value
        type(c_ptr), pointer :: current_values(:)
        integer :: k, shape(1)

        call begin_output(out, message, capacity)
        shape(1) = DIM
        call c_f_pointer(current, current_values, shape)
        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        do k = 1, DIM
            call get_expr(current_values(k), owner, input(k), status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = current_compatibility(chart, input, int(mode))
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_chart_current_compatibility

    function fortsym_metric_sqrtg(raw, components, signature, orientation, out, &
            message, capacity) bind(c, name="fortsym_metric_sqrtg") result(status)
        type(c_ptr), value :: raw, components, signature, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_sqrtg(metric)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_sqrtg

    function fortsym_metric_volume_density(raw, components, signature, &
            orientation, out, message, capacity) bind(c, &
            name="fortsym_metric_volume_density") result(status)
        type(c_ptr), value :: raw, components, signature, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_volume_density(metric)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_volume_density

    function fortsym_metric_surface_measure(raw, components, signature, &
            orientation, normal_index, out, message, capacity) bind(c, &
            name="fortsym_metric_surface_measure") result(status)
        type(c_ptr), value :: raw, components, signature, out
        integer(c_int), value :: orientation, normal_index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (normal_index < 1_c_int .or. normal_index > int(DIM, c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = metric_surface_measure(metric, int(normal_index))
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_surface_measure

    function fortsym_metric_levi_civita(raw, components, signature, orientation, &
            variance, out, message, capacity) bind(c, &
            name="fortsym_metric_levi_civita") result(status)
        type(c_ptr), value :: raw, components, signature, out
        integer(c_int), value :: orientation, variance
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: value(DIM, DIM, DIM), flat_values(DIM*DIM*DIM)
        integer :: i, j, k, flat

        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_levi_civita(metric, int(variance))
        flat = 0
        do k = 1, DIM
            do j = 1, DIM
                do i = 1, DIM
                    flat = flat + 1
                    flat_values(flat) = value(i, j, k)
                end do
            end do
        end do
        call make_expr_array(a, flat_values, out, DIM*DIM*DIM, status, message, &
            capacity)
    end function fortsym_metric_levi_civita

    function fortsym_metric_contravariant(raw, components, signature, orientation, &
            out, message, capacity) bind(c, name="fortsym_metric_contravariant") &
            result(status)
        type(c_ptr), value :: raw, components, signature, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: value(DIM, DIM), flat_values(DIM*DIM)
        integer :: i, j, flat

        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_contravariant(metric)
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                flat_values(flat) = value(i, j)
            end do
        end do
        call make_expr_array(a, flat_values, out, DIM*DIM, status, message, &
            capacity)
    end function fortsym_metric_contravariant

    function fortsym_metric_inner(raw, components, signature, orientation, left, &
            right, out, message, capacity) bind(c, name="fortsym_metric_inner") &
            result(status)
        type(c_ptr), value :: raw, components, signature, left, right, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(metric_t) :: metric
        type(expr_t) :: left_value(DIM), right_value(DIM), value

        call begin_output(out, message, capacity)
        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr_vector(a, left, left_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr_vector(a, right, right_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_inner(metric, left_value, right_value)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_inner

    function fortsym_metric_grad(raw, coordinates, position, components, signature, &
            orientation, scalar, out, message, capacity) bind(c, &
            name="fortsym_metric_grad") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        type(c_ptr), value :: scalar, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(expr_t) :: input, value(DIM)

        call get_metric_chart_input(raw, coordinates, position, components, &
            signature, orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, scalar, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_grad(metric, input)
        call make_expr_array(a, value, out, DIM, status, message, capacity)
    end function fortsym_metric_grad

    function fortsym_metric_divergence(raw, coordinates, position, components, &
            signature, orientation, vector, out, message, capacity) bind(c, &
            name="fortsym_metric_divergence") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        type(c_ptr), value :: vector, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(expr_t) :: input(DIM), value

        call begin_output(out, message, capacity)
        call get_metric_chart_input(raw, coordinates, position, components, &
            signature, orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_divergence(metric, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_divergence

    function fortsym_metric_laplacian(raw, coordinates, position, components, &
            signature, orientation, scalar, out, message, capacity) bind(c, &
            name="fortsym_metric_laplacian") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        type(c_ptr), value :: scalar, out
        integer(c_int), value :: orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(expr_t) :: input, value

        call begin_output(out, message, capacity)
        call get_metric_chart_input(raw, coordinates, position, components, &
            signature, orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_scalar_input(a, scalar, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = metric_laplacian(metric, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_metric_laplacian

    function fortsym_chart_form_star_metric(raw, coordinates, position, &
            components, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_chart_form_star_metric") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        integer(c_int), value :: orientation
        type(c_ptr), value :: input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(form_t) :: input_value, value

        call get_metric_chart_input(raw, coordinates, position, components, &
            signature, orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        value = hodge_star(metric, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_star_metric

    function fortsym_chart_form_codifferential_metric(raw, coordinates, position, &
            components, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_chart_form_codifferential_metric") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        integer(c_int), value :: orientation
        type(c_ptr), value :: input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(form_t) :: input_value, value

        call get_metric_chart_input(raw, coordinates, position, components, signature, &
            orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = codifferential(metric, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_codifferential_metric

    function fortsym_chart_form_laplace_de_rham_metric(raw, coordinates, position, &
            components, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_chart_form_laplace_de_rham_metric") result(status)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        integer(c_int), value :: orientation
        type(c_ptr), value :: input, out
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(chart_t) :: chart
        type(metric_t) :: metric
        type(form_t) :: input_value, value

        call get_metric_chart_input(raw, coordinates, position, components, signature, &
            orientation, chart, metric, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_form_input(chart, a, input, degree, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = laplace_de_rham(metric, input_value)
        call make_form_array(a, value, out, status, message, capacity)
    end function fortsym_chart_form_laplace_de_rham_metric

    function fortsym_spacetime_metric_sqrtg(raw, components, dimension, &
            coordinates, signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_metric_sqrtg") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value

        call begin_output(out, message, capacity)
        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_metric_sqrtg(metric)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_spacetime_metric_sqrtg

    function fortsym_spacetime_metric_contravariant(raw, components, dimension, &
            coordinates, signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_metric_contravariant") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value(SPACETIME_DIM, SPACETIME_DIM)
        type(expr_t) :: flat_values(SPACETIME_DIM*SPACETIME_DIM)
        integer :: i, j, flat

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_metric_contravariant(metric)
        flat = 0
        do j = 1, SPACETIME_DIM
            do i = 1, SPACETIME_DIM
                flat = flat + 1
                flat_values(flat) = value(i, j)
            end do
        end do
        call make_expr_array(a, flat_values, out, SPACETIME_DIM*SPACETIME_DIM, &
            status, message, capacity)
    end function fortsym_spacetime_metric_contravariant

    function fortsym_spacetime_metric_flat(raw, components, dimension, &
            coordinates, signature, orientation, vector, out, message, capacity) &
            bind(c, name="fortsym_spacetime_metric_flat") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, vector, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: input(SPACETIME_DIM), value(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_metric_flat(metric, input)
        call make_expr_array(a, value, out, SPACETIME_DIM, status, message, &
            capacity)
    end function fortsym_spacetime_metric_flat

    function fortsym_spacetime_metric_sharp(raw, components, dimension, &
            coordinates, signature, orientation, covector, out, message, capacity) &
            bind(c, name="fortsym_spacetime_metric_sharp") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, covector, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: input(SPACETIME_DIM), value(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, covector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_metric_sharp(metric, input)
        call make_expr_array(a, value, out, SPACETIME_DIM, status, message, &
            capacity)
    end function fortsym_spacetime_metric_sharp

    function fortsym_spacetime_metric_grad(raw, components, dimension, &
            coordinates, signature, orientation, scalar, out, message, capacity) &
            bind(c, name="fortsym_spacetime_metric_grad") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, scalar, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(spacetime_metric_t) :: metric
        type(expr_t) :: input, value(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(scalar, owner, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = spacetime_metric_grad(metric, input)
        call make_expr_array(a, value, out, SPACETIME_DIM, status, message, &
            capacity)
    end function fortsym_spacetime_metric_grad

    function fortsym_spacetime_metric_divergence(raw, components, dimension, &
            coordinates, signature, orientation, vector, out, message, capacity) &
            bind(c, name="fortsym_spacetime_metric_divergence") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, vector, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: input(SPACETIME_DIM), value

        call begin_output(out, message, capacity)
        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, vector, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_metric_divergence(metric, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_spacetime_metric_divergence

    function fortsym_spacetime_metric_laplacian(raw, components, dimension, &
            coordinates, signature, orientation, scalar, out, message, capacity) &
            bind(c, name="fortsym_spacetime_metric_laplacian") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, scalar, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(spacetime_metric_t) :: metric
        type(expr_t) :: input, value

        call begin_output(out, message, capacity)
        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(scalar, owner, input, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = spacetime_metric_laplacian(metric, input)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_spacetime_metric_laplacian

    function fortsym_spacetime_tensor_raise(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, slot, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_raise") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input
        type(c_ptr), value :: variance, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank, slot
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (slot < 1_c_size_t .or. slot > rank) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = spacetime_tensor_raise_native(metric, input_value, int(slot))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, message, &
            capacity)
    end function fortsym_spacetime_tensor_raise

    function fortsym_spacetime_tensor_lower(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, slot, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_lower") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input
        type(c_ptr), value :: variance, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank, slot
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (slot < 1_c_size_t .or. slot > rank) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = spacetime_tensor_lower_native(metric, input_value, int(slot))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, message, &
            capacity)
    end function fortsym_spacetime_tensor_lower

    function fortsym_spacetime_tensor_density_factor(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, factor, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_density_factor") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, factor
        type(c_ptr), value :: variance, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_t) :: factor_value
        type(expr_owner_t), pointer :: owner
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(factor, owner, factor_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = spacetime_tensor_density_factor_native(input_value, factor_value)
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, message, &
            capacity)
    end function fortsym_spacetime_tensor_density_factor

    function fortsym_spacetime_tensor_permute(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, order, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_permute") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input
        type(c_ptr), value :: variance, order, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value
        integer(c_int), pointer :: order_values(:)
        integer :: order_fortran(SPACETIME_TENSOR_MAX_RANK)
        integer :: shape(1), k

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank == 0_c_size_t) then
            call make_spacetime_tensor_array(a, input_value, 0, out, status, &
                message, capacity)
            return
        end if
        if (.not. c_associated(order)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = int(rank)
        call c_f_pointer(order, order_values, shape)
        order_fortran = 0
        do k = 1, int(rank)
            order_fortran(k) = int(order_values(k))
        end do
        value = spacetime_tensor_permute_native(input_value, &
            order_fortran(1:int(rank)))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_permute

    function fortsym_spacetime_tensor_contract(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, first_slot, second_slot, out, message, capacity) &
            bind(c, name="fortsym_spacetime_tensor_contract") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input
        type(c_ptr), value :: variance, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank, first_slot, second_slot
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank < 2_c_size_t .or. first_slot < 1_c_size_t .or. &
            first_slot > rank .or. second_slot < 1_c_size_t .or. &
            second_slot > rank .or. first_slot == second_slot) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = spacetime_tensor_contract_native(input_value, int(first_slot), &
            int(second_slot))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank) - 2, out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_contract

    function fortsym_spacetime_tensor_declare_symmetry(raw, components, &
            dimension, coordinates, signature, orientation, input, rank, variance, &
            density_weight, first_slot, second_slot, symmetry, out, message, &
            capacity) bind(c, name="fortsym_spacetime_tensor_declare_symmetry") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        type(c_ptr), value :: variance
        integer(c_int), value :: dimension, orientation, density_weight, symmetry
        integer(c_size_t), value :: rank, first_slot, second_slot
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (first_slot < 1_c_size_t .or. first_slot > rank .or. &
            second_slot < 1_c_size_t .or. second_slot > rank .or. &
            first_slot == second_slot .or. &
            (symmetry /= int(SPACETIME_SYMMETRIC, c_int) .and. &
            symmetry /= int(SPACETIME_ANTISYMMETRIC, c_int))) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = spacetime_tensor_declare_symmetry_native(input_value, &
            int(first_slot), int(second_slot), int(symmetry))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_declare_symmetry

    function fortsym_spacetime_tensor_symmetrize(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, first_slot, second_slot, antisymmetric, out, &
            message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_symmetrize") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        type(c_ptr), value :: variance
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_int), value :: antisymmetric
        integer(c_size_t), value :: rank, first_slot, second_slot
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (first_slot < 1_c_size_t .or. first_slot > rank .or. &
            second_slot < 1_c_size_t .or. second_slot > rank .or. &
            first_slot == second_slot) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (antisymmetric == 0_c_int) then
            value = spacetime_tensor_symmetrize_native(input_value, &
                int(first_slot), int(second_slot))
        else
            value = spacetime_tensor_antisymmetrize_native(input_value, &
                int(first_slot), int(second_slot))
        end if
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_symmetrize

    function fortsym_spacetime_tensor_product(raw, components, dimension, &
            coordinates, signature, orientation, left, left_rank, left_variance, &
            left_density_weight, right, right_rank, right_variance, &
            right_density_weight, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_product") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, left, right
        type(c_ptr), value :: left_variance, right_variance, out
        integer(c_int), value :: dimension, orientation
        integer(c_int), value :: left_density_weight, right_density_weight
        integer(c_size_t), value :: left_rank, right_rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: left_value, right_value, value
        integer :: output_rank

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, left, left_rank, left_variance, &
            left_density_weight, left_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, right, right_rank, &
            right_variance, right_density_weight, right_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        if (left_rank + right_rank > int(SPACETIME_TENSOR_MAX_RANK, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        value = spacetime_tensor_product_native(left_value, right_value)
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        output_rank = int(left_rank + right_rank)
        call make_spacetime_tensor_array(a, value, output_rank, out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_product

    function fortsym_spacetime_tensor_covariant_diff(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_covariant_diff") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        type(c_ptr), value :: variance
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank >= int(SPACETIME_TENSOR_MAX_RANK, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        value = spacetime_tensor_covariant_diff_native(metric, input_value)
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank) + 1, out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_covariant_diff

    function fortsym_spacetime_tensor_covariant_divergence(raw, components, &
            dimension, coordinates, signature, orientation, input, rank, variance, &
            density_weight, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_covariant_divergence") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        type(c_ptr), value :: variance
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (rank < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = spacetime_tensor_covariant_divergence_native(metric, input_value)
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank) - 1, out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_covariant_divergence

    function fortsym_spacetime_tensor_lie(raw, components, dimension, &
            coordinates, signature, orientation, vector, input, rank, variance, &
            density_weight, out, message, capacity) bind(c, &
            name="fortsym_spacetime_tensor_lie") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, vector, input, out
        type(c_ptr), value :: variance
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: vector_value, input_value, value
        type(expr_t) :: vector_components(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, vector, vector_components, status, &
            message, capacity)
        if (status /= FORTSYM_OK) return
        vector_value = spacetime_tensor_vector(metric, vector_components)
        if (.not. spacetime_tensor_valid(vector_value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_tensor_lie_native(metric, vector_value, input_value)
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_spacetime_tensor_array(a, value, int(rank), out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_lie

    function fortsym_spacetime_christoffel(raw, components, dimension, &
            coordinates, signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_christoffel") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value(SPACETIME_DIM, SPACETIME_DIM, SPACETIME_DIM)
        type(expr_t) :: flat_values(SPACETIME_DIM**3)
        integer :: i, j, k, flat

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_christoffel(metric)
        flat = 0
        do k = 1, SPACETIME_DIM
            do j = 1, SPACETIME_DIM
                do i = 1, SPACETIME_DIM
                    flat = flat + 1
                    flat_values(flat) = value(i, j, k)
                end do
            end do
        end do
        call make_expr_array(a, flat_values, out, SPACETIME_DIM**3, status, &
            message, capacity)
    end function fortsym_spacetime_christoffel

    function fortsym_spacetime_riemann(raw, components, dimension, coordinates, &
            signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_riemann") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value(SPACETIME_DIM, SPACETIME_DIM, SPACETIME_DIM, &
            SPACETIME_DIM)
        type(expr_t) :: flat_values(SPACETIME_DIM**4)
        integer :: i, j, k, l, flat

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_riemann(metric)
        flat = 0
        do l = 1, SPACETIME_DIM
            do k = 1, SPACETIME_DIM
                do j = 1, SPACETIME_DIM
                    do i = 1, SPACETIME_DIM
                        flat = flat + 1
                        flat_values(flat) = value(i, j, k, l)
                    end do
                end do
            end do
        end do
        call make_expr_array(a, flat_values, out, SPACETIME_DIM**4, status, &
            message, capacity)
    end function fortsym_spacetime_riemann

    function fortsym_spacetime_ricci(raw, components, dimension, coordinates, &
            signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_ricci") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value(SPACETIME_DIM, SPACETIME_DIM)
        type(expr_t) :: flat_values(SPACETIME_DIM*SPACETIME_DIM)
        integer :: i, j, flat

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_ricci(metric)
        flat = 0
        do j = 1, SPACETIME_DIM
            do i = 1, SPACETIME_DIM
                flat = flat + 1
                flat_values(flat) = value(i, j)
            end do
        end do
        call make_expr_array(a, flat_values, out, SPACETIME_DIM*SPACETIME_DIM, &
            status, message, capacity)
    end function fortsym_spacetime_ricci

    function fortsym_spacetime_scalar_curvature(raw, components, dimension, &
            coordinates, signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_scalar_curvature") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_scalar_curvature(metric)
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_spacetime_scalar_curvature

    function fortsym_spacetime_einstein(raw, components, dimension, coordinates, &
            signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_einstein") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(expr_t) :: value(SPACETIME_DIM, SPACETIME_DIM)
        type(expr_t) :: flat_values(SPACETIME_DIM*SPACETIME_DIM)
        integer :: i, j, flat

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_einstein(metric)
        flat = 0
        do j = 1, SPACETIME_DIM
            do i = 1, SPACETIME_DIM
                flat = flat + 1
                flat_values(flat) = value(i, j)
            end do
        end do
        call make_expr_array(a, flat_values, out, SPACETIME_DIM*SPACETIME_DIM, &
            status, message, capacity)
    end function fortsym_spacetime_einstein

    function fortsym_spacetime_geodesic_residual(raw, components, dimension, &
            coordinates, signature, orientation, curve, parameter, out, message, &
            capacity) bind(c, name="fortsym_spacetime_geodesic_residual") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, curve
        type(c_ptr), value :: parameter, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(spacetime_metric_t) :: metric
        type(expr_t) :: curve_value(SPACETIME_DIM), parameter_value
        type(expr_t) :: value(SPACETIME_DIM)
        type(c_ptr), pointer :: curve_values(:)
        integer :: i, shape(1)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. c_associated(curve) .or. .not. c_associated(parameter)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = SPACETIME_DIM
        call c_f_pointer(curve, curve_values, shape)
        do i = 1, SPACETIME_DIM
            call get_expr(curve_values(i), owner, curve_value(i), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call get_expr(parameter, owner, parameter_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = spacetime_geodesic_residual(metric, curve_value, parameter_value)
        call make_expr_array(a, value, out, SPACETIME_DIM, status, message, &
            capacity)
    end function fortsym_spacetime_geodesic_residual

    function fortsym_spacetime_form_d(raw, components, dimension, coordinates, &
            signature, orientation, input, degree, out, message, capacity) bind(c, &
            name="fortsym_spacetime_form_d") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_d(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_d

    function fortsym_spacetime_form_volume(raw, components, dimension, coordinates, &
            signature, orientation, out, message, capacity) bind(c, &
            name="fortsym_spacetime_form_volume") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_volume_form(metric, int(orientation))
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_volume

    function fortsym_spacetime_form_from_tensor(raw, components, dimension, &
            coordinates, signature, orientation, input, rank, variance, &
            density_weight, out, message, capacity) bind(c, &
            name="fortsym_spacetime_form_from_tensor") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, variance, out
        integer(c_int), value :: dimension, orientation, density_weight
        integer(c_size_t), value :: rank
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_tensor_t) :: input_value
        type(spacetime_form_t) :: value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_tensor_input(metric, a, input, rank, variance, &
            density_weight, input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_form_from_tensor(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_from_tensor

    function fortsym_spacetime_tensor_from_form(raw, components, dimension, &
            coordinates, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_spacetime_tensor_from_form") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value
        type(spacetime_tensor_t) :: value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_tensor_from_form(metric, input_value)
        call make_spacetime_tensor_array(a, value, int(degree), out, status, &
            message, capacity)
    end function fortsym_spacetime_tensor_from_form

    function fortsym_spacetime_form_closed(raw, components, dimension, coordinates, &
            signature, orientation, input, degree, verdict, message, capacity) &
            bind(c, name="fortsym_spacetime_form_closed") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value
        type(engine_result_t) :: checked
        integer :: mask

        verdict = int(VERDICT_UNKNOWN, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_d(metric, input_value)
        if (.not. spacetime_form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call prepare_native_engine(a)
        verdict = int(VERDICT_TRUE, c_int)
        do mask = 0, 2**SPACETIME_DIM - 1
            checked = a%engine%zero_test(spacetime_form_component(value, mask))
            if (.not. checked%ok) then
                verdict = int(VERDICT_UNKNOWN, c_int)
                return
            end if
            if (checked%verdict == VERDICT_FALSE) then
                verdict = int(VERDICT_FALSE, c_int)
                return
            end if
            if (checked%verdict /= VERDICT_TRUE) then
                verdict = int(VERDICT_UNKNOWN, c_int)
            end if
        end do
    end function fortsym_spacetime_form_closed

    function fortsym_spacetime_form_wedge(raw, components, dimension, coordinates, &
            signature, orientation, left, left_degree, right, right_degree, out, &
            message, capacity) bind(c, name="fortsym_spacetime_form_wedge") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, left, right
        type(c_ptr), value :: out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: left_degree, right_degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: left_value, right_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, left, left_degree, left_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, right, right_degree, right_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_wedge(left_value, right_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_wedge

    function fortsym_spacetime_form_star(raw, components, dimension, coordinates, &
            signature, orientation, input, degree, out, message, capacity) bind(c, &
            name="fortsym_spacetime_form_star") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_hodge(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_star

    function fortsym_spacetime_form_codifferential(raw, components, dimension, &
            coordinates, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_spacetime_form_codifferential") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_codifferential(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_codifferential

    function fortsym_spacetime_form_interior(raw, components, dimension, &
            coordinates, signature, orientation, vector, input, degree, out, &
            message, capacity) bind(c, name="fortsym_spacetime_form_interior") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, vector
        type(c_ptr), value :: input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value
        type(expr_t) :: vector_value(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, vector, vector_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_interior(vector_value, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_interior

    function fortsym_spacetime_form_lie(raw, components, dimension, coordinates, &
            signature, orientation, vector, input, degree, out, message, capacity) &
            bind(c, name="fortsym_spacetime_form_lie") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, vector
        type(c_ptr), value :: input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value
        type(expr_t) :: vector_value(SPACETIME_DIM)

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_vector_input(a, vector, vector_value, status, message, &
            capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_lie(metric, vector_value, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_lie

    function fortsym_spacetime_form_laplace_de_rham(raw, components, dimension, &
            coordinates, signature, orientation, input, degree, out, message, &
            capacity) bind(c, name="fortsym_spacetime_form_laplace_de_rham") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, input, out
        integer(c_int), value :: dimension, orientation
        integer(c_size_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, input, degree, input_value, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = spacetime_laplace_de_rham(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_form_laplace_de_rham

    function fortsym_spacetime_field_strength(raw, components, dimension, &
            coordinates, signature, orientation, potential, out, message, &
            capacity) bind(c, name="fortsym_spacetime_field_strength") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, potential, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, potential, 1_c_size_t, &
            input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = maxwell_field_strength(metric, input_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_field_strength

    function fortsym_spacetime_gauge_transform(raw, components, dimension, &
            coordinates, signature, orientation, potential, chi, out, message, &
            capacity) bind(c, name="fortsym_spacetime_gauge_transform") result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, potential, chi, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: chi_owner
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: input_value, value
        type(expr_t) :: chi_value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, potential, 1_c_size_t, &
            input_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(chi, chi_owner, chi_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(chi_owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        value = maxwell_gauge_transform(metric, input_value, chi_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_gauge_transform

    function fortsym_spacetime_maxwell_residual(raw, components, dimension, &
            coordinates, signature, orientation, potential, current, out, &
            message, capacity) bind(c, name="fortsym_spacetime_maxwell_residual") &
            result(status)
        type(c_ptr), value :: raw, components, coordinates, signature, potential, current, out
        integer(c_int), value :: dimension, orientation
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t) :: metric
        type(spacetime_form_t) :: potential_value, current_value, value

        call get_spacetime_metric_input(raw, components, dimension, coordinates, &
            signature, orientation, a, metric, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, potential, 1_c_size_t, &
            potential_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_spacetime_form_input(metric, a, current, 3_c_size_t, &
            current_value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        value = maxwell_residual(metric, potential_value, current_value)
        call make_spacetime_form_array(a, value, out, status, message, capacity)
    end function fortsym_spacetime_maxwell_residual

    function fortsym_expand(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_expand") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        type(engine_result_t) :: result

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        result = a%engine%expand(expression)
        if (.not. result%ok) then
            call fail(status, message, capacity, FORTSYM_UNSUPPORTED)
            return
        end if
        call make_handle(a, result%value, out, status, message, capacity)
    end function fortsym_expand

    function fortsym_simplify(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_simplify") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        type(engine_result_t) :: result

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        result = a%engine%simplify(expression)
        if (.not. result%ok) then
            call fail(status, message, capacity, FORTSYM_UNSUPPORTED)
            return
        end if
        call make_handle(a, result%value, out, status, message, capacity)
    end function fortsym_simplify

    function fortsym_factor(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_factor") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        type(engine_result_t) :: result

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        result = a%engine%factor(expression)
        if (.not. result%ok .or. result%conditional) then
            call fail(status, message, capacity, FORTSYM_UNSUPPORTED)
            return
        end if
        call make_handle(a, result%value, out, status, message, capacity)
    end function fortsym_factor

    function fortsym_together(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_together") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call finish_poly_operation(a, expression, expression, .false., 1, out, &
            status, message, capacity)
    end function fortsym_together

    function fortsym_cancel(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_cancel") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call finish_poly_operation(a, expression, expression, .false., 2, out, &
            status, message, capacity)
    end function fortsym_cancel

    function fortsym_apart(raw, expression_raw, variable_raw, has_variable, &
            out, message, capacity) bind(c, name="fortsym_apart") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        integer(c_int), value :: has_variable
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable
        logical :: use_variable

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (has_variable == 0_c_int) then
            use_variable = .false.
            variable = expression
        else if (has_variable == 1_c_int) then
            use_variable = .true.
            call get_expr(variable_raw, vp, variable, status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(vp%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        else
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call finish_poly_operation(a, expression, variable, use_variable, 3, &
            out, status, message, capacity)
    end function fortsym_apart

    function fortsym_collect(raw, expression_raw, variable_raw, out, message, &
            capacity) bind(c, name="fortsym_collect") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call finish_poly_operation(a, expression, variable, .true., 4, out, &
            status, message, capacity)
    end function fortsym_collect

    subroutine finish_poly_operation(a, expression, variable, has_variable, &
            operation, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(expr_t), intent(in) :: expression, variable
        logical, intent(in) :: has_variable
        integer, intent(in) :: operation
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: result
        logical :: ok
        character(:), allocatable :: why

        select case (operation)
        case (1)
            call poly_together(a%value, expression, result, ok, why)
        case (2)
            call poly_cancel(a%value, expression, result, ok, why)
        case (3)
            call poly_apart(a%value, expression, variable, has_variable, &
                result, ok, why)
        case (4)
            call poly_collect(a%value, expression, variable, result, ok, why)
        case default
            ok = .false.
            why = "unknown polynomial operation"
        end select
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end subroutine finish_poly_operation

    function fortsym_poly_coefficient(raw, expression_raw, variable_raw, degree, &
            out, message, capacity) bind(c, name="fortsym_poly_coefficient") &
            result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        integer(c_int64_t), value :: degree
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (degree > int(huge(0), c_int64_t) .or. &
                degree < -int(huge(0), c_int64_t) - 1_c_int64_t) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        call poly_coefficient(a%value, expression, variable, int(degree), &
            result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_poly_coefficient

    function fortsym_poly_exponent(raw, expression_raw, variable_raw, out, &
            message, capacity) bind(c, name="fortsym_poly_exponent") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call poly_exponent(a%value, expression, variable, result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_poly_exponent

    function fortsym_poly_gcd(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_poly_gcd") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(left_raw, lp, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, rp, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(lp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(rp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call poly_gcd_expr(a%value, left, right, result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_poly_gcd

    function fortsym_poly_quotient(raw, dividend_raw, divisor_raw, variable_raw, &
            out, message, capacity) bind(c, name="fortsym_poly_quotient") &
            result(status)
        type(c_ptr), value :: raw, dividend_raw, divisor_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: dp, qp, vp
        type(expr_t) :: dividend, divisor, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(dividend_raw, dp, dividend, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(divisor_raw, qp, divisor, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(dp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(qp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call poly_divide(a%value, dividend, divisor, variable, .true., result, &
            ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_poly_quotient

    function fortsym_poly_remainder(raw, dividend_raw, divisor_raw, variable_raw, &
            out, message, capacity) bind(c, name="fortsym_poly_remainder") &
            result(status)
        type(c_ptr), value :: raw, dividend_raw, divisor_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: dp, qp, vp
        type(expr_t) :: dividend, divisor, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(dividend_raw, dp, dividend, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(divisor_raw, qp, divisor, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(dp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(qp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call poly_divide(a%value, dividend, divisor, variable, .false., result, &
            ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_poly_remainder

    function c_integrate(raw, expression_raw, variable_raw, out, &
            message, capacity) bind(c, name="fortsym_integrate") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call verified_antiderivative(a%value, expression, variable, result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function c_integrate

    function c_definite_integral(raw, expression_raw, variable_raw, lower_raw, &
            upper_raw, out, message, capacity) bind(c, &
            name="fortsym_definite_integral") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, lower_raw, &
            upper_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp, lop, hip
        type(expr_t) :: expression, variable, lower, upper, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(lower_raw, lop, lower, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(upper_raw, hip, upper, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a) .or. &
            .not. associated(vp%arena, a) .or. &
            .not. associated(lop%arena, a) .or. &
            .not. associated(hip%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call definite_integral(a%value, expression, variable, lower, upper, &
            result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function c_definite_integral

    function fortsym_sum_closed_form(raw, body_raw, variable_raw, lower_raw, &
            upper_raw, out, message, capacity) bind(c, &
            name="fortsym_sum_closed_form") result(status)
        type(c_ptr), value :: raw, body_raw, variable_raw, lower_raw, upper_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: bp, vp, lop, hip
        type(expr_t) :: body, variable, lower, upper, result
        type(engine_result_t) :: simplified
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(body_raw, bp, body, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(lower_raw, lop, lower, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(upper_raw, hip, upper, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(bp%arena, a) .or. &
                .not. associated(vp%arena, a) .or. &
                .not. associated(lop%arena, a) .or. &
                .not. associated(hip%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        result = sum_closed_form(a%value, body, variable, lower, upper, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        simplified = a%engine%simplify(result)
        if (simplified%ok) result = simplified%value
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_sum_closed_form

    function fortsym_product_closed_form(raw, body_raw, variable_raw, lower_raw, &
            upper_raw, out, message, capacity) bind(c, &
            name="fortsym_product_closed_form") result(status)
        type(c_ptr), value :: raw, body_raw, variable_raw, lower_raw, upper_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: bp, vp, lop, hip
        type(expr_t) :: body, variable, lower, upper, result
        type(engine_result_t) :: simplified
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(body_raw, bp, body, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(lower_raw, lop, lower, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(upper_raw, hip, upper, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(bp%arena, a) .or. &
                .not. associated(vp%arena, a) .or. &
                .not. associated(lop%arena, a) .or. &
                .not. associated(hip%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        result = product_closed_form(a%value, body, variable, lower, upper, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        simplified = a%engine%simplify(result)
        if (simplified%ok) result = simplified%value
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_product_closed_form

    function c_limit(raw, expression_raw, variable_raw, point_raw, &
            point_kind, direction, out, message, capacity) bind(c, &
            name="fortsym_limit") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, point_raw, out
        integer(c_int), value :: point_kind, direction
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp, pp
        type(expr_t) :: expression, variable, point_value, output_value
        type(limit_point_t) :: point
        type(limit_value_t) :: result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if

        select case (point_kind)
        case (0_c_int)
            call get_expr(point_raw, pp, point_value, status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(pp%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            point = finite_point(point_value)
        case (1_c_int)
            point = plus_infinity()
        case (2_c_int)
            point = minus_infinity()
        case default
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end select

        if (direction /= int(FROM_BELOW, c_int) .and. &
            direction /= int(TWO_SIDED, c_int) .and. &
            direction /= int(FROM_ABOVE, c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call calculate_limit(a%value, expression, variable, point, &
            int(direction), result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if

        select case (result%kind)
        case (LIMIT_FINITE)
            output_value = result%value
        case (LIMIT_PLUS_INF)
            output_value = const(a%value, "oo")
        case (LIMIT_MINUS_INF)
            output_value = -const(a%value, "oo")
        case default
            call fail(status, message, capacity, FORTSYM_UNSUPPORTED)
            return
        end select
        call make_handle(a, output_value, out, status, message, capacity)
    end function c_limit

    function c_series(raw, expression_raw, variable_raw, point_raw, order, &
            out, message, capacity) bind(c, name="fortsym_series") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, point_raw, out
        integer(c_int), value :: order
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp, pp
        type(expr_t) :: expression, variable, point, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(point_raw, pp, point, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(pp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_series(a%value, expression, variable, point, int(order), &
            result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function c_series

    function c_series_coeff(raw, expression_raw, variable_raw, point_raw, &
            order, out, message, capacity) bind(c, name="fortsym_series_coeff") &
            result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, point_raw, out
        integer(c_int), value :: order
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp, pp
        type(expr_t) :: expression, variable, point, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(point_raw, pp, point, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(pp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_series_coeff(a%value, expression, variable, point, &
            int(order), result, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function c_series_coeff

    function fortsym_linsolve(raw, matrix_raw, right_hand_side_raw, dimension, &
            out, output_capacity, count, message, capacity) bind(c, &
            name="fortsym_linsolve") result(status)
        type(c_ptr), value :: raw, matrix_raw, right_hand_side_raw, out
        integer(c_size_t), value :: dimension, output_capacity
        integer(c_size_t), intent(out) :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(c_ptr), pointer :: raw_matrix(:), raw_right_hand_side(:)
        type(c_ptr), pointer :: output(:)
        type(expr_t), allocatable :: matrix(:, :), right_hand_side(:), values(:)
        integer :: column, index, n, row, shape(1)
        logical :: ok
        character(:), allocatable :: why

        count = 0_c_size_t
        call put_error(message, capacity, FORTSYM_OK)
        if (.not. c_associated(matrix_raw) .or. &
            .not. c_associated(right_hand_side_raw) .or. &
            .not. c_associated(out) .or. dimension < 1_c_size_t .or. &
            dimension > int(MAX_LINSOLVE_DIM, c_size_t) .or. &
            output_capacity < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (output_capacity > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        n = int(dimension)
        shape(1) = int(output_capacity)
        call c_f_pointer(out, output, shape)
        call clear_handles(output, shape(1))
        if (output_capacity < dimension) then
            count = dimension
            call fail_reason(status, message, capacity, FORTSYM_RESOURCE_LIMIT, &
                "linsolve output array is too small")
            return
        end if

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        shape(1) = n*n
        call c_f_pointer(matrix_raw, raw_matrix, shape)
        shape(1) = n
        call c_f_pointer(right_hand_side_raw, raw_right_hand_side, shape)
        allocate(matrix(n, n), right_hand_side(n))
        do column = 1, n
            do row = 1, n
                index = (column - 1)*n + row
                call get_expr(raw_matrix(index), owner, matrix(row, column), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        do row = 1, n
            call get_expr(raw_right_hand_side(row), owner, right_hand_side(row), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do

        call calculate_linsolve( &
            a%engine, matrix, right_hand_side, values, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        count = dimension
        call make_expr_array(a, values, out, n, status, message, capacity)
    end function fortsym_linsolve

    function fortsym_linsolve_parametric( &
            raw, matrix_raw, right_hand_side_raw, variables_raw, &
            equation_count, variable_count, out, output_capacity, count, &
            message, capacity) bind(c, name="fortsym_linsolve_parametric") &
            result(status)
        type(c_ptr), value :: raw, matrix_raw, right_hand_side_raw
        type(c_ptr), value :: variables_raw, out
        integer(c_size_t), value :: equation_count, variable_count
        integer(c_size_t), value :: output_capacity
        integer(c_size_t), intent(out) :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: owner
        type(c_ptr), pointer :: raw_matrix(:), raw_right_hand_side(:)
        type(c_ptr), pointer :: raw_variables(:), output(:)
        type(expr_t), allocatable :: matrix(:, :), right_hand_side(:)
        type(expr_t), allocatable :: variables(:), values(:)
        integer :: column, index, equations, shape(1), variable, variables_count
        logical :: consistent, ok
        character(:), allocatable :: why

        count = 0_c_size_t
        call put_error(message, capacity, FORTSYM_OK)
        if (.not. c_associated(matrix_raw) .or. &
            .not. c_associated(right_hand_side_raw) .or. &
            .not. c_associated(variables_raw) .or. .not. c_associated(out) .or. &
            equation_count < 1_c_size_t .or. &
            variable_count < 1_c_size_t .or. &
            equation_count > int(MAX_LINSOLVE_DIM, c_size_t) .or. &
            variable_count > int(MAX_LINSOLVE_DIM - 1, c_size_t) .or. &
            output_capacity < variable_count) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (output_capacity > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if

        equations = int(equation_count)
        variables_count = int(variable_count)
        shape(1) = int(equation_count*variable_count)
        call c_f_pointer(matrix_raw, raw_matrix, shape)
        shape(1) = equations
        call c_f_pointer(right_hand_side_raw, raw_right_hand_side, shape)
        shape(1) = variables_count
        call c_f_pointer(variables_raw, raw_variables, shape)
        shape(1) = int(output_capacity)
        call c_f_pointer(out, output, shape)
        call clear_handles(output, shape(1))

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        allocate (matrix(equations, variables_count))
        allocate (right_hand_side(equations))
        allocate (variables(variables_count))
        do column = 1, variables_count
            do variable = 1, equations
                index = (column - 1)*equations + variable
                call get_expr(raw_matrix(index), owner, matrix(variable, column), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        do variable = 1, equations
            call get_expr( &
                raw_right_hand_side(variable), owner, right_hand_side(variable), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        do variable = 1, variables_count
            call get_expr(raw_variables(variable), owner, variables(variable), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do

        call calculate_parametric_linsolve( &
            a%engine, matrix, right_hand_side, variables, values, consistent, &
            ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        if (.not. consistent) then
            count = 0_c_size_t
            call put_error(message, capacity, FORTSYM_OK)
            status = FORTSYM_OK
            return
        end if
        count = variable_count
        call make_expr_array( &
            a, values, out, variables_count, status, message, capacity)
    end function fortsym_linsolve_parametric

    function fortsym_matrix_det(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_det") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_det( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_det

    function fortsym_matrix_minor(raw, expression_raw, row, column, out, &
            message, capacity) bind(c, name="fortsym_matrix_minor") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        integer(c_int), value :: row, column
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (row < 0_c_int .or. column < 0_c_int) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call calculate_matrix_minor( &
            a%value, a%engine, expression, int(row) + 1, int(column) + 1, &
            value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_minor

    function fortsym_matrix_trace(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_trace") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_trace( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_trace

    function fortsym_matrix_is_diagonal(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_diagonal") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_UNKNOWN, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_diagonal( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_diagonal

    function fortsym_matrix_is_zero_matrix(raw, expression_raw, verdict, &
            message, capacity) bind(c, name="fortsym_matrix_is_zero_matrix") &
            result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_UNKNOWN, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_zero_matrix( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_zero_matrix

    function fortsym_matrix_is_upper(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_upper") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_upper( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_upper

    function fortsym_matrix_is_lower(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_lower") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_lower( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_lower

    function fortsym_matrix_is_upper_hessenberg(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_upper_hessenberg") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_upper_hessenberg( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_upper_hessenberg

    function fortsym_matrix_is_lower_hessenberg(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_lower_hessenberg") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_lower_hessenberg( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_lower_hessenberg

    function fortsym_matrix_is_identity(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_identity") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_identity( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_identity

    function fortsym_matrix_is_echelon(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_echelon") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_echelon( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_echelon

    function fortsym_matrix_is_hermitian(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_hermitian") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_hermitian( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_hermitian

    function fortsym_matrix_is_anti_symmetric(raw, expression_raw, simplify, verdict, &
            message, capacity) bind(c, name="fortsym_matrix_is_anti_symmetric") &
            result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), value :: simplify
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_anti_symmetric( &
            a%value, a%engine, expression, simplify /= 0, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_anti_symmetric

    function fortsym_matrix_is_symbolic(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_matrix_is_symbolic") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_symbolic( &
            a%value, a%engine, expression, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_symbolic

    function fortsym_matrix_is_symmetric(raw, expression_raw, simplify, verdict, &
            message, capacity) bind(c, name="fortsym_matrix_is_symmetric") &
            result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), value :: simplify
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        logical :: simplify_value, ok
        character(:), allocatable :: why

        verdict = int(VERDICT_FALSE, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (simplify == 0_c_int) then
            simplify_value = .false.
        else if (simplify == 1_c_int) then
            simplify_value = .true.
        else
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call prepare_native_engine(a)
        call calculate_matrix_is_symmetric( &
            a%value, a%engine, expression, simplify_value, verdict, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        status = FORTSYM_OK
    end function fortsym_matrix_is_symmetric

    function fortsym_matrix_rank(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_rank") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_rank( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_rank

    function fortsym_matrix_inverse(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_inverse") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_inverse( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_inverse

    function fortsym_matrix_transpose(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_transpose") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_transpose( &
            a%value, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_transpose

    function fortsym_matrix_conjugate(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_conjugate") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_conjugate( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_conjugate

    function fortsym_matrix_adjoint(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_adjoint") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_adjoint( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_adjoint

    function fortsym_matrix_multiply_elementwise( &
            raw, left_raw, right_raw, out, message, capacity) bind(c, &
            name="fortsym_matrix_multiply_elementwise") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: left_owner, right_owner
        type(expr_t) :: left, right, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(left_raw, left_owner, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, right_owner, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(left_owner%arena, a) .or. &
            .not. associated(right_owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_multiply_elementwise( &
            a%value, a%engine, left, right, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_multiply_elementwise

    subroutine matrix_binary_operation(raw, left_raw, right_raw, out, message, &
            capacity, subtract, status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        logical, intent(in) :: subtract
        integer(c_int), intent(out) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: left_owner, right_owner
        type(expr_t) :: left, right, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(left_raw, left_owner, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, right_owner, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(left_owner%arena, a) .or. &
            .not. associated(right_owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_add( &
            a%value, a%engine, left, right, value, ok, why, subtract)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end subroutine matrix_binary_operation

    function fortsym_matrix_add(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_add") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status

        call matrix_binary_operation( &
            raw, left_raw, right_raw, out, message, capacity, .false., status)
    end function fortsym_matrix_add

    function fortsym_matrix_subtract(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_subtract") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status

        call matrix_binary_operation( &
            raw, left_raw, right_raw, out, message, capacity, .true., status)
    end function fortsym_matrix_subtract

    function fortsym_matrix_negate(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_negate") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_negate( &
            a%value, a%engine, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_negate

    function fortsym_matrix_divide(raw, matrix_raw, scalar_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_divide") result(status)
        type(c_ptr), value :: raw, matrix_raw, scalar_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: matrix_owner, scalar_owner
        type(expr_t) :: matrix, scalar, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(matrix_raw, matrix_owner, matrix, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(scalar_raw, scalar_owner, scalar, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(matrix_owner%arena, a) .or. &
            .not. associated(scalar_owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_divide( &
            a%value, a%engine, matrix, scalar, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_divide

    function fortsym_matrix_nullspace(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_nullspace") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_null_space( &
            a%value, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_nullspace

    function fortsym_matrix_rref(raw, expression_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_rref") result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_rref( &
            a%value, expression, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_rref

    function fortsym_matrix_multiply(raw, left_raw, right_raw, out, message, capacity) &
            bind(c, name="fortsym_matrix_multiply") result(status)
        type(c_ptr), value :: raw, left_raw, right_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: left_owner, right_owner
        type(expr_t) :: left, right, value
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(left_raw, left_owner, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, right_owner, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(left_owner%arena, a) .or. &
            .not. associated(right_owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call calculate_matrix_multiply( &
            a%value, a%engine, left, right, value, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, value, out, status, message, capacity)
    end function fortsym_matrix_multiply

    function fortsym_solve(raw, expression_raw, variable_raw, out, &
            output_capacity, count, message, capacity) bind(c, &
            name="fortsym_solve") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        integer(c_size_t), value :: output_capacity
        integer(c_size_t), intent(out) :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable
        type(expr_t), allocatable :: roots(:)
        type(c_ptr), pointer :: output(:)
        logical :: ok
        character(:), allocatable :: why
        integer :: shape(1), root_count

        count = 0_c_size_t
        call put_error(message, capacity, FORTSYM_OK)
        if (.not. c_associated(out) .or. output_capacity < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (output_capacity > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        shape(1) = int(output_capacity)
        call c_f_pointer(out, output, shape)
        call clear_handles(output, shape(1))

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a) .or. &
            .not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if

        call calculate_solve(a%value, a%engine, expression, variable, roots, &
            root_count, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        count = int(root_count, c_size_t)
        if (output_capacity < count) then
            call fail_reason(status, message, capacity, FORTSYM_RESOURCE_LIMIT, &
                "solve output array is too small")
            return
        end if
        if (root_count > 0) then
            call make_expr_array(a, roots, out, root_count, status, message, &
                capacity)
        else
            call put_error(message, capacity, FORTSYM_OK)
            status = FORTSYM_OK
        end if
    end function fortsym_solve

    function fortsym_solveset(raw, expression_raw, variable_raw, out, &
            output_capacity, count, excluded_out, excluded_capacity, &
            excluded_count, message, capacity) bind(c, &
            name="fortsym_solveset") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        type(c_ptr), value :: excluded_out
        integer(c_size_t), value :: output_capacity, excluded_capacity
        integer(c_size_t), intent(out) :: count, excluded_count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable
        type(expr_t), allocatable :: roots(:), excluded_roots(:)
        type(c_ptr), pointer :: output(:), excluded_output(:)
        logical :: ok
        character(:), allocatable :: why
        integer :: root_shape(1), excluded_shape(1), root_count, excluded_count_i

        count = 0_c_size_t
        excluded_count = 0_c_size_t
        call put_error(message, capacity, FORTSYM_OK)
        if (.not. c_associated(out) .or. .not. c_associated(excluded_out) .or. &
            output_capacity < 1_c_size_t .or. excluded_capacity < 1_c_size_t) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (output_capacity > int(huge(0), c_size_t) .or. &
            excluded_capacity > int(huge(0), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        root_shape(1) = int(output_capacity)
        excluded_shape(1) = int(excluded_capacity)
        call c_f_pointer(out, output, root_shape)
        call c_f_pointer(excluded_out, excluded_output, excluded_shape)
        call clear_handles(output, root_shape(1))
        call clear_handles(excluded_output, excluded_shape(1))

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a) .or. &
            .not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if

        call calculate_solveset(a%value, a%engine, expression, variable, roots, &
            root_count, excluded_roots, excluded_count_i, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        count = int(root_count, c_size_t)
        excluded_count = int(excluded_count_i, c_size_t)
        if (output_capacity < count .or. excluded_capacity < excluded_count) then
            call fail_reason(status, message, capacity, FORTSYM_RESOURCE_LIMIT, &
                "solveset output array is too small")
            return
        end if
        if (root_count > 0) then
            call make_expr_array(a, roots, out, root_count, status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
        end if
        if (excluded_count_i > 0) then
            call make_expr_array(a, excluded_roots, excluded_out, &
                excluded_count_i, status, message, capacity)
        else
            call put_error(message, capacity, FORTSYM_OK)
            status = FORTSYM_OK
        end if
    end function fortsym_solveset

    function fortsym_solve_ode(raw, problem_raw, unknown_raw, variable_raw, &
            out, message, capacity) bind(c, name="fortsym_solve_ode") &
            result(status)
        type(c_ptr), value :: raw, problem_raw, unknown_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: pp, up, vp
        type(expr_t) :: problem, unknown, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(problem_raw, pp, problem, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(unknown_raw, up, unknown, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(pp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(up%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        result = solve_ode(a%value, a%engine, problem, unknown, variable, ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_solve_ode

    function fortsym_solve_univariate_inequality( &
            raw, expression_raw, variable_raw, out, message, capacity) &
            bind(c, name="fortsym_solve_univariate_inequality") result(status)
        type(c_ptr), value :: raw, expression_raw, variable_raw, out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: ep, vp
        type(expr_t) :: expression, variable, result
        logical :: ok
        character(:), allocatable :: why

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(variable_raw, vp, variable, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(ep%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        if (.not. associated(vp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call solve_univariate_inequality(a%value, expression, variable, result, &
            ok, why)
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if
        call make_handle(a, result, out, status, message, capacity)
    end function fortsym_solve_univariate_inequality

    function fortsym_zero_test(raw, expression_raw, verdict, message, capacity) &
            bind(c, name="fortsym_zero_test") result(status)
        type(c_ptr), value :: raw, expression_raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression
        type(engine_result_t) :: result

        verdict = int(VERDICT_UNKNOWN, c_int)
        call put_error(message, capacity, FORTSYM_OK)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call prepare_native_engine(a)
        result = a%engine%zero_test(expression)
        if (.not. result%ok) then
            call fail(status, message, capacity, FORTSYM_UNSUPPORTED)
            return
        end if
        select case (result%verdict)
        case (VERDICT_TRUE)
            verdict = int(VERDICT_TRUE, c_int)
        case (VERDICT_FALSE)
            verdict = int(VERDICT_FALSE, c_int)
        case default
            verdict = int(VERDICT_UNKNOWN, c_int)
        end select
        status = FORTSYM_OK
    end function fortsym_zero_test

    function fortsym_complex_operation(raw, expression_raw, operation, out, &
            message, capacity) bind(c, name="fortsym_complex_operation") &
            result(status)
        type(c_ptr), value :: raw, expression_raw, out
        character(kind=c_char), intent(in) :: operation(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(arena_owner_t), pointer :: a, ep_arena
        type(expr_owner_t), pointer :: ep
        type(expr_t) :: expression, value
        type(engine_result_t) :: result
        character(:), allocatable :: name, why
        logical :: ok

        call begin_output(out, message, capacity)
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(expression_raw, ep, expression, status, message, capacity)
        if (status /= FORTSYM_OK) return
        ep_arena => ep%arena
        if (.not. associated(ep_arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if

        name = from_c_string(operation)
        if (.not. associated(a%assumptions)) then
            call fail(status, message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        select case (name)
        case ("re")
            call complex_re_part(expression, a%assumptions, value, ok, why)
        case ("im")
            call complex_im_part(expression, a%assumptions, value, ok, why)
        case ("conjugate")
            call complex_conjugate(expression, a%assumptions, value, ok, why)
        case ("arg")
            call complex_arg_of(expression, a%assumptions, value, ok, why)
        case ("abs")
            call complex_abs_of(expression, a%assumptions, value, ok, why)
        case ("expand_complex")
            call complex_expand_expr(expression, a%assumptions, value, ok, why)
        case default
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, &
                "unsupported complex operation "//name)
            return
        end select
        if (.not. ok) then
            call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, why)
            return
        end if

        if (name == "arg" .or. name == "abs" .or. name == "expand_complex") then
            call prepare_native_engine(a)
            result = a%engine%simplify(value)
            if (.not. result%ok) then
                call fail_reason(status, message, capacity, FORTSYM_UNSUPPORTED, &
                    "complex operation result could not be simplified")
                return
            end if
            call make_handle(a, result%value, out, status, message, capacity)
        else
            call make_handle(a, value, out, status, message, capacity)
        end if
    end function fortsym_complex_operation

    subroutine fortsym_expr_free(raw) bind(c, name="fortsym_expr_free")
        type(c_ptr), value :: raw
        type(expr_owner_t), pointer :: e
        type(arena_owner_t), pointer :: a

        if (.not. c_associated(raw)) return
        call c_f_pointer(raw, e)
        if (.not. associated(e)) return
        a => e%arena
        deallocate (e)
        if (associated(a)) call release_arena(a)
    end subroutine fortsym_expr_free

    function fortsym_expr_kind(raw, kind, message, capacity) &
            bind(c, name="fortsym_expr_kind") result(status)
        type(c_ptr), value :: raw
        integer(c_int), intent(out) :: kind
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        kind = 0_c_int
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) kind = int(e%kind(), c_int)
    end function fortsym_expr_kind

    function fortsym_expr_is_number(raw, number, message, capacity) &
            bind(c, name="fortsym_expr_is_number") result(status)
        type(c_ptr), value :: raw
        integer(c_int), intent(out) :: number
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        number = 0_c_int
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) number = merge(1_c_int, 0_c_int, &
            predicate_is_number(e))
    end function fortsym_expr_is_number

    function fortsym_expr_is_algebraic(raw, verdict, message, capacity) &
            bind(c, name="fortsym_expr_is_algebraic") result(status)
        type(c_ptr), value :: raw
        integer(c_int), intent(out) :: verdict
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        verdict = VERDICT_UNKNOWN
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) then
            verdict = int(predicate_is_algebraic(e, p%arena%assumptions), c_int)
        end if
    end function fortsym_expr_is_algebraic

    function fortsym_expr_arity(raw, arity, message, capacity) &
            bind(c, name="fortsym_expr_arity") result(status)
        type(c_ptr), value :: raw
        integer(c_size_t), intent(out) :: arity
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        arity = 0_c_size_t
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) arity = int(e%nargs(), c_size_t)
    end function fortsym_expr_arity

    function fortsym_expr_argument(raw, index, out, message, capacity) &
            bind(c, name="fortsym_expr_argument") result(status)
        type(c_ptr), value :: raw, out
        integer(c_size_t), value :: index
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        call begin_output(out, message, capacity)
        call get_expr(raw, p, e, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (index >= int(e%nargs(), c_size_t)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call make_handle(p%arena, e%arg(int(index) + 1), out, status, message, capacity)
    end function fortsym_expr_argument

    function fortsym_expr_equal(left_raw, right_raw, equal, message, capacity) &
            bind(c, name="fortsym_expr_equal") result(status)
        type(c_ptr), value :: left_raw, right_raw
        integer(c_int), intent(out) :: equal
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t) :: left, right

        equal = 0_c_int
        call get_expr(left_raw, lp, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, rp, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(lp%arena, rp%arena)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        equal = merge(1_c_int, 0_c_int, left%id == right%id)
    end function fortsym_expr_equal

    function fortsym_expr_node_count(raw, count, message, capacity) &
            bind(c, name="fortsym_expr_node_count") result(status)
        type(c_ptr), value :: raw
        integer(c_size_t), intent(out) :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        count = 0_c_size_t
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) count = int(e%node_count(), c_size_t)
    end function fortsym_expr_node_count

    function fortsym_expr_operation_count(raw, count, message, capacity) &
            bind(c, name="fortsym_expr_operation_count") result(status)
        type(c_ptr), value :: raw
        integer(c_size_t), intent(out) :: count
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        count = 0_c_size_t
        call get_expr(raw, p, e, status, message, capacity)
        if (status == FORTSYM_OK) then
            count = int(e%operation_count(), c_size_t)
        end if
    end function fortsym_expr_operation_count

    function fortsym_expr_free_symbols(raw, buffer, capacity, required, &
            message, message_capacity) bind(c, name="fortsym_expr_free_symbols") &
            result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e
        type(str_t), allocatable :: names(:)

        required = 0_c_size_t
        call get_expr(raw, p, e, status, message, message_capacity)
        if (status /= FORTSYM_OK) return
        call collect_free_symbols(e, names)
        call put_symbol_names(names, buffer, capacity, required, status, &
            message, message_capacity)
    end function fortsym_expr_free_symbols

    function fortsym_expr_text(raw, buffer, capacity, required, message, &
            message_capacity) bind(c, name="fortsym_expr_text") result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        required = 0_c_size_t
        call get_expr(raw, p, e, status, message, message_capacity)
        if (status /= FORTSYM_OK) return
        call put_text(print_expr(e), buffer, capacity, required, status, &
            message, message_capacity)
    end function fortsym_expr_text

    !> Emit one scalar kernel through the FortGen IR backend. Each output is
    !> named; every free symbol must be one of the named real inputs. The
    !> returned source is not a proof: consumers read it back or test it.
    function fortsym_emit_kernel(name, target, input_names, input_count, &
            output_names, outputs, output_count, generator, regenerate_command, &
            buffer, capacity, required, message, message_capacity) &
            bind(c, name="fortsym_emit_kernel") result(status)
        character(kind=c_char), intent(in) :: name(*)
        integer(c_int), value :: target
        type(c_ptr), value :: generator, regenerate_command
        type(c_ptr), intent(in) :: input_names(*), output_names(*), outputs(*)
        integer(c_size_t), value :: input_count, output_count
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p, first
        type(expr_t), allocatable :: roots(:)
        type(kernel_emit_spec_t) :: spec, vjp_spec, jvp_spec
        type(kernel_ir_t) :: ir, vjp_ir, jvp_ir
        type(str_t) :: source
        character(:), allocatable :: text, diagnostic
        logical :: ok
        integer :: k, n_inputs, n_outputs

        required = 0_c_size_t
        call put_error(message, message_capacity, FORTSYM_OK)
        status = FORTSYM_OK
        if (output_count == 0_c_size_t .or. &
            output_count > int(huge(0), c_size_t) .or. &
            input_count > int(huge(0), c_size_t)) then
            call fail(status, message, message_capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        select case (target)
        case (FORTSYM_KERNEL_FORTRAN, FORTSYM_KERNEL_CUDA, FORTSYM_KERNEL_PYTHON, &
                FORTSYM_KERNEL_WARP, FORTSYM_KERNEL_WARP_GRAD, FORTSYM_KERNEL_JAX, &
                FORTSYM_KERNEL_JAX_GRAD, FORTSYM_KERNEL_TORCH, FORTSYM_KERNEL_TORCH_GRAD, &
                FORTSYM_KERNEL_FORTAD_RULE)
            continue
        case default
            call fail_reason(status, message, message_capacity, &
                FORTSYM_UNSUPPORTED, "kernel target is not provided by FortGen")
            return
        end select
        n_inputs = int(input_count)
        n_outputs = int(output_count)
        spec%name = kernel_str(from_c_string(name))
        allocate (spec%args(n_inputs), spec%outputs(n_outputs), roots(n_outputs))
        do k = 1, n_inputs
            call c_name(input_names(k), text, ok)
            if (.not. ok) then
                call fail(status, message, message_capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
            spec%args(k) = kernel_str(text)
        end do
        nullify(first)
        do k = 1, n_outputs
            call c_name(output_names(k), text, ok)
            if (.not. ok) then
                call fail(status, message, message_capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
            spec%outputs(k) = kernel_str(text)
            call get_expr(outputs(k), p, roots(k), status, message, &
                message_capacity)
            if (status /= FORTSYM_OK) return
            if (k == 1) first => p
            if (.not. associated(p%arena, first%arena)) then
                call fail(status, message, message_capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        spec%generator = kernel_str("fortsym_emit_kernel")
        call c_name(generator, text, ok)
        if (ok) spec%generator = kernel_str(text)
        spec%regenerate_command = kernel_str("rerun the generating script")
        call c_name(regenerate_command, text, ok)
        if (ok) spec%regenerate_command = kernel_str(text)
        select case (target)
        case (FORTSYM_KERNEL_CUDA)
            spec%target = KERNEL_TARGET_CUDA
        case (FORTSYM_KERNEL_PYTHON, FORTSYM_KERNEL_WARP, FORTSYM_KERNEL_WARP_GRAD, &
                FORTSYM_KERNEL_JAX, FORTSYM_KERNEL_JAX_GRAD, FORTSYM_KERNEL_TORCH, &
                FORTSYM_KERNEL_TORCH_GRAD, FORTSYM_KERNEL_FORTAD_RULE)
            spec%target = KERNEL_TARGET_DEFAULT
        case default
            spec%target = KERNEL_TARGET_FORTRAN_CPU
        end select
        call lower_kernel_ir(roots, ir, ok, diagnostic)
        if (ok) then
            select case (target)
            case (FORTSYM_KERNEL_CUDA)
                source = emit_cuda_device_ir(ir, spec, ok, diagnostic)
            case (FORTSYM_KERNEL_PYTHON)
                source = emit_python_kernel_ir(ir, spec, ok, diagnostic)
            case (FORTSYM_KERNEL_WARP)
                source = emit_warp_kernel_ir(ir, spec, ok, diagnostic)
            case (FORTSYM_KERNEL_WARP_GRAD)
                call reverse_kernel(first%arena%value, roots, spec, vjp_ir, vjp_spec, &
                    ok, diagnostic)
                if (ok) source = emit_warp_grad_ir(ir, spec, vjp_ir, vjp_spec, ok, &
                    diagnostic)
            case (FORTSYM_KERNEL_JAX)
                source = emit_framework_kernel_ir(ir, spec, FRAMEWORK_JAX, ok, diagnostic)
            case (FORTSYM_KERNEL_TORCH)
                source = emit_framework_kernel_ir(ir, spec, FRAMEWORK_TORCH, ok, diagnostic)
            case (FORTSYM_KERNEL_JAX_GRAD, FORTSYM_KERNEL_TORCH_GRAD)
                call reverse_kernel(first%arena%value, roots, spec, vjp_ir, vjp_spec, &
                    ok, diagnostic)
                if (ok) then
                    if (target == FORTSYM_KERNEL_JAX_GRAD) then
                        source = emit_framework_grad_ir(ir, spec, vjp_ir, vjp_spec, &
                            FRAMEWORK_JAX, ok, diagnostic)
                    else
                        source = emit_framework_grad_ir(ir, spec, vjp_ir, vjp_spec, &
                            FRAMEWORK_TORCH, ok, diagnostic)
                    end if
                end if
            case (FORTSYM_KERNEL_FORTAD_RULE)
                call reverse_kernel(first%arena%value, roots, spec, vjp_ir, vjp_spec, &
                    ok, diagnostic)
                if (ok) call forward_kernel(first%arena%value, roots, spec, jvp_ir, &
                    jvp_spec, ok, diagnostic)
                if (ok) source = emit_fortad_rule_ir(ir, spec, jvp_ir, jvp_spec, vjp_ir, &
                    vjp_spec, ok, diagnostic)
            case default
                source = emit_fortran_kernel_ir(ir, spec, ok, diagnostic)
            end select
        end if
        if (.not. ok) then
            call fail_reason(status, message, message_capacity, &
                FORTSYM_UNSUPPORTED, diagnostic)
            return
        end if
        call put_text(source, buffer, capacity, required, status, message, &
            message_capacity)
    end function fortsym_emit_kernel

    !> Reverse derivative of the kernel `roots` with `spec`: arguments, then
    !> `adj_<output>` per output, returning `adj_<argument>` =
    !> sum_j adj_j d(output_j)/d(argument) per argument.
    subroutine reverse_kernel(arena, roots, spec, vjp_ir, vjp_spec, ok, diagnostic)
        type(arena_t), target, intent(inout) :: arena
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: spec
        type(kernel_ir_t), intent(out) :: vjp_ir
        type(kernel_emit_spec_t), intent(out) :: vjp_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: diagnostic
        type(expr_t), allocatable :: adjoints(:), gradient(:)
        type(expr_t) :: x
        character(:), allocatable :: name
        integer :: i, j, n_args, n_outputs

        n_args = size(spec%args)
        n_outputs = size(spec%outputs)
        vjp_spec = spec
        vjp_spec%name = kernel_str(kernel_chars(spec%name)//"_vjp")
        deallocate (vjp_spec%args, vjp_spec%outputs)
        allocate (vjp_spec%args(n_args + n_outputs), vjp_spec%outputs(n_args))
        allocate (adjoints(n_outputs), gradient(n_args))
        vjp_spec%args(1:n_args) = spec%args
        do j = 1, n_outputs
            name = unused_name("adj_"//kernel_chars(spec%outputs(j)), &
                vjp_spec%args(1:n_args + j - 1), spec%outputs)
            vjp_spec%args(n_args + j) = kernel_str(name)
            adjoints(j) = sym(arena, name)
        end do
        do i = 1, n_args
            x = sym(arena, kernel_chars(spec%args(i)))
            gradient(i) = num(arena, 0)
            do j = 1, n_outputs
                gradient(i) = gradient(i) + adjoints(j)*diff(roots(j), x)
            end do
            name = unused_name("adj_"//kernel_chars(spec%args(i)), &
                vjp_spec%args, vjp_spec%outputs(1:i - 1))
            vjp_spec%outputs(i) = kernel_str(name)
        end do
        call lower_kernel_ir(gradient, vjp_ir, ok, diagnostic)
    end subroutine reverse_kernel

    !> Forward derivative of the kernel `roots` with `spec`: arguments, then
    !> `<argument>_d` per argument, returning `<output>_d` =
    !> sum_i d(output)/d(argument_i) <argument_i>_d per output.
    subroutine forward_kernel(arena, roots, spec, jvp_ir, jvp_spec, ok, diagnostic)
        type(arena_t), target, intent(inout) :: arena
        type(expr_t), intent(in) :: roots(:)
        type(kernel_emit_spec_t), intent(in) :: spec
        type(kernel_ir_t), intent(out) :: jvp_ir
        type(kernel_emit_spec_t), intent(out) :: jvp_spec
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: diagnostic
        type(expr_t), allocatable :: args(:), tangents(:), outputs(:)
        character(:), allocatable :: name
        integer :: i, j, n_args, n_outputs

        n_args = size(spec%args)
        n_outputs = size(spec%outputs)
        jvp_spec = spec
        jvp_spec%name = kernel_str(kernel_chars(spec%name)//"_jvp")
        deallocate (jvp_spec%args, jvp_spec%outputs)
        allocate (jvp_spec%args(2*n_args), jvp_spec%outputs(n_outputs))
        allocate (args(n_args), tangents(n_args), outputs(n_outputs))
        jvp_spec%args(1:n_args) = spec%args
        do i = 1, n_args
            args(i) = sym(arena, kernel_chars(spec%args(i)))
            name = unused_name(kernel_chars(spec%args(i))//"_d", &
                jvp_spec%args(1:n_args + i - 1), spec%outputs)
            jvp_spec%args(n_args + i) = kernel_str(name)
            tangents(i) = sym(arena, name)
        end do
        do j = 1, n_outputs
            outputs(j) = num(arena, 0)
            do i = 1, n_args
                outputs(j) = outputs(j) + tangents(i)*diff(roots(j), args(i))
            end do
            name = unused_name(kernel_chars(spec%outputs(j))//"_d", jvp_spec%args, &
                jvp_spec%outputs(1:j - 1))
            jvp_spec%outputs(j) = kernel_str(name)
        end do
        call lower_kernel_ir(outputs, jvp_ir, ok, diagnostic)
    end subroutine forward_kernel

    !> `stem`, extended by underscores until no name in `a` or `b` equals it.
    function unused_name(stem, a, b) result(name)
        character(*), intent(in) :: stem
        type(kernel_str_t), intent(in) :: a(:), b(:)
        character(:), allocatable :: name
        integer :: k
        logical :: taken

        name = stem
        do
            taken = .false.
            do k = 1, size(a)
                taken = taken .or. kernel_chars(a(k)) == name
            end do
            do k = 1, size(b)
                taken = taken .or. kernel_chars(b(k)) == name
            end do
            if (.not. taken) return
            name = name//"_"
        end do
    end function unused_name

    !> Read one NUL-terminated name of bounded length from a C string array.
    subroutine c_name(raw, text, ok)
        type(c_ptr), value :: raw
        character(:), allocatable, intent(out) :: text
        logical, intent(out) :: ok
        character(kind=c_char), pointer :: source(:)
        integer :: n

        ok = .false.
        text = ""
        if (.not. c_associated(raw)) return
        call c_f_pointer(raw, source, [MAX_KERNEL_NAME])
        n = 0
        do while (n < MAX_KERNEL_NAME)
            if (source(n + 1) == c_null_char) exit
            n = n + 1
        end do
        if (n == 0 .or. n == MAX_KERNEL_NAME) return
        text = transfer(source(1:n), repeat(" ", n))
        ok = .true.
    end subroutine c_name

    function fortsym_expr_name(raw, buffer, capacity, required, message, &
            message_capacity) bind(c, name="fortsym_expr_name") result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        required = 0_c_size_t
        call get_expr(raw, p, e, status, message, message_capacity)
        if (status /= FORTSYM_OK) return
        call put_text(e%name(), buffer, capacity, required, status, &
            message, message_capacity)
    end function fortsym_expr_name

    function fortsym_expr_exact_text(raw, buffer, capacity, required, message, &
            message_capacity) bind(c, name="fortsym_expr_exact_text") result(status)
        type(c_ptr), value :: raw
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        required = 0_c_size_t
        call get_expr(raw, p, e, status, message, message_capacity)
        if (status /= FORTSYM_OK) return
        call put_text(e%exact_text(), buffer, capacity, required, status, &
            message, message_capacity)
    end function fortsym_expr_exact_text

    function fortsym_expr_int_value(raw, value, message, capacity) &
            bind(c, name="fortsym_expr_int_value") result(status)
        type(c_ptr), value :: raw
        integer(c_int64_t), intent(out) :: value
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        value = 0_c_int64_t
        call get_expr(raw, p, e, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (e%kind() /= NK_INT .and. e%kind() /= NK_RAT) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = int(e%int_value(), c_int64_t)
    end function fortsym_expr_int_value

    function fortsym_expr_real_value(raw, value, message, capacity) &
            bind(c, name="fortsym_expr_real_value") result(status)
        type(c_ptr), value :: raw
        real(c_double), intent(out) :: value
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: status
        type(expr_owner_t), pointer :: p
        type(expr_t) :: e

        value = 0.0_c_double
        call get_expr(raw, p, e, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (e%kind() /= NK_REAL) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        value = e%real_value()
    end function fortsym_expr_real_value

    subroutine get_chart_inputs(raw, coordinates, position, dimension, chart, &
            a, status, message, capacity)
        type(c_ptr), value :: raw, coordinates, position
        integer(c_size_t), value :: dimension
        type(chart_t), intent(out) :: chart
        type(arena_owner_t), pointer :: a
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: u(DIM), x(DIM)
        type(c_ptr), pointer :: coordinate_values(:), position_values(:)
        integer :: k, shape(1)

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (dimension /= int(DIM, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM
        call c_f_pointer(coordinates, coordinate_values, shape)
        call c_f_pointer(position, position_values, shape)
        do k = 1, DIM
            call get_expr(coordinate_values(k), owner, u(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            call get_expr(position_values(k), owner, x(k), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        chart = chart_create(a%value, u, x)
    end subroutine get_chart_inputs

    subroutine get_chart_connection_input(raw, coordinates, position, components, &
            chart, a, connection, status, message, capacity, convention)
        type(c_ptr), value :: raw, coordinates, position, components
        type(chart_t), intent(out) :: chart
        type(arena_owner_t), pointer :: a
        type(connection_t), intent(out) :: connection
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int), optional, intent(in) :: convention
        type(c_ptr), pointer :: component_values(:)
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(DIM, DIM, DIM)
        integer :: aindex, b, cindex, flat, shape(1)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. c_associated(components)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM*DIM*DIM
        call c_f_pointer(components, component_values, shape)
        flat = 0
        do cindex = 1, DIM
            do b = 1, DIM
                do aindex = 1, DIM
                    flat = flat + 1
                    call get_expr(component_values(flat), owner, &
                        values(aindex, b, cindex), status, message, capacity)
                    if (status /= FORTSYM_OK) return
                    if (.not. associated(owner%arena, a)) then
                        call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                        return
                    end if
                end do
            end do
        end do
        if (present(convention)) then
            connection = connection_create(values, chart%u, convention)
        else
            connection = connection_create(values, chart%u)
        end if
        if (.not. connection_valid(connection)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_chart_connection_input

    subroutine get_metric_input(raw, components, signature, orientation, a, &
            metric, status, message, capacity)
        type(c_ptr), value :: raw, components, signature
        integer(c_int), value :: orientation
        type(arena_owner_t), pointer :: a
        type(metric_t), intent(out) :: metric
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: component_values(:)
        integer(c_int), pointer :: signature_values(:)
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(DIM, DIM)
        integer :: i, j, flat, shape_components(1), shape_signature(1)
        integer :: signature_values_fortran(DIM)

        metric = metric_t()
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. c_associated(components) .or. .not. c_associated(signature)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape_components(1) = DIM*DIM
        shape_signature(1) = DIM
        call c_f_pointer(components, component_values, shape_components)
        call c_f_pointer(signature, signature_values, shape_signature)
        flat = 0
        do j = 1, DIM
            do i = 1, DIM
                flat = flat + 1
                call get_expr(component_values(flat), owner, values(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        do i = 1, DIM
            signature_values_fortran(i) = int(signature_values(i))
        end do
        metric = metric_create(values, signature_values_fortran, orientation)
        if (.not. metric_valid(metric)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_metric_input

    subroutine get_metric_chart_input(raw, coordinates, position, components, &
            signature, orientation, chart, metric, a, status, message, capacity)
        type(c_ptr), value :: raw, coordinates, position, components, signature
        integer(c_int), value :: orientation
        type(chart_t), intent(out) :: chart
        type(metric_t), intent(out) :: metric
        type(arena_owner_t), pointer :: a
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: components_value(DIM, DIM), coordinates_value(DIM)
        integer :: signature_value(DIM)

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_metric_input(raw, components, signature, orientation, a, metric, &
            status, message, capacity)
        if (status /= FORTSYM_OK) return
        components_value = metric_covariant(metric)
        signature_value = metric_signature(metric)
        coordinates_value = chart%u
        metric = metric_create(components_value, signature_value, &
            metric_orientation(metric), coordinates_value)
        if (.not. metric_valid(metric)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_metric_chart_input

    subroutine get_spacetime_metric_input(raw, components, dimension, &
            coordinates, signature, orientation, a, metric, status, message, &
            capacity)
        type(c_ptr), value :: raw, components, coordinates, signature
        integer(c_int), value :: dimension, orientation
        type(arena_owner_t), pointer :: a
        type(spacetime_metric_t), intent(out) :: metric
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: component_values(:), coordinate_values(:)
        integer(c_int), pointer :: signature_values(:)
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(SPACETIME_DIM, SPACETIME_DIM)
        type(expr_t) :: coordinates_value(SPACETIME_DIM)
        integer :: i, j, flat, shape_components(1), shape_coordinates(1)
        integer :: shape_signature(1), signature_fortran(SPACETIME_DIM)

        metric = spacetime_metric_t()
        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (dimension < 1_c_int .or. dimension > int(SPACETIME_DIM, c_int)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (.not. c_associated(components) .or. &
            .not. c_associated(coordinates) .or. &
            .not. c_associated(signature)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape_components(1) = SPACETIME_DIM*SPACETIME_DIM
        shape_coordinates(1) = SPACETIME_DIM
        shape_signature(1) = SPACETIME_DIM
        call c_f_pointer(components, component_values, shape_components)
        call c_f_pointer(coordinates, coordinate_values, shape_coordinates)
        call c_f_pointer(signature, signature_values, shape_signature)
        values = num(a%value, 0)
        signature_fortran = 1
        do j = 1, int(dimension)
            do i = 1, int(dimension)
                flat = (j - 1)*SPACETIME_DIM + i
                call get_expr(component_values(flat), owner, values(i, j), &
                    status, message, capacity)
                if (status /= FORTSYM_OK) return
                if (.not. associated(owner%arena, a)) then
                    call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                    return
                end if
            end do
        end do
        do i = 1, int(dimension)
            call get_expr(coordinate_values(i), owner, coordinates_value(i), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
            signature_fortran(i) = int(signature_values(i))
        end do
        metric = spacetime_metric_create(values, int(dimension), &
            coordinates_value, signature_fortran, int(orientation))
        if (.not. spacetime_metric_valid(metric)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_spacetime_metric_input

    subroutine get_spacetime_form_input(metric, a, raw, degree, value, status, &
            message, capacity)
        type(spacetime_metric_t), intent(in) :: metric
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        integer(c_size_t), value :: degree
        type(spacetime_form_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: component_values(:)
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(16), coefficients4(4), coefficients6(6)
        integer :: mask, index, shape(1)

        value = spacetime_form_t()
        if (degree > int(SPACETIME_DIM, c_size_t) .or. &
            .not. c_associated(raw)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = 2**SPACETIME_DIM
        call c_f_pointer(raw, component_values, shape)
        do mask = 0, 2**SPACETIME_DIM - 1
            call get_expr(component_values(mask + 1), owner, values(mask + 1), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        select case (int(degree))
        case (0)
            value = spacetime_form_scalar(metric, values(1))
        case (1)
            coefficients4(1) = values(2)
            coefficients4(2) = values(3)
            coefficients4(3) = values(5)
            coefficients4(4) = values(9)
            value = spacetime_form_one(metric, coefficients4)
        case (2)
            index = 0
            do mask = 0, 2**SPACETIME_DIM - 1
                if (popcnt(mask) /= 2) cycle
                index = index + 1
                coefficients6(index) = values(mask + 1)
            end do
            value = spacetime_form_two(metric, coefficients6)
        case (3)
            index = 0
            do mask = 0, 2**SPACETIME_DIM - 1
                if (popcnt(mask) /= 3) cycle
                index = index + 1
                coefficients4(index) = values(mask + 1)
            end do
            value = spacetime_form_three(metric, coefficients4)
        case (4)
            value = spacetime_form_four(metric, values(16))
        end select
        if (.not. spacetime_form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_spacetime_form_input

    subroutine get_spacetime_tensor_input(metric, a, raw, rank, variance, &
            density_weight, value, status, message, capacity)
        type(spacetime_metric_t), intent(in) :: metric
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw, variance
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        type(spacetime_tensor_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: component_values(:)
        integer(c_int), pointer :: variance_values(:)
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(0:SPACETIME_TENSOR_COMPONENTS - 1)
        integer :: metadata(SPACETIME_TENSOR_MAX_RANK)
        integer :: indices(SPACETIME_TENSOR_MAX_RANK)
        integer :: count, flat, fixed_flat, k, shape(1), dimension

        value = spacetime_tensor_t()
        status = FORTSYM_INVALID_ARGUMENT
        if (rank > int(SPACETIME_TENSOR_MAX_RANK, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        if (.not. c_associated(raw)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (rank > 0_c_size_t) then
            if (.not. c_associated(variance)) then
                call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
        end if
        shape(1) = SPACETIME_TENSOR_COMPONENTS
        call c_f_pointer(raw, component_values, shape)
        metadata = 0
        if (rank > 0_c_size_t) then
            shape(1) = int(rank)
            call c_f_pointer(variance, variance_values, shape)
            do k = 1, int(rank)
                if (variance_values(k) /= 1_c_int .and. &
                    variance_values(k) /= -1_c_int) then
                    call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
                    return
                end if
                metadata(k) = int(variance_values(k))
            end do
        end if
        dimension = spacetime_metric_dimension(metric)
        count = spacetime_component_count(int(rank), dimension)
        values = num(a%value, 0)
        do flat = 0, count - 1
            call spacetime_decode_index(flat, int(rank), indices, dimension)
            fixed_flat = spacetime_encode_index(indices, int(rank), SPACETIME_DIM)
            call get_expr(component_values(fixed_flat + 1), owner, values(flat), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = spacetime_tensor_from_storage(metric, int(rank), values, metadata, &
            int(density_weight))
        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_spacetime_tensor_input

    subroutine make_spacetime_tensor_array(a, value, rank, out, status, message, &
            capacity)
        type(arena_owner_t), pointer :: a
        type(spacetime_tensor_t), intent(in) :: value
        integer, intent(in) :: rank
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: values(1:SPACETIME_TENSOR_COMPONENTS)
        integer :: indices(SPACETIME_TENSOR_MAX_RANK)
        integer :: active_count, flat, fixed_flat, dimension

        if (.not. spacetime_tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        values = num(a%value, 0)
        dimension = spacetime_tensor_dimension(value)
        active_count = spacetime_component_count(rank, dimension)
        do flat = 0, active_count - 1
            call spacetime_decode_index(flat, rank, indices, dimension)
            fixed_flat = spacetime_encode_index(indices, rank, SPACETIME_DIM)
            values(fixed_flat + 1) = spacetime_tensor_component_flat(value, indices)
        end do
        call make_expr_array(a, values, out, SPACETIME_DIM**rank, status, message, &
            capacity)
    end subroutine make_spacetime_tensor_array

    subroutine get_spacetime_vector_input(a, raw, value, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        type(expr_t), intent(out) :: value(SPACETIME_DIM)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: values(:)
        type(expr_owner_t), pointer :: owner
        integer :: i, shape(1)

        if (.not. c_associated(raw)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = SPACETIME_DIM
        call c_f_pointer(raw, values, shape)
        do i = 1, SPACETIME_DIM
            call get_expr(values(i), owner, value(i), status, message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_spacetime_vector_input

    subroutine make_spacetime_form_array(a, value, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(spacetime_form_t), intent(in) :: value
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: values(2**SPACETIME_DIM)
        integer :: mask

        if (.not. spacetime_form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        do mask = 0, 2**SPACETIME_DIM - 1
            values(mask + 1) = spacetime_form_component(value, mask)
        end do
        call make_expr_array(a, values, out, 2**SPACETIME_DIM, status, &
            message, capacity)
    end subroutine make_spacetime_form_array

    subroutine get_chart_map_inputs(raw, source_coordinates, source_position, &
            target_coordinates, target_position, forward, inverse, map, a, &
            status, message, capacity)
        type(c_ptr), value :: raw, source_coordinates, source_position
        type(c_ptr), value :: target_coordinates, target_position, forward, inverse
        type(chart_map_t), intent(out) :: map
        type(arena_owner_t), pointer :: a
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(arena_owner_t), pointer :: target_a
        type(chart_t) :: source, target
        type(expr_t) :: forward_values(DIM), inverse_values(DIM)

        call get_chart_inputs(raw, source_coordinates, source_position, &
            int(DIM, c_size_t), source, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_inputs(raw, target_coordinates, target_position, &
            int(DIM, c_size_t), target, target_a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(target_a, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call get_expr_vector(a, forward, forward_values, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr_vector(a, inverse, inverse_values, status, message, capacity)
        if (status /= FORTSYM_OK) return
        map = chart_map_create(source, target, forward_values, inverse_values)
        if (.not. map_valid(map)) then
            call fail_reason(status, message, capacity, FORTSYM_INVALID_ARGUMENT, &
                "chart map has an identically zero Jacobian")
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_chart_map_inputs

    subroutine get_expr_vector(a, raw, values, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        type(expr_t), intent(out) :: values(DIM)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: raw_values(:)
        type(expr_owner_t), pointer :: owner
        integer :: k, shape(1)

        if (.not. c_associated(raw)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM
        call c_f_pointer(raw, raw_values, shape)
        do k = 1, DIM
            call get_expr(raw_values(k), owner, values(k), status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_expr_vector

    subroutine get_chart_tensor_input(raw, coordinates, position, components, &
            rank, variance, density_weight, chart, a, value, status, message, &
            capacity)
        type(c_ptr), value :: raw, coordinates, position, components, variance
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        type(chart_t), intent(out) :: chart
        type(arena_owner_t), pointer :: a
        type(tensor_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity

        call get_chart_inputs(raw, coordinates, position, int(DIM, c_size_t), &
            chart, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_chart_tensor_for_chart(chart, a, components, rank, variance, &
            density_weight, value, status, message, capacity)
    end subroutine get_chart_tensor_input

    subroutine get_chart_tensor_for_chart(chart, a, components, rank, variance, &
            density_weight, value, status, message, capacity)
        type(chart_t), intent(in) :: chart
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: components, variance
        integer(c_size_t), value :: rank
        integer(c_int), value :: density_weight
        type(tensor_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: owner
        type(expr_t) :: values(0:MAX_COMPONENTS - 1)
        type(c_ptr), pointer :: component_values(:)
        integer(c_int), pointer :: variance_values(:)
        integer :: count, flat, k
        integer :: metadata(MAX_RANK), shape(1)

        status = FORTSYM_INVALID_ARGUMENT
        if (rank > int(MAX_RANK, c_size_t)) then
            call fail(status, message, capacity, FORTSYM_RESOURCE_LIMIT)
            return
        end if
        count = component_count(int(rank))
        if (.not. c_associated(components) .or. .not. c_associated(variance)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = count
        call c_f_pointer(components, component_values, shape)
        shape(1) = int(rank)
        call c_f_pointer(variance, variance_values, shape)
        metadata = 0
        do k = 1, int(rank)
            if (variance_values(k) /= 1_c_int .and. &
                variance_values(k) /= -1_c_int) then
                call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
            metadata(k) = int(variance_values(k))
        end do
        do flat = 1, count
            call get_expr(component_values(flat), owner, values(flat - 1), status, &
                message, capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        value = tensor_from_storage(chart, int(rank), values, metadata, &
            int(density_weight))
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_chart_tensor_for_chart

    subroutine clear_array_outputs(out)
        type(c_ptr), pointer, intent(inout) :: out(:)
        call clear_handles(out, size(out))
    end subroutine clear_array_outputs

    subroutine clear_handles(out, count)
        type(c_ptr), pointer, intent(inout) :: out(:)
        integer, intent(in) :: count
        integer :: k

        do k = 1, count
            out(k) = c_null_ptr
        end do
    end subroutine clear_handles

    subroutine prepare_expr_array(out, count, status, message, capacity)
        type(c_ptr), value :: out
        integer, intent(in) :: count
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: output(:)
        integer :: shape(1)

        status = FORTSYM_INVALID_ARGUMENT
        if (count <= 0 .or. .not. c_associated(out)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = count
        call c_f_pointer(out, output, shape)
        call clear_handles(output, count)
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine prepare_expr_array

    subroutine make_expr_array(a, values, out, count, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(expr_t), intent(in) :: values(:)
        type(c_ptr), value :: out
        integer, intent(in) :: count
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: output(:)
        type(expr_owner_t), pointer :: p
        integer :: k, shape(1)

        call prepare_expr_array(out, count, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (size(values) < count) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = count
        call c_f_pointer(out, output, shape)
        do k = 1, count
            if (.not. is_valid(values(k))) then
                call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
            nullify(p)
            allocate (p)
            p%arena => a
            p%id = values(k)%id
            a%references = a%references + 1
            output(k) = c_loc(p)
        end do
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine make_expr_array

    subroutine make_chart_matrix_array(a, matrix, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(expr_t), intent(in) :: matrix(DIM, DIM)
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: values(DIM*DIM)
        integer :: component, index, flat

        flat = 0
        do index = 1, DIM
            do component = 1, DIM
                flat = flat + 1
                values(flat) = matrix(component, index)
            end do
        end do
        call make_expr_array(a, values, out, DIM*DIM, status, message, capacity)
    end subroutine make_chart_matrix_array

    subroutine make_tensor_array(a, value, rank, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(tensor_t), intent(in) :: value
        integer, intent(in) :: rank
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: values(MAX_COMPONENTS)
        integer :: count, flat, indices(MAX_RANK), empty(0)

        if (rank < 0 .or. rank > MAX_RANK) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        count = component_count(rank)
        if (.not. tensor_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        do flat = 0, count - 1
            call decode_index(flat, rank, indices)
            if (rank == 0) then
                values(flat + 1) = tensor_component(value, empty)
            else
                values(flat + 1) = tensor_component(value, indices(1:rank))
            end if
        end do
        call make_expr_array(a, values, out, count, status, message, capacity)
    end subroutine make_tensor_array

    subroutine get_form_input(chart, a, raw, degree, value, status, message, capacity)
        type(chart_t), intent(in) :: chart
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        integer(c_size_t), value :: degree
        type(form_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: component_values(:)
        type(expr_t) :: coefficients(3)
        type(expr_t) :: scalar_value, component_value
        type(engine_result_t) :: zero_result
        integer :: shape(1), degree_value, mask

        value = form_t()
        status = FORTSYM_INVALID_ARGUMENT
        if (degree > int(FORM_MAX_DEGREE, c_size_t) .or. &
            .not. c_associated(raw)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        degree_value = int(degree)
        shape(1) = FORM_COMPONENTS
        call c_f_pointer(raw, component_values, shape)
        select case (degree_value)
        case (0)
            call get_form_component(a, component_values, 0, scalar_value, &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            value = form_scalar(scalar_value)
        case (1)
            call get_form_component(a, component_values, 1, coefficients(1), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            call get_form_component(a, component_values, 2, coefficients(2), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            call get_form_component(a, component_values, 4, coefficients(3), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            value = form_one(chart, coefficients)
        case (2)
            call get_form_component(a, component_values, 3, coefficients(1), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            call get_form_component(a, component_values, 5, coefficients(2), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            call get_form_component(a, component_values, 6, coefficients(3), &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            value = form_two(chart, coefficients)
        case (3)
            call get_form_component(a, component_values, 7, scalar_value, &
                status, message, capacity)
            if (status /= FORTSYM_OK) return
            value = form_three(chart, scalar_value)
        case (DIM + 1)
            do mask = 0, FORM_COMPONENTS - 1
                call get_form_component(a, component_values, mask, &
                    component_value, status, message, capacity)
                if (status /= FORTSYM_OK) return
                zero_result = a%engine%zero_test(component_value)
                if (.not. zero_result%ok .or. &
                    zero_result%verdict /= VERDICT_TRUE) then
                    call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
                    return
                end if
            end do
            value = form_zero(chart, DIM + 1)
        end select
        if (.not. form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_form_input

    subroutine get_form_component(a, values, mask, value, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(c_ptr), intent(in) :: values(:)
        integer, intent(in) :: mask
        type(expr_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: owner

        call get_expr(values(mask + 1), owner, value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
    end subroutine get_form_component

    subroutine get_vector_input(a, raw, value, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        type(expr_t), intent(out) :: value(DIM)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(c_ptr), pointer :: vector_values(:)
        type(expr_owner_t), pointer :: owner
        integer :: k, shape(1)

        status = FORTSYM_INVALID_ARGUMENT
        if (.not. c_associated(raw)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        shape(1) = DIM
        call c_f_pointer(raw, vector_values, shape)
        do k = 1, DIM
            call get_expr(vector_values(k), owner, value(k), status, message, &
                capacity)
            if (status /= FORTSYM_OK) return
            if (.not. associated(owner%arena, a)) then
                call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
                return
            end if
        end do
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_vector_input

    subroutine get_scalar_input(a, raw, value, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(c_ptr), value :: raw
        type(expr_t), intent(out) :: value
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: owner

        call get_expr(raw, owner, value, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(owner%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
            return
        end if
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine get_scalar_input

    subroutine make_form_array(a, value, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(form_t), intent(in) :: value
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_t) :: values(FORM_COMPONENTS)
        integer :: mask

        if (.not. form_valid(value)) then
            call fail(status, message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        do mask = 0, FORM_COMPONENTS - 1
            values(mask + 1) = form_component(value, mask)
        end do
        call make_expr_array(a, values, out, FORM_COMPONENTS, status, &
            message, capacity)
    end subroutine make_form_array

    pure function component_count(rank) result(count)
        integer, intent(in) :: rank
        integer :: count, k

        count = 1
        do k = 1, rank
            count = count*DIM
        end do
    end function component_count

    pure function spacetime_component_count(rank, dimension) result(count)
        integer, intent(in) :: rank, dimension
        integer :: count, k

        count = 1
        do k = 1, rank
            count = count*dimension
        end do
    end function spacetime_component_count

    pure function spacetime_encode_index(indices, rank, dimension) result(index)
        integer, intent(in) :: indices(SPACETIME_TENSOR_MAX_RANK)
        integer, intent(in) :: rank, dimension
        integer :: index, scale, k

        index = 0
        scale = 1
        do k = 1, rank
            index = index + (indices(k) - 1)*scale
            scale = scale*dimension
        end do
    end function spacetime_encode_index

    pure subroutine spacetime_decode_index(index, rank, indices, dimension)
        integer, intent(in) :: index, rank, dimension
        integer, intent(out) :: indices(SPACETIME_TENSOR_MAX_RANK)
        integer :: value, k

        indices = 1
        value = index
        do k = 1, rank
            indices(k) = mod(value, dimension) + 1
            value = value/dimension
        end do
    end subroutine spacetime_decode_index

    subroutine decode_index(flat, rank, indices)
        integer, intent(in) :: flat, rank
        integer, intent(out) :: indices(MAX_RANK)
        integer :: value, k

        indices = 1
        value = flat
        do k = 1, rank
            indices(k) = mod(value, DIM) + 1
            value = value/DIM
        end do
    end subroutine decode_index

    subroutine make_array_handles(a, values, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(expr_t), intent(in) :: values(DIM)
        type(c_ptr), pointer, intent(inout) :: out(:)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: p
        integer :: k

        status = FORTSYM_INVALID_ARGUMENT
        do k = 1, DIM
            if (.not. is_valid(values(k))) then
                call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
                return
            end if
            nullify(p)
            allocate (p)
            p%arena => a
            p%id = values(k)%id
            a%references = a%references + 1
            out(k) = c_loc(p)
        end do
        call put_error(message, capacity, FORTSYM_OK)
        status = FORTSYM_OK
    end subroutine make_array_handles

    subroutine begin_output(out, message, capacity)
        type(c_ptr), value :: out
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity

        if (c_associated(out)) call c_store_pointer(out, c_null_ptr)
        call put_error(message, capacity, FORTSYM_OK)
    end subroutine begin_output

    subroutine get_arena(raw, a, status, message, capacity)
        type(c_ptr), value :: raw
        type(arena_owner_t), pointer :: a
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity

        nullify(a)
        status = FORTSYM_INVALID_HANDLE
        if (.not. c_associated(raw)) then
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        call c_f_pointer(raw, a)
        if (.not. associated(a)) then
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        if (.not. allocated(a%value%nodes)) then
            nullify(a)
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        status = FORTSYM_OK
    end subroutine get_arena

    subroutine get_expr(raw, p, e, status, message, capacity)
        type(c_ptr), value :: raw
        type(expr_owner_t), pointer :: p
        type(expr_t), intent(out) :: e
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity

        nullify(p)
        nullify(e%a)
        e%id = 0
        status = FORTSYM_INVALID_HANDLE
        if (.not. c_associated(raw)) then
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        call c_f_pointer(raw, p)
        if (.not. associated(p)) then
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        if (.not. associated(p%arena)) then
            nullify(p)
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        e%a => p%arena%value
        e%id = p%id
        e%generation = e%a%generation_value()
        if (.not. is_valid(e)) then
            nullify(e%a)
            call put_error(message, capacity, FORTSYM_INVALID_HANDLE)
            return
        end if
        status = FORTSYM_OK
    end subroutine get_expr

    subroutine get_binary(raw, left_raw, right_raw, a, lp, rp, left, right, &
            status, message, capacity)
        type(c_ptr), value :: raw, left_raw, right_raw
        type(arena_owner_t), pointer :: a
        type(expr_owner_t), pointer :: lp, rp
        type(expr_t), intent(out) :: left, right
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity

        call get_arena(raw, a, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(left_raw, lp, left, status, message, capacity)
        if (status /= FORTSYM_OK) return
        call get_expr(right_raw, rp, right, status, message, capacity)
        if (status /= FORTSYM_OK) return
        if (.not. associated(lp%arena, a) .or. .not. associated(rp%arena, a)) then
            call fail(status, message, capacity, FORTSYM_FOREIGN_ARENA)
        end if
    end subroutine get_binary

    subroutine make_handle(a, e, out, status, message, capacity)
        type(arena_owner_t), pointer :: a
        type(expr_t), intent(in) :: e
        type(c_ptr), value :: out
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(expr_owner_t), pointer :: p

        status = FORTSYM_INVALID_ARGUMENT
        if (.not. c_associated(out)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        if (.not. associated(a) .or. .not. is_valid(e)) then
            call put_error(message, capacity, FORTSYM_INVALID_ARGUMENT)
            return
        end if
        allocate (p)
        p%arena => a
        p%id = e%id
        a%references = a%references + 1
        call c_store_pointer(out, c_loc(p))
        status = FORTSYM_OK
    end subroutine make_handle

    subroutine prepare_native_engine(a)
        type(arena_owner_t), pointer :: a

        a%engine%home => a%value
        nullify (a%engine%assumptions)
        if (associated(a%assumptions)) then
            if (a%assumptions%n > 0) then
                a%engine%assumptions => a%assumptions
            end if
        end if
    end subroutine prepare_native_engine

    subroutine release_arena(a)
        type(arena_owner_t), pointer :: a
        type(assumption_frame_t), pointer :: frame, previous

        if (.not. associated(a)) return
        a%references = a%references - 1
        if (a%references <= 0) then
            call a%value%clear()
            if (associated(a%assumptions)) deallocate (a%assumptions)
            frame => a%assumption_stack
            do while (associated(frame))
                previous => frame%previous
                if (associated(frame%context)) deallocate (frame%context)
                nullify (frame%context, frame%previous)
                deallocate (frame)
                frame => previous
            end do
            deallocate (a)
        end if
    end subroutine release_arena

    subroutine fail(status, message, capacity, code)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int), value :: code

        status = code
        call put_error(message, capacity, code)
    end subroutine fail

    subroutine fail_reason(status, message, capacity, code, reason)
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int), value :: code
        character(*), intent(in) :: reason

        status = code
        call put_reason(message, capacity, reason)
    end subroutine fail_reason

    function from_c_string(source) result(value)
        character(kind=c_char), intent(in) :: source(*)
        character(:), allocatable :: value
        integer :: n, k

        n = 0
        do while (source(n + 1) /= c_null_char)
            n = n + 1
        end do
        allocate (character(n) :: value)
        do k = 1, n
            value(k:k) = source(k)
        end do
    end function from_c_string

    subroutine put_error(buffer, capacity, code)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_int), value :: code
        character(len=64) :: error_text

        if (capacity == 0_c_size_t) return
        select case (code)
        case (FORTSYM_OK); error_text = ""
        case (FORTSYM_INVALID_ARGUMENT); error_text = "invalid argument"
        case (FORTSYM_INVALID_HANDLE); error_text = "invalid handle"
        case (FORTSYM_FOREIGN_ARENA); error_text = "foreign arena"
        case (FORTSYM_PARSE_ERROR); error_text = "parse error"
        case (FORTSYM_UNSUPPORTED); error_text = "unsupported operation"
        case (FORTSYM_RESOURCE_LIMIT); error_text = "resource limit"
        case (FORTSYM_CONFLICT); error_text = "contradictory assumptions"
        case default; error_text = "fortsym operation failed"
        end select
        call put_reason(buffer, capacity, error_text)
    end subroutine put_error

    subroutine put_reason(buffer, capacity, reason)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        character(*), intent(in) :: reason
        integer(c_size_t) :: n, k

        if (capacity == 0_c_size_t) return
        n = min(int(len_trim(reason), c_size_t), capacity - 1_c_size_t)
        do k = 1, n
            buffer(k) = reason(int(k):int(k))
        end do
        buffer(n + 1) = c_null_char
        do k = n + 2, capacity
            buffer(k) = c_null_char
        end do
    end subroutine put_reason

    subroutine put_text(source, buffer, capacity, required, status, message, &
            message_capacity)
        type(str_t), intent(in) :: source
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_size_t) :: n, k
        character(:), allocatable :: source_text

        source_text = source%chars()
        required = int(len(source_text), c_size_t) + 1_c_size_t
        status = FORTSYM_OK
        if (capacity > 0_c_size_t) then
            n = min(int(len(source_text), c_size_t), capacity - 1_c_size_t)
            do k = 1, n
                buffer(k) = source_text(int(k):int(k))
            end do
            buffer(n + 1) = c_null_char
        end if
        if (capacity < required) then
            call fail(status, message, message_capacity, FORTSYM_RESOURCE_LIMIT)
        end if
    end subroutine put_text

    !> Write names as name NUL name NUL ... NUL. The required size includes
    !> every separator and the final NUL; truncation retains a valid final NUL.
    subroutine put_symbol_names(names, buffer, capacity, required, status, &
            message, message_capacity)
        type(str_t), intent(in) :: names(:)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        integer(c_int), intent(out) :: status
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: message_capacity
        integer(c_size_t) :: position, available, take
        integer :: i, k
        character(:), allocatable :: source

        required = 1_c_size_t
        do i = 1, size(names)
            required = required + int(names(i)%len(), c_size_t) + 1_c_size_t
        end do
        status = FORTSYM_OK
        if (capacity == 0_c_size_t) return

        position = 1_c_size_t
        do i = 1, size(names)
            if (position >= capacity) exit
            source = names(i)%chars()
            if (index(source, achar(0)) /= 0) then
                call fail(status, message, message_capacity, FORTSYM_UNSUPPORTED)
                required = 0_c_size_t
                return
            end if
            available = capacity - position
            take = min(int(len(source), c_size_t), available)
            do k = 1, int(take)
                buffer(position + int(k - 1, c_size_t)) = source(k:k)
            end do
            position = position + take
            if (position < capacity) then
                buffer(position) = c_null_char
                position = position + 1_c_size_t
            end if
        end do
        if (position <= capacity) buffer(position) = c_null_char
        if (capacity < required) then
            call fail(status, message, message_capacity, FORTSYM_RESOURCE_LIMIT)
        end if
    end subroutine put_symbol_names

    subroutine c_store_pointer(address, value)
        type(c_ptr), value :: address, value
        type(c_ptr), pointer :: slot

        call c_f_pointer(address, slot)
        slot = value
    end subroutine c_store_pointer

end module fortsym_public_capi
