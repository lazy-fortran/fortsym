module fortsym
    ! The short public Fortran surface. Explicit arenas and the lower-level
    ! modules remain available for callers that need independent state.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: arena_t, node_kind_name, &
        NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL, NK_ALGEBRAIC
    use fortsym_string, only: str_t, str, chars, itoa, indexed, words
    use fortsym_context, only: context_t, current_arena
    use fortsym_expr, only: expr_t, sym, num, rat, exact, real_expr, &
        real_text_expr, algebraic_expr, const, func, func_in, partial, pi_expr, e_expr, &
        i_expr, oo_expr, zoo_expr, nan_expr, sin, cos, tan, asin, acos, atan, atan2, sinh, cosh, &
        tanh, asinh, acosh, atanh, exp, log, sqrt, abs, erf, erfc, &
        gamma, besselj, besseli, besselk, legendrep, legendreq, &
        elliptic_k, elliptic_e, &
        is_valid, same_arena, operator(+), operator(-), operator(*), &
        operator(/), operator(**), operator(==), operator(/=)
    use fortsym_relation, only: equal, unequal, less, less_equal, greater, &
        greater_equal
    use fortsym_predicates, only: is_number, is_algebraic
    use fortsym_subs, only: subs_impl => subs, subs_many_impl => subs_many
    use fortsym_eval, only: collect_free_symbols
    use fortsym_assume, only: assumption_context_t, &
        make_assumption_context, with_assumption, zero, negative, nonpositive, &
        positive, nonnegative, nonzero, real_valued, rational_valued, &
        integer_valued, positive_integer, algebraic_valued
    use fortsym_numeric, only: numeric_value, numeric_text, &
        numeric_precision_text, numeric_complex_text, &
        numeric_real_text_t, numeric_complex_text_t, numeric_callable_t
    use fortsym_engine, only: engine_result_t, VERDICT_UNKNOWN, VERDICT_TRUE, &
        VERDICT_FALSE, verdict_name
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_series_adapter, only: calculate_series, &
        calculate_series_coeff
    use fortsym_solve_adapter, only: calculate_solve
    use fortsym_linsolve_adapter, only: calculate_linsolve
    use fortsym_matrix_adapter, only: calculate_matrix_det, calculate_matrix_rank, &
        calculate_matrix_inverse, calculate_matrix_transpose, &
        calculate_matrix_add, calculate_matrix_negate, calculate_matrix_divide, &
        calculate_matrix_null_space, calculate_matrix_rref, &
        calculate_matrix_multiply, calculate_matrix_minor
    use fortsym_complexdom, only: complex_re_part => re_part, &
        complex_im_part => im_part, complex_conjugate => conjugate, &
        complex_arg_of => arg_of, complex_abs_of => abs_of, &
        complex_expand_expr => complex_expand
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, kernel, KERNEL_SUBROUTINE
    use fortsym_print, only: print_expr
    use fortsym_backend, only: BACKEND_PROTOCOL_VERSION, EXPRESSION_SCHEMA, &
        BACKEND_PROVED, BACKEND_DISPROVED, BACKEND_UNKNOWN, &
        backend_evidence_t, backend_result_t, backend_status_name, &
        serialize_expression, deserialize_expression, assess_identity, &
        assess_equivalence, evidence_json, emit_backend_kernel
    use fortsym_ode, only: solve_ode
    use fortsym_chart, only: DIM, chart_t, coords, chart_create, chart_create_on_patch, &
        chart_valid, chart_has_patch, chart_patch, covariant_basis, &
        reciprocal_basis, chart_metric_covariant => metric_covariant, &
        chart_metric_contravariant => metric_contravariant, sqrtg, &
        surface_measure, field_line_derivative, div_density, curl_density, &
        jacobian, christoffel, chart_grad => grad, &
        chart_divergence => divergence, curl, chart_laplacian => laplacian
    use fortsym_domain, only: manifold_t, patch_t, manifold_create, patch_create, &
        manifold_valid, manifold_dimension, manifold_name, manifold_has_boundary, &
        manifold_simply_connected, patch_valid, patch_dimension, patch_name, &
        patch_manifold, patch_is_open, patch_has_boundary, &
        patch_simply_connected, same_manifold, same_patch_parent, same_patch
    use fortsym_geometry_metadata, only: orientation_t, signature_t, &
        orientation_create, orientation_valid, orientation_value, &
        orientation_is_positive, orientation_is_negative, signature_create, &
        signature_valid, signature_dimension, signature_component, &
        signature_positive_count, signature_negative_count, &
        signature_is_lorentzian
    use fortsym_registry, only: toolkit_probe, toolkit_record_t, &
        toolkit_registry_t, registry_init, registry_register, registry_find, &
        registry_count, registry_name, registry_version, registry_owner, &
        registry_capability, registry_refusal, registry_enabled, registry_probe, &
        register_builtin_geometry, REGISTRY_MAX_TOOLKITS, &
        REGISTRY_NAME_LENGTH, REGISTRY_VERSION_LENGTH, REGISTRY_OWNER_LENGTH, &
        REGISTRY_DESCRIPTION_LENGTH, REGISTRY_MESSAGE_LENGTH
    use fortsym_chart_map, only: chart_map_t, chart_map_create, compose_maps, &
        chart_map_has_source_patch, chart_map_has_target_patch, &
        chart_map_source_patch, chart_map_target_patch, map_valid, map_jacobian, &
        inverse_jacobian, transform_tensor, transform_form, pullback
    use fortsym_form, only: form_t, form, form_scalar, form_one, form_two, &
        form_three, form_zero, form_component, form_degree, form_valid, add_forms, &
        subtract_forms, negate_form, wedge, &
        exterior_diff, star, hodge_star, interior, interior_product, &
        form_lie_derivative => lie_derivative, flat, sharp, scale_form, volume_form, &
        codifferential, codiff, laplace_de_rham, form_chart_bound, form_same_chart, &
        form_chart_compatible, form_metric_compatible
    use fortsym_form_tensor, only: form_from_tensor, tensor_from_form
    use fortsym_tensor, only: tensor_t, tensor, tensor_scalar, tensor_vector, &
        tensor_covector, tensor_from_components, tensor_from_matrix, &
        tensor_component, tensor_rank, tensor_variance, tensor_symmetry, killing, &
        declare_symmetry, SYMMETRY_NONE, SYMMETRIC, ANTISYMMETRIC, &
        tensor_density_weight, tensor_valid, tensor_same_arena, tensor_chart_bound, &
        tensor_same_chart, tensor_chart_compatible, tensor_coordinates_compatible, &
        tensor_metric_compatible, &
        density, density_factor, &
        vector, covector, &
        raise, lower, tensor_product, contract, trace, permute, symmetrize, &
        antisymmetrize, &
        metric_covariant_tensor, metric_contravariant_tensor, UPPER, LOWER_VARIANCE, &
        MAX_RANK, tensor_lie_derivative
    use fortsym_index, only: index_type_t, index_t, index_type, make_index, &
        index_valid, index_space_valid, index_dimension, index_category, &
        index_space_name, index_label, index_slot, index_variance, &
        index_is_dummy, same_index_space, compatible_indices, &
        INDEX_TANGENT, INDEX_COTANGENT, INDEX_SPACETIME, INDEX_INTERNAL, &
        INDEX_USER
    use fortsym_connection, only: covariant_diff, covariant_derivative, &
        covariant_divergence, connection_t, connection_create, connection_from_chart, &
        connection_from_metric, connection_valid, connection_arena, &
        connection_same_arena, connection_coordinates, connection_christoffel, &
        connection_convention, &
        CONNECTION_STANDARD, CONNECTION_OPPOSITE, torsion, nonmetricity, geodesic_residual, &
        christoffel_tensor, riemann_tensor, &
        first_bianchi_residual, second_bianchi_residual, ricci_tensor, scalar_curvature, &
        einstein_tensor
    use fortsym_magnetic, only: magnetic_field_t, magnetic_field, magnetic_upper, &
        magnetic_lower, magnetic_density, magnetic_chart_t, magnetic_chart, &
        magnetic_chart_valid, magnetic_chart_surface, magnetic_chart_field, &
        magnetic_chart_upper, magnetic_chart_lower, magnetic_chart_density, &
        magnetic_chart_average, magnetic_chart_potential_form, &
        magnetic_chart_flux_form, b_con, b_cov, b_density, b_flux_form, b_con_form, &
        b_density_form, h_cov, h_con, b_fourier, &
        b_fourier_density, j_fourier, flux_surface_t, flux_surface, &
        flux_surface_valid, flux_surface_label, flux_surface_measure, &
        flux_surface_average
    use fortsym_magnetic_weak, only: fourier_constitutive, &
        reluctivity_density, &
        fourier_constitutive_t, fourier_weak_form, fourier_weak_form_t, &
        fourier_source_t, fourier_load_t, fourier_source, fourier_load, &
        current_compatibility, nubar, fourier_constitutive_valid, &
        fourier_weak_form_valid, fourier_source_valid, fourier_load_valid, &
        fourier_source_matches, fourier_load_matches, &
        fourier_longitudinal_residual, &
        fourier_transverse_residual, fourier_longitudinal_flux, &
        fourier_transverse_flux, fourier_longitudinal_boundary_flux, &
        fourier_transverse_boundary_flux, fourier_transverse_boundary_contraction, &
        FOURIER_INVALID, FOURIER_LONGITUDINAL, &
        FOURIER_TRANSVERSE, SPACE_NONE, SPACE_NODAL, SPACE_EDGE, TRACE_NONE, &
        TRACE_NORMAL, TRACE_TANGENTIAL
    use fortsym_metric, only: metric_t, metric_create, metric_from_chart, &
        metric_components => metric_covariant, metric_inverse => metric_contravariant, &
        metric_det, metric_sqrtg, &
        metric_surface_measure, metric_inner, &
        metric_signature, metric_orientation, metric_valid, metric_arena, &
        metric_same_arena, metric_coordinate, metric_coordinates, &
        metric_has_coordinates, &
        metric_grad, metric_divergence, metric_laplacian, &
        metric_signature_type, metric_orientation_type, metric_create_metadata
    use fortsym_volume, only: metric_volume_density, levi_civita_symbol, &
        metric_levi_civita
    use fortsym_relativity, only: SPACETIME_DIM, spacetime_metric_t, &
        spacetime_metric_create, spacetime_metric_covariant, &
        spacetime_metric_contravariant, spacetime_metric_det, &
        spacetime_metric_sqrtg, spacetime_metric_signature, &
        spacetime_metric_orientation, spacetime_metric_dimension, &
        spacetime_metric_signature_type, spacetime_metric_orientation_type, &
        spacetime_metric_create_metadata, &
        spacetime_metric_valid, &
        spacetime_metric_arena, spacetime_metric_coordinates, &
        spacetime_metric_has_coordinates, spacetime_metric_flat, &
        spacetime_metric_sharp, spacetime_metric_grad, &
        spacetime_metric_divergence, spacetime_metric_laplacian, &
        spacetime_christoffel, &
        spacetime_riemann, spacetime_ricci, spacetime_scalar_curvature, &
        spacetime_einstein, spacetime_geodesic_residual
    use fortsym_spacetime_form, only: spacetime_form_t, spacetime_form_zero, &
        spacetime_form_scalar, spacetime_form_one, spacetime_form_two, &
        spacetime_form_three, spacetime_form_four, spacetime_form_component, &
        spacetime_form_degree, spacetime_form_dimension, spacetime_form_valid, &
        spacetime_form_same_arena, spacetime_volume_form, &
        spacetime_wedge, &
        spacetime_d, spacetime_exterior_diff, spacetime_hodge, spacetime_star, &
        spacetime_codifferential, spacetime_interior, &
        spacetime_interior_product, spacetime_lie, spacetime_lie_derivative, &
        spacetime_laplace_de_rham
    use fortsym_spacetime_form_tensor, only: spacetime_form_from_tensor, &
        spacetime_tensor_from_form
    use fortsym_spacetime_tensor, only: spacetime_tensor_t, &
        spacetime_tensor_scalar, spacetime_tensor_vector, &
        spacetime_tensor_covector, spacetime_tensor_from_components, &
        spacetime_tensor_component, spacetime_tensor_component_flat, &
        spacetime_tensor_rank, spacetime_tensor_dimension, &
        spacetime_tensor_variance, spacetime_tensor_density_weight, &
        spacetime_tensor_valid, spacetime_tensor_same_arena, &
        spacetime_tensor_density, spacetime_tensor_density_factor, &
        spacetime_tensor_raise, spacetime_tensor_lower, &
        spacetime_tensor_product, spacetime_tensor_contract, &
        spacetime_tensor_permute, spacetime_metric_covariant_tensor, &
        spacetime_metric_contravariant_tensor, spacetime_tensor_covariant_diff, &
        spacetime_tensor_lie_derivative, &
        spacetime_tensor_covariant_divergence, &
        spacetime_killing, &
        SPACETIME_UPPER, SPACETIME_LOWER
    use fortsym_flux, only: flux_coordinate_t, flux_coordinates, &
        flux_coordinate_valid, flux_coordinate_label, flux_coordinate_kind, &
        flux_coordinate_angles, flux_normal_residual, &
        straight_field_line_residual, clebsch_residuals, boozer_residuals, &
        hamada_residuals, FLUX_GENERIC, &
        FLUX_CLEBSCH, FLUX_STRAIGHT_FIELD_LINE, FLUX_BOOZER, FLUX_HAMADA, &
        CLEBSCH_RESIDUAL_COUNT, BOOZER_RESIDUAL_COUNT, HAMADA_RESIDUAL_COUNT
    use fortsym_maxwell, only: maxwell_field_strength, maxwell_gauge_transform, &
        maxwell_residual
    use fortsym_elliptic_log, only: elliptic_k_log_a, elliptic_k_log_b, &
        elliptic_e_log_a, elliptic_e_log_b
    implicit none
    private

    interface grad
        procedure :: chart_grad
        procedure :: metric_grad
    end interface grad

    ! The default-state geometry vocabulary is deliberately short. The
    ! explicit owner names remain available when callers need to select an
    ! arena or a lower-level implementation directly.
    interface make_chart
        procedure :: chart_default
        procedure :: chart_create
    end interface make_chart

    interface make_metric
        procedure :: metric_from_chart
        procedure :: metric_create
    end interface make_metric

    interface metric_covariant
        procedure :: chart_metric_covariant
        procedure :: metric_components
    end interface metric_covariant

    interface metric_contravariant
        procedure :: chart_metric_contravariant
        procedure :: metric_inverse
    end interface metric_contravariant

    interface divergence
        procedure :: chart_divergence
        procedure :: metric_divergence
    end interface divergence

    interface laplacian
        procedure :: chart_laplacian
        procedure :: metric_laplacian
    end interface laplacian

    interface lie
        procedure :: form_lie_derivative
        procedure :: tensor_lie_derivative
        procedure :: spacetime_tensor_lie_derivative
    end interface lie

    interface lie_derivative
        procedure :: form_lie_derivative
        procedure :: tensor_lie_derivative
        procedure :: spacetime_tensor_lie_derivative
    end interface lie_derivative

    public :: arena_t, node_kind_name
    public :: NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, NK_ADD, NK_MUL, &
        NK_POW, NK_FUNC, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL, NK_ALGEBRAIC
    public :: expr_t, sym, num, rat, exact, real_expr, real_text_expr, &
        algebraic_expr, const, &
        func, func_in, partial, equal, unequal, less, less_equal, greater, &
        greater_equal, pi_expr, e_expr, i_expr, oo_expr, zoo_expr, nan_expr, &
        is_valid, same_arena
    public :: is_number, is_algebraic
    public :: assumption_context_t, make_assumption_context, with_assumption, &
        zero, negative, nonpositive, positive, nonnegative, nonzero, real_valued, &
        rational_valued, integer_valued, positive_integer, algebraic_valued
    public :: str, chars, itoa, indexed, words
    public :: context_t, current_arena
    public :: subs, subs_many, diff, simplify, refine, expand, factor, &
        series, series_coeff, solve, linsolve, det, minor, rank, inv, matrix_transpose, &
        nullspace, rref, matrix_multiply, matrix_add, matrix_subtract, &
        matrix_negate, matrix_divide, operation_count, free_symbols
    public :: re_part, im_part, conjugate, arg_of, abs_of, complex_expand
    public :: kernel_spec_t, emit_kernel, kernel, KERNEL_SUBROUTINE
    public :: write(formatted)
    public :: engine_result_t, zero_test, VERDICT_UNKNOWN, VERDICT_TRUE, &
        VERDICT_FALSE, verdict_name
    public :: numeric_value, numeric_text, numeric_precision_text, &
        numeric_real_text_t, numeric_complex_text, numeric_complex_text_t, &
        numeric_callable_t
    public :: BACKEND_PROTOCOL_VERSION, EXPRESSION_SCHEMA, BACKEND_PROVED, &
        BACKEND_DISPROVED, BACKEND_UNKNOWN, backend_evidence_t, &
        backend_result_t, backend_status_name, serialize_expression, &
        deserialize_expression, assess_identity, assess_equivalence, &
        evidence_json, emit_backend_kernel
    public :: solve_ode
    public :: DIM, chart_t, coords, make_chart, chart_create, chart_create_on_patch, chart_valid, &
        chart_has_patch, chart_patch, covariant_basis, reciprocal_basis, &
        metric_covariant, metric_contravariant, sqrtg, surface_measure, jacobian, &
        christoffel, grad, divergence, div_density, field_line_derivative, curl, &
        curl_density, laplacian, &
        chart_map_t, &
        chart_map_create, compose_maps, &
        chart_map_has_source_patch, chart_map_has_target_patch, &
        chart_map_source_patch, chart_map_target_patch, &
        map_valid, map_jacobian, inverse_jacobian, transform_tensor, transform_form, &
        pullback, magnetic_field_t, magnetic_field, magnetic_upper, magnetic_lower, &
        magnetic_density, magnetic_chart_t, magnetic_chart, magnetic_chart_valid, &
        magnetic_chart_surface, magnetic_chart_field, magnetic_chart_upper, &
        magnetic_chart_lower, magnetic_chart_density, magnetic_chart_average, b_con, &
        magnetic_chart_potential_form, magnetic_chart_flux_form, &
        b_cov, b_density, b_flux_form, b_con_form, b_density_form, h_cov, h_con, b_fourier, &
        b_fourier_density, j_fourier, &
        flux_surface_t, flux_surface, flux_surface_valid, flux_surface_label, &
        flux_surface_measure, flux_surface_average, &
        flux_coordinate_t, flux_coordinates, flux_coordinate_valid, &
        flux_coordinate_label, flux_coordinate_kind, flux_coordinate_angles, &
        flux_normal_residual, straight_field_line_residual, clebsch_residuals, &
        boozer_residuals, &
        hamada_residuals, &
        FLUX_GENERIC, FLUX_CLEBSCH, FLUX_STRAIGHT_FIELD_LINE, FLUX_BOOZER, &
        FLUX_HAMADA, CLEBSCH_RESIDUAL_COUNT, BOOZER_RESIDUAL_COUNT, &
        HAMADA_RESIDUAL_COUNT, &
        fourier_constitutive, fourier_constitutive_t, fourier_weak_form, &
        fourier_weak_form_t, fourier_source_t, fourier_load_t, &
        fourier_source, fourier_load, current_compatibility, nubar, &
        reluctivity_density, &
        fourier_constitutive_valid, fourier_weak_form_valid, &
        fourier_source_valid, fourier_load_valid, fourier_source_matches, &
        fourier_load_matches, &
        fourier_longitudinal_residual, fourier_transverse_residual, &
        fourier_longitudinal_flux, fourier_transverse_flux, &
        fourier_longitudinal_boundary_flux, fourier_transverse_boundary_flux, &
        fourier_transverse_boundary_contraction, &
        FOURIER_INVALID, &
        FOURIER_LONGITUDINAL, FOURIER_TRANSVERSE, SPACE_NONE, SPACE_NODAL, &
        SPACE_EDGE, TRACE_NONE, TRACE_NORMAL, TRACE_TANGENTIAL, &
        metric_t, make_metric, metric_create, metric_from_chart, metric_det, metric_sqrtg, &
        metric_surface_measure, metric_inner, &
        metric_grad, metric_divergence, metric_laplacian, &
        metric_volume_density, levi_civita_symbol, metric_levi_civita, &
        metric_orientation, metric_valid, metric_arena, metric_same_arena, &
        metric_coordinate, metric_coordinates, metric_has_coordinates, &
        metric_signature_type, metric_orientation_type, metric_create_metadata, &
        orientation_t, signature_t, orientation_create, orientation_valid, &
        orientation_value, orientation_is_positive, orientation_is_negative, &
        signature_create, signature_valid, signature_dimension, &
        signature_component, signature_positive_count, signature_negative_count, &
        signature_is_lorentzian, &
        SPACETIME_DIM, spacetime_metric_t, spacetime_metric_create, &
        spacetime_metric_covariant, spacetime_metric_contravariant, &
        spacetime_metric_det, spacetime_metric_sqrtg, &
        spacetime_metric_flat, spacetime_metric_sharp, spacetime_metric_grad, &
        spacetime_metric_divergence, spacetime_metric_laplacian, &
        spacetime_metric_signature, spacetime_metric_orientation, &
        spacetime_metric_signature_type, spacetime_metric_orientation_type, &
        spacetime_metric_create_metadata, &
        spacetime_metric_valid, spacetime_metric_arena, &
        spacetime_metric_coordinates, spacetime_metric_has_coordinates, &
        spacetime_christoffel, spacetime_riemann, spacetime_ricci, &
        spacetime_scalar_curvature, spacetime_einstein, &
        spacetime_geodesic_residual, &
        spacetime_form_t, spacetime_form_zero, spacetime_form_scalar, &
        spacetime_form_one, spacetime_form_two, spacetime_form_three, &
        spacetime_form_four, spacetime_form_component, spacetime_form_degree, &
        spacetime_form_dimension, &
        spacetime_form_valid, spacetime_form_same_arena, spacetime_volume_form, &
        spacetime_wedge, spacetime_d, &
        spacetime_exterior_diff, spacetime_hodge, spacetime_star, &
        spacetime_codifferential, spacetime_interior, &
        spacetime_interior_product, spacetime_lie, spacetime_lie_derivative, &
        spacetime_laplace_de_rham, spacetime_form_from_tensor, &
        spacetime_tensor_from_form, &
        spacetime_tensor_t, spacetime_tensor_scalar, spacetime_tensor_vector, &
        spacetime_tensor_covector, spacetime_tensor_from_components, &
        spacetime_tensor_component, spacetime_tensor_component_flat, &
        spacetime_tensor_rank, spacetime_tensor_dimension, &
        spacetime_tensor_variance, spacetime_tensor_density_weight, &
        spacetime_tensor_valid, spacetime_tensor_same_arena, &
        spacetime_tensor_density, spacetime_tensor_density_factor, &
        spacetime_tensor_raise, spacetime_tensor_lower, spacetime_tensor_product, &
        spacetime_tensor_contract, spacetime_tensor_permute, &
        spacetime_metric_covariant_tensor, spacetime_metric_contravariant_tensor, &
        spacetime_tensor_covariant_diff, &
        spacetime_tensor_covariant_divergence, &
        spacetime_tensor_lie_derivative, &
        spacetime_killing, &
        SPACETIME_UPPER, SPACETIME_LOWER, &
        maxwell_field_strength, maxwell_gauge_transform, maxwell_residual, &
        form_t, form, form_scalar, form_one, form_two, &
        form_three, form_component, form_degree, form_valid, form_chart_bound, &
        form_same_chart, form_chart_compatible, form_metric_compatible, add_forms, &
        subtract_forms, negate_form, wedge, &
        exterior_diff, star, hodge_star, interior, interior_product, lie, &
        lie_derivative, flat, sharp, scale_form, volume_form, codifferential, codiff, &
        laplace_de_rham, form_from_tensor, &
        tensor_from_form, tensor_t, tensor, &
        tensor_scalar, tensor_vector, tensor_covector, tensor_from_components, &
        tensor_from_matrix, tensor_component, tensor_rank, tensor_variance, &
        tensor_symmetry, killing, declare_symmetry, SYMMETRY_NONE, SYMMETRIC, &
        ANTISYMMETRIC, &
        tensor_density_weight, tensor_valid, tensor_same_arena, tensor_chart_bound, &
        tensor_same_chart, tensor_chart_compatible, tensor_coordinates_compatible, &
        tensor_metric_compatible, &
        density, density_factor, &
        vector, covector, raise, &
        lower, tensor_product, contract, trace, permute, symmetrize, &
        antisymmetrize, metric_covariant_tensor, &
        metric_contravariant_tensor, UPPER, LOWER_VARIANCE, MAX_RANK, &
        toolkit_probe, toolkit_record_t, toolkit_registry_t, registry_init, &
        registry_register, registry_find, registry_count, registry_name, &
        registry_version, registry_owner, registry_capability, registry_refusal, &
        registry_enabled, registry_probe, register_builtin_geometry, &
        REGISTRY_MAX_TOOLKITS, REGISTRY_NAME_LENGTH, REGISTRY_VERSION_LENGTH, &
        REGISTRY_OWNER_LENGTH, REGISTRY_DESCRIPTION_LENGTH, REGISTRY_MESSAGE_LENGTH, &
        index_type_t, index_t, index_type, make_index, index_valid, &
        index_space_valid, index_dimension, index_category, index_space_name, &
        index_label, index_slot, index_variance, index_is_dummy, &
        same_index_space, compatible_indices, INDEX_TANGENT, &
        INDEX_COTANGENT, INDEX_SPACETIME, INDEX_INTERNAL, INDEX_USER, &
        covariant_diff, covariant_derivative, covariant_divergence, &
        connection_t, connection_create, connection_from_chart, connection_from_metric, &
        connection_valid, connection_arena, connection_same_arena, &
        connection_coordinates, connection_christoffel, connection_convention, &
        CONNECTION_STANDARD, CONNECTION_OPPOSITE, torsion, nonmetricity, &
        geodesic_residual, &
        christoffel_tensor, riemann_tensor, first_bianchi_residual, &
        second_bianchi_residual, &
        ricci_tensor, scalar_curvature, einstein_tensor
    public :: operator(+), operator(-), operator(*), operator(/), operator(**), &
        operator(==), operator(/=)
    public :: sin, cos, tan, asin, acos, atan, atan2, sinh, cosh, tanh, &
        asinh, acosh, atanh, exp, log, sqrt, abs, erf, erfc, gamma, &
        besselj, besseli, besselk, legendrep, legendreq, elliptic_k, elliptic_e, &
        elliptic_k_log_a, elliptic_k_log_b, elliptic_e_log_a, elliptic_e_log_b
    public :: default_arena, symbols
    public :: assignment(=)

    ! Native engine cached for the current context's arena; rebuilt when the
    ! context or its generation changes.
    type(native_engine_t), save :: default_engine
    type(arena_t), pointer, save :: engine_arena => null()
    integer(int64), save :: engine_generation = -1_int64

    interface assignment(=)
        module procedure assign_character
    end interface assignment(=)

    !> `print *, f` and `write (unit, *) f` print the expression.
    interface write(formatted)
        module procedure write_expr
    end interface write(formatted)

contains

    !> Default-state chart constructor: `c = make_chart(u, position)`.
    function chart_default(u, position) result(c)
        type(expr_t), intent(in) :: u(DIM), position(DIM)
        type(chart_t) :: c

        c = chart_create(default_arena(), u, position)
    end function chart_default

    !> The arena of the current context (fortsym_context), used by character
    !> assignment and symbols. It is single-threaded state. Callers that need
    !> concurrency should create an arena_t and use the explicit constructors.
    function default_arena() result(a)
        type(arena_t), pointer :: a
        a => current_arena()
    end function default_arena

    !> Replace one expression structurally.
    function subs(expression, old, new) result(result)
        type(expr_t), intent(in) :: expression, old, new
        type(engine_result_t) :: result

        if (.not. is_valid(expression)) then
            call report_failure(result, "subs: invalid expression")
            return
        end if
        if (.not. is_valid(old)) then
            call report_failure(result, "subs: invalid replacement")
            return
        end if
        if (.not. is_valid(new)) then
            call report_failure(result, "subs: invalid replacement")
            return
        end if
        if (.not. same_arena(expression, old) .or. &
            .not. same_arena(expression, new)) then
            call report_failure(result, "subs: expressions belong to different arenas")
            return
        end if

        result%value = subs_impl(expression, old, new)
        if (.not. is_valid(result%value)) then
            call report_failure(result, "subs: substitution failed")
        else
            result%ok = .true.
        end if
    end function subs

    !> Replace all old expressions simultaneously. Replacement expressions are
    !> not revisited, so swaps and coupled replacements do not cascade.
    function subs_many(expression, old, new) result(result)
        type(expr_t), intent(in) :: expression, old(:), new(:)
        type(engine_result_t) :: result
        integer :: k

        if (.not. is_valid(expression)) then
            call report_failure(result, "subs_many: invalid expression")
            return
        end if
        if (size(old) /= size(new)) then
            call report_failure(result, "subs_many: replacement size mismatch")
            return
        end if
        do k = 1, size(old)
            if (.not. is_valid(old(k)) .or. .not. is_valid(new(k))) then
                call report_failure(result, "subs_many: invalid replacement")
                return
            end if
            if (.not. same_arena(expression, old(k))) then
                call report_failure(result, "subs_many: expressions belong to different arenas")
                return
            end if
            if (.not. same_arena(expression, new(k))) then
                call report_failure(result, "subs_many: expressions belong to different arenas")
                return
            end if
        end do

        result%value = subs_many_impl(expression, old, new)
        if (.not. is_valid(result%value)) then
            call report_failure(result, "subs_many: substitution failed")
        else
            result%ok = .true.
        end if
    end function subs_many

    !> Differentiate and simplify through the native engine in the expression's
    !> arena. The low-level fortsym_diff module remains available when callers
    !> specifically need the unsimplified derivative DAG.
    function diff(expression, variable, assumptions) result(result)
        type(expr_t), intent(in) :: expression, variable
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result
        type(native_engine_t) :: engine

        if (.not. is_valid(expression) .or. .not. is_valid(variable)) then
            call report_failure(result, "diff: invalid expression")
            return
        end if
        if (.not. same_arena(expression, variable)) then
            call report_failure(result, "diff: expressions belong to different arenas")
            return
        end if

        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, "diff: assumptions belong to a different arena")
            return
        end if
        if (use_default_engine(expression, assumptions)) then
            result = default_engine%diff(expression, variable)
            return
        end if
        if (present(assumptions)) then
            engine = make_native_engine(expression%a, assumptions)
        else
            engine = make_native_engine(expression%a)
        end if
        result = engine%diff(expression, variable)
    end function diff

    !> Simplify an expression with the native engine in its owning arena.
    function simplify(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "simplify: invalid expression")
            return
        end if

        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, &
                "simplify: assumptions belong to a different arena")
            return
        end if
        if (use_default_engine(expression, assumptions)) then
            result = default_engine%simplify(expression)
            return
        end if
        if (present(assumptions)) then
            engine = make_native_engine(expression%a, assumptions)
        else
            engine = make_native_engine(expression%a)
        end if
        result = engine%simplify(expression)
    end function simplify

    !> Refine an expression under an explicit assumption context. The native
    !> simplifier owns the guarded rewrite rules; refine is the named facade
    !> entry point for callers who are supplying domain facts.
    function refine(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        if (present(assumptions)) then
            result = simplify(expression, assumptions)
        else
            result = simplify(expression)
        end if
    end function refine

    !> Count operation occurrences using the same tree semantics as SymPy's
    !> count_ops. This is structural and does not simplify the expression.
    function operation_count(expression) result(n)
        type(expr_t), intent(in) :: expression
        integer                  :: n
        n = expression%operation_count()
    end function operation_count

    !> Collect the distinct free symbol names reachable from an expression.
    !> Caller-owned output avoids an allocatable function-result temporary. The
    !> traversal is owned by fortsym_eval; this facade only exposes the concise
    !> native spelling.
    subroutine free_symbols(expression, names)
        type(expr_t), intent(in) :: expression
        type(str_t), allocatable, intent(out) :: names(:)
        call collect_free_symbols(expression, names)
    end subroutine free_symbols

    !> Expand an expression with the native engine in its owning arena.
    function expand(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "expand: invalid expression")
            return
        end if

        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, &
                "expand: assumptions belong to a different arena")
            return
        end if
        if (use_default_engine(expression, assumptions)) then
            result = default_engine%expand(expression)
            return
        end if
        if (present(assumptions)) then
            engine = make_native_engine(expression%a, assumptions)
        else
            engine = make_native_engine(expression%a)
        end if
        result = engine%expand(expression)
    end function expand

    !> Factor an expression with the native engine in its owning arena.
    function factor(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "factor: invalid expression")
            return
        end if

        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, &
                "factor: assumptions belong to a different arena")
            return
        end if
        if (use_default_engine(expression, assumptions)) then
            result = default_engine%factor(expression)
            return
        end if
        if (present(assumptions)) then
            engine = make_native_engine(expression%a, assumptions)
        else
            engine = make_native_engine(expression%a)
        end if
        result = engine%factor(expression)
    end function factor

    !> Return the bounded Taylor polynomial through the requested highest
    !> degree. The result has no order term; unsupported singular or opaque
    !> derivative cases are reported through the common engine result.
    function series(expression, variable, point, order) result(result)
        type(expr_t), intent(in) :: expression, variable, point
        integer, intent(in) :: order
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression) .or. .not. is_valid(variable) .or. &
            .not. is_valid(point)) then
            call report_failure(result, "series: invalid expression")
            return
        end if
        if (.not. same_arena(expression, variable) .or. &
            .not. same_arena(expression, point)) then
            call report_failure(result, "series: expressions belong to different arenas")
            return
        end if
        call calculate_series(expression%a, expression, variable, point, order, &
            result%value, ok, why)
        if (.not. ok) then
            call report_failure(result, why)
            return
        end if
        result%ok = .true.
    end function series

    !> Return the exact Taylor coefficient of (variable-point)**order.
    function series_coeff(expression, variable, point, order) result(result)
        type(expr_t), intent(in) :: expression, variable, point
        integer, intent(in) :: order
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why

        if (.not. is_valid(expression) .or. .not. is_valid(variable) .or. &
            .not. is_valid(point)) then
            call report_failure(result, "series_coeff: invalid expression")
            return
        end if
        if (.not. same_arena(expression, variable) .or. &
            .not. same_arena(expression, point)) then
            call report_failure(result, &
                "series_coeff: expressions belong to different arenas")
            return
        end if
        call calculate_series_coeff(expression%a, expression, variable, point, &
            order, result%value, ok, why)
        if (.not. ok) then
            call report_failure(result, why)
            return
        end if
        result%ok = .true.
    end function series_coeff

    !> Solve one equation for one symbol. `roots(1:root_count)` contains the
    !> distinct verified roots; the allocated tail, when present, is internal
    !> solver storage and must not be read. A bare expression is treated as a
    !> residual; an Equal(lhs, rhs) relation becomes lhs-rhs.
    subroutine solve(expression, variable, roots, root_count, ok, why)
        type(expr_t), intent(in) :: expression, variable
        type(expr_t), allocatable, intent(out) :: roots(:)
        integer, intent(out) :: root_count
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression) .or. .not. is_valid(variable)) then
            allocate (roots(0))
            root_count = 0
            ok = .false.
            why = "solve: invalid expression"
            return
        end if
        if (.not. same_arena(expression, variable)) then
            allocate (roots(0))
            root_count = 0
            ok = .false.
            why = "solve: expressions belong to different arenas"
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_solve(expression%a, default_engine, expression, &
                variable, roots, root_count, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_solve(expression%a, engine, expression, variable, &
                roots, root_count, ok, why)
        end if
    end subroutine solve

    !> Solve one square exact linear system with one right-hand side.
    !> `values` contains the verified solution in variable order. This
    !> facade intentionally exposes only the invertible rational fragment;
    !> symbolic coefficients, singular systems, and non-square systems are
    !> reported through `ok` and `why`.
    subroutine linsolve(matrix, right_hand_side, values, ok, why)
        type(expr_t), intent(in) :: matrix(:, :), right_hand_side(:)
        type(expr_t), allocatable, intent(out) :: values(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why
        type(native_engine_t) :: engine
        if (size(matrix, 1) < 1) then
            allocate(values(0))
            ok = .false.
            why = "linsolve requires a nonempty matrix"
            return
        end if

        if (use_default_engine(matrix(1, 1))) then
            call calculate_linsolve( &
                default_engine, matrix, right_hand_side, values, ok, why)
        else
            engine = make_native_engine(matrix(1, 1)%a)
            call calculate_linsolve( &
                engine, matrix, right_hand_side, values, ok, why)
        end if
    end subroutine linsolve

    !> Return the exact determinant of a dense matrix represented as nested
    !> `List` expressions. The matrix owner rejects ragged, empty, and
    !> non-square forms explicitly.
    function det(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "det: invalid expression")
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_matrix_det( &
                expression%a, default_engine, expression, result%value, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_matrix_det( &
                expression%a, engine, expression, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function det

    !> Return the exact determinant after deleting one one-based row and
    !> column. The native facade uses Fortran indexing; C and SymPy adapters
    !> translate their zero-based indices at their boundaries.
    function minor(expression, row, column) result(result)
        type(expr_t), intent(in) :: expression
        integer, intent(in) :: row, column
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "minor: invalid expression")
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_matrix_minor( &
                expression%a, default_engine, expression, row, column, &
                result%value, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_matrix_minor( &
                expression%a, engine, expression, row, column, result%value, &
                ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function minor

    !> Return the exact rank of a dense matrix represented as nested `List`
    !> expressions. The native RREF owner decides literal exact pivots and
    !> refuses malformed or over-bounded inputs.
    function rank(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "rank: invalid expression")
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_matrix_rank( &
                expression%a, default_engine, expression, result%value, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_matrix_rank( &
                expression%a, engine, expression, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function rank

    !> Return the exact inverse of a dense matrix represented as nested `List`
    !> expressions. Singular matrices and malformed forms are refused.
    function inv(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "inv: invalid expression")
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_matrix_inverse( &
                expression%a, default_engine, expression, result%value, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_matrix_inverse( &
                expression%a, engine, expression, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function inv

    !> Transpose a dense matrix represented as nested `List` expressions.
    function matrix_transpose(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why

        if (.not. is_valid(expression)) then
            call report_failure(result, "matrix_transpose: invalid expression")
            return
        end if
        call calculate_matrix_transpose( &
            expression%a, expression, result%value, ok, why)
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_transpose

    !> Add two dense matrices with equal shape.
    function matrix_add(left, right) result(result)
        type(expr_t), intent(in) :: left, right
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(left) .or. .not. is_valid(right)) then
            call report_failure(result, "matrix_add: invalid expression")
            return
        end if
        if (.not. same_arena(left, right)) then
            call report_failure(result, &
                "matrix_add: expressions belong to different arenas")
            return
        end if
        if (use_default_engine(left)) then
            call calculate_matrix_add( &
                left%a, default_engine, left, right, result%value, ok, why)
        else
            engine = make_native_engine(left%a)
            call calculate_matrix_add( &
                left%a, engine, left, right, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_add

    !> Subtract two dense matrices with equal shape.
    function matrix_subtract(left, right) result(result)
        type(expr_t), intent(in) :: left, right
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(left) .or. .not. is_valid(right)) then
            call report_failure(result, "matrix_subtract: invalid expression")
            return
        end if
        if (.not. same_arena(left, right)) then
            call report_failure(result, &
                "matrix_subtract: expressions belong to different arenas")
            return
        end if
        if (use_default_engine(left)) then
            call calculate_matrix_add( &
                left%a, default_engine, left, right, result%value, ok, why, .true.)
        else
            engine = make_native_engine(left%a)
            call calculate_matrix_add( &
                left%a, engine, left, right, result%value, ok, why, .true.)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_subtract

    !> Negate a dense matrix.
    function matrix_negate(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "matrix_negate: invalid expression")
            return
        end if
        if (use_default_engine(expression)) then
            call calculate_matrix_negate( &
                expression%a, default_engine, expression, result%value, ok, why)
        else
            engine = make_native_engine(expression%a)
            call calculate_matrix_negate( &
                expression%a, engine, expression, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_negate

    !> Divide a dense matrix by a scalar expression.
    function matrix_divide(matrix, scalar) result(result)
        type(expr_t), intent(in) :: matrix, scalar
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(matrix) .or. .not. is_valid(scalar)) then
            call report_failure(result, "matrix_divide: invalid expression")
            return
        end if
        if (.not. same_arena(matrix, scalar)) then
            call report_failure(result, &
                "matrix_divide: expressions belong to different arenas")
            return
        end if
        if (use_default_engine(matrix)) then
            call calculate_matrix_divide( &
                matrix%a, default_engine, matrix, scalar, result%value, ok, why)
        else
            engine = make_native_engine(matrix%a)
            call calculate_matrix_divide( &
                matrix%a, engine, matrix, scalar, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_divide

    !> Return a bounded exact basis for the right null space of a dense matrix.
    function nullspace(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why

        if (.not. is_valid(expression)) then
            call report_failure(result, "nullspace: invalid expression")
            return
        end if
        call calculate_matrix_null_space( &
            expression%a, expression, result%value, ok, why)
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function nullspace

    !> Return a bounded exact reduced matrix and zero-based pivot columns.
    function rref(expression) result(result)
        type(expr_t), intent(in) :: expression
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why

        if (.not. is_valid(expression)) then
            call report_failure(result, "rref: invalid expression")
            return
        end if
        call calculate_matrix_rref( &
            expression%a, expression, result%value, ok, why)
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function rref

    !> Multiply dense matrices or scale a dense matrix by a scalar.
    function matrix_multiply(left, right) result(result)
        type(expr_t), intent(in) :: left, right
        type(engine_result_t) :: result
        logical :: ok
        character(:), allocatable :: why
        type(native_engine_t) :: engine

        if (.not. is_valid(left) .or. .not. is_valid(right)) then
            call report_failure(result, "matrix_multiply: invalid expression")
            return
        end if
        if (.not. same_arena(left, right)) then
            call report_failure(result, &
                "matrix_multiply: expressions belong to different arenas")
            return
        end if
        if (use_default_engine(left)) then
            call calculate_matrix_multiply( &
                left%a, default_engine, left, right, result%value, ok, why)
        else
            engine = make_native_engine(left%a)
            call calculate_matrix_multiply( &
                left%a, engine, left, right, result%value, ok, why)
        end if
        if (.not. ok) then
            call report_failure(result, why)
        else
            result%ok = .true.
        end if
    end function matrix_multiply

    !> Return the native three-valued zero verdict for an expression.
    !> VERDICT_TRUE means proved zero, VERDICT_FALSE means proved nonzero, and
    !> VERDICT_UNKNOWN means the native engine declined to decide.
    function zero_test(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result
        type(native_engine_t) :: engine

        if (.not. is_valid(expression)) then
            call report_failure(result, "zero_test: invalid expression")
            return
        end if
        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, &
                "zero_test: assumptions belong to a different arena")
            return
        end if
        if (use_default_engine(expression, assumptions)) then
            result = default_engine%zero_test(expression)
            return
        end if
        if (present(assumptions)) then
            engine = make_native_engine(expression%a, assumptions)
        else
            engine = make_native_engine(expression%a)
        end if
        result = engine%zero_test(expression)
    end function zero_test

    !> Apply one supported complex-domain operation through the shared
    !> complexdom owner, normalizing branch-aware results.
    function complex_operation(expression, assumptions, operation) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        integer, intent(in) :: operation
        type(engine_result_t) :: result
        type(assumption_context_t), target :: local_facts
        type(assumption_context_t), pointer :: facts
        type(native_engine_t) :: engine
        type(expr_t) :: value
        logical :: ok
        character(:), allocatable :: why

        if (.not. is_valid(expression)) then
            call report_failure(result, "complex operation: invalid expression")
            return
        end if
        if (.not. context_matches(expression, assumptions)) then
            call report_failure(result, &
                "complex operation: assumptions belong to a different arena")
            return
        end if

        if (present(assumptions)) then
            facts => assumptions
        else
            local_facts = make_assumption_context(expression%a)
            facts => local_facts
        end if

        select case (operation)
        case (1)
            call complex_re_part(expression, facts, value, ok, why)
        case (2)
            call complex_im_part(expression, facts, value, ok, why)
        case (3)
            call complex_conjugate(expression, facts, value, ok, why)
        case (4)
            call complex_arg_of(expression, facts, value, ok, why)
        case (5)
            call complex_abs_of(expression, facts, value, ok, why)
        case (6)
            call complex_expand_expr(expression, facts, value, ok, why)
        case default
            call report_failure(result, "complex operation: invalid operation")
            return
        end select
        if (.not. ok) then
            call report_failure(result, "complex operation refused: "//why)
            return
        end if

        ! The branch-aware results need the native simplifier for canonical
        ! principal-argument and modulus forms.
        if (operation == 4 .or. operation == 5 .or. operation == 6) then
            engine = make_native_engine(expression%a, facts)
            result = engine%simplify(value)
        else
            result%ok = .true.
            result%value = value
            result%verdict = VERDICT_UNKNOWN
            result%message = str("")
        end if
    end function complex_operation

    !> Return the real part under the supported complex-domain rules.
    function re_part(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 1)
    end function re_part

    !> Return the imaginary part under the supported complex-domain rules.
    function im_part(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 2)
    end function im_part

    !> Return the structural complex conjugate under the supported rules.
    function conjugate(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 3)
    end function conjugate

    !> Return the principal argument under the supported branch rules.
    function arg_of(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 4)
    end function arg_of

    !> Return the modulus under the supported complex-domain rules.
    function abs_of(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 5)
    end function abs_of

    !> Return the rectangular complex expansion under the supported rules.
    function complex_expand(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 6)
    end function complex_expand

    !> Assigning text creates one symbol in the default arena. Text is never
    !> parsed as an expression.
    subroutine write_expr(e, unit, iotype, v_list, iostat, iomsg)
        class(expr_t), intent(in) :: e
        integer, intent(in) :: unit
        character(*), intent(in) :: iotype
        integer, intent(in) :: v_list(:)
        integer, intent(out) :: iostat
        character(*), intent(inout) :: iomsg

        write (unit, '(a)', iostat=iostat, iomsg=iomsg) chars(print_expr(e))
    end subroutine write_expr

    subroutine assign_character(lhs, rhs)
        type(expr_t), intent(out) :: lhs
        character(*), intent(in)   :: rhs
        lhs = sym(current_arena(), trim(rhs))
    end subroutine assign_character

    subroutine report_failure(result, message)
        type(engine_result_t), intent(out) :: result
        character(*), intent(in) :: message

        result%ok = .false.
        result%value = expr_t()
        result%verdict = VERDICT_UNKNOWN
        result%message = str(message)
    end subroutine report_failure

    logical function context_matches(expression, assumptions) result(matches)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, intent(in) :: assumptions

        matches = .true.
        if (.not. present(assumptions)) return
        matches = associated(assumptions%home)
        if (matches) matches = associated(assumptions%home, expression%a)
    end function context_matches

    logical function use_default_engine(expression, assumptions) result(use_it)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, intent(in) :: assumptions

        use_it = .false.
        if (present(assumptions)) return
        if (.not. associated(expression%a, current_arena())) return
        if (.not. associated(engine_arena, expression%a) .or. &
            engine_generation /= expression%a%generation_value()) then
            default_engine = make_native_engine(expression%a)
            engine_arena => expression%a
            engine_generation = expression%a%generation_value()
        end if
        use_it = .true.
    end function use_default_engine

    !> Read up to eight whitespace- or comma-separated symbol names into scalar
    !> outputs. A missing output or an extra name sets ok=.false.; every output
    !> remains a valid symbol only when a corresponding name was present.
    subroutine symbols(names, first, second, third, fourth, fifth, sixth, &
            seventh, eighth, ok)
        character(*), intent(in) :: names
        type(expr_t), intent(out) :: first
        type(expr_t), intent(out), optional :: second, third, fourth, fifth
        type(expr_t), intent(out), optional :: sixth, seventh, eighth
        logical, intent(out), optional :: ok
        integer :: position
        logical :: good

        first = expr_t()
        if (present(second)) second = expr_t()
        if (present(third)) third = expr_t()
        if (present(fourth)) fourth = expr_t()
        if (present(fifth)) fifth = expr_t()
        if (present(sixth)) sixth = expr_t()
        if (present(seventh)) seventh = expr_t()
        if (present(eighth)) eighth = expr_t()

        position = 1
        good = .true.
        call read_symbol(names, position, first, good)
        if (present(second)) call read_symbol(names, position, second, good)
        if (present(third)) call read_symbol(names, position, third, good)
        if (present(fourth)) call read_symbol(names, position, fourth, good)
        if (present(fifth)) call read_symbol(names, position, fifth, good)
        if (present(sixth)) call read_symbol(names, position, sixth, good)
        if (present(seventh)) call read_symbol(names, position, seventh, good)
        if (present(eighth)) call read_symbol(names, position, eighth, good)
        call skip_separators(names, position)
        if (position <= len_trim(names)) good = .false.
        if (present(ok)) ok = good
    end subroutine symbols

    subroutine read_symbol(names, position, target, good)
        character(*), intent(in) :: names
        integer, intent(inout) :: position
        type(expr_t), intent(inout) :: target
        logical, intent(inout) :: good
        integer :: start, finish

        call skip_separators(names, position)
        if (position > len_trim(names)) then
            good = .false.
            return
        end if
        start = position
        do while (position <= len_trim(names))
            if (is_separator(names(position:position))) exit
            position = position + 1
        end do
        finish = position - 1
        target = sym(current_arena(), names(start:finish))
    end subroutine read_symbol

    subroutine skip_separators(names, position)
        character(*), intent(in) :: names
        integer, intent(inout) :: position
        do while (position <= len_trim(names))
            if (.not. is_separator(names(position:position))) return
            position = position + 1
        end do
    end subroutine skip_separators

    pure logical function is_separator(character)
        character, intent(in) :: character
        is_separator = character == ' ' .or. character == ',' .or. &
            iachar(character) == 9
    end function is_separator

end module fortsym
