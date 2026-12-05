module fortsym
    ! The short public Fortran surface. Explicit arenas and the lower-level
    ! modules remain available for callers that need independent state.
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use fortsym_arena, only: arena_t, node_kind_name, &
        NK_INT, NK_RAT, NK_REAL, NK_SYM, NK_CONST, NK_ADD, NK_MUL, NK_POW, &
        NK_FUNC, NK_BIG_INT, NK_BIG_RAT, NK_BIG_REAL, NK_ALGEBRAIC
    use fortsym_string, only: str_t, str, chars, itoa, indexed, words
    use fortsym_context, only: context_t, current_arena
    use fortsym_expr, only: expr_t, sym, num, rat, exact, real_expr, &
        real_text_expr, algebraic_expr, const, func, func_in, partial, pi_expr, e_expr, &
        i_expr, oo_expr, zoo_expr, nan_expr, sin, cos, tan, asin, acos, atan, atan2, sinh, cosh, &
        tanh, asinh, acosh, atanh, exp, log, sqrt, abs, erf, erfc, erfi, lambertw, &
        riemann_zeta, polylog, sine_integral, cosine_integral, exponential_integral, &
        logarithmic_integral, gamma, besselj, besseli, besselk, legendrep, legendreq, &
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
    use fortsym_polysystem, only: solve_polynomial_system
    use fortsym_rsolve, only: rsolve_linear
    use fortsym_inequality, only: solve_univariate_inequality
    use fortsym_trigsimp, only: trigsimp_expr
    use fortsym_logsimp, only: expand_log_expr, logcombine_expr
    use fortsym_matrix_adapter, only: calculate_matrix_det, calculate_matrix_rank, &
        calculate_matrix_inverse, calculate_matrix_null_space, calculate_matrix_rref, &
        calculate_matrix_multiply, calculate_matrix_minor
    use fortsym_complexdom, only: complex_re_part => re_part, &
        complex_im_part => im_part, complex_conjugate => conjugate, &
        complex_arg_of => arg_of, complex_abs_of => abs_of, &
        complex_expand_expr => complex_expand
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, kernel, KERNEL_SUBROUTINE
    use fortsym_print, only: print_expr, print_expr_latex
    use fortsym_pretty, only: pretty_text
    use fortsym_integrate_adapter, only: verified_antiderivative
    use fortsym_defint, only: definite_integral
    use fortsym_limits, only: limit_value_t, limit_point_t, finite_point, &
        plus_infinity, minus_infinity, limit_of, LIMIT_FINITE, LIMIT_PLUS_INF, &
        FROM_BELOW, TWO_SIDED, FROM_ABOVE
    use fortsym_sums, only: sum_closed_form, product_closed_form
    use fortsym_limit_rules, only: limit_by_rules
    use fortsym_eigen, only: matrix_nullspace, matrix_charpoly, matrix_eigenvalues, &
        matrix_eigenvectors, matrix_diagonalize, matrix_jordan, matrix_lu, matrix_qr, &
        matrix_cholesky
    use fortsym_gruntz, only: generalized_series
    use fortsym_infinite_sums, only: infinite_sum
    use fortsym_dsolve, only: dsolve_equation
    use fortsym_poly, only: poly_together, poly_cancel, poly_apart, poly_collect
    use fortsym_backend, only: BACKEND_PROTOCOL_VERSION, EXPRESSION_SCHEMA, &
        BACKEND_PROVED, BACKEND_DISPROVED, BACKEND_UNKNOWN, &
        backend_evidence_t, backend_result_t, backend_status_name, &
        serialize_expression, deserialize_expression, assess_identity, &
        assess_equivalence, evidence_json, emit_backend_kernel
    use fortsym_ode, only: solve_ode
    use fortsym_chart, only: chart_dim => DIM, chart_t, coords, chart_create, chart_create_on_patch, &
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
    public :: str_t, str, chars, itoa, indexed, words
    public :: context_t, current_arena
    public :: subs, diff, integrate, limit, summation, product, simplify, trigsimp, refine, &
        expand_log, logcombine, &
        expand, factor, cancel, apart, together, collect, &
        series, series_coeff, solve, solve_system, rsolve, solve_inequality, linsolve, &
        det, minor, rank, inv, &
        nullspace, rref, matmul, evalf, latex, pretty, pprint, operation_count, free_symbols, &
        charpoly, eigenvals, eigenvects, diagonalize, jordan_form, lu, qr, cholesky, &
        dsolve, factorial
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
    public :: chart_dim, chart_t, coords, make_chart, chart_create, chart_create_on_patch, chart_valid, &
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
        asinh, acosh, atanh, exp, log, sqrt, abs, erf, erfc, erfi, lambertw, &
        riemann_zeta, polylog, sine_integral, cosine_integral, exponential_integral, &
        logarithmic_integral, gamma, &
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

    !> `subs(f, x, a)` replaces one expression, `subs(f, [x, y], [a, b])`
    !> several at once.
    interface subs
        module procedure subs_one, subs_list
    end interface subs

    !> `diff(f, x)` and the `n`-th derivative `diff(f, x, n)`.
    interface diff
        module procedure diff_once, diff_order
    end interface diff

    !> The antiderivative `integrate(f, x)` and the definite integral
    !> `integrate(f, x, a, b)`.
    interface integrate
        module procedure integrate_indefinite, integrate_definite
    end interface integrate

    !> The matrix product of two arrays of expressions. Numeric arrays keep
    !> the intrinsic matmul.
    interface matmul
        module procedure matmul_expr
    end interface matmul

    !> `product(f, k, a, b)`, the product of f over k = a, ..., b. Arrays keep
    !> the intrinsic product.
    interface product
        module procedure product_expr
    end interface product

    !> `print *, f` and `write (unit, *) f` print the expression.
    interface write(formatted)
        module procedure write_expr
    end interface write(formatted)

contains

    !> Default-state chart constructor: `c = make_chart(u, position)`.
    function chart_default(u, position) result(c)
        type(expr_t), intent(in) :: u(chart_dim), position(chart_dim)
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
    function subs_result(expression, old, new) result(result)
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
    end function subs_result

    !> Replace all old expressions simultaneously. Replacement expressions are
    !> not revisited, so swaps and coupled replacements do not cascade.
    function subs_many_result(expression, old, new) result(result)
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
    end function subs_many_result

    !> Differentiate and simplify through the native engine in the expression's
    !> arena. The low-level fortsym_diff module remains available when callers
    !> specifically need the unsimplified derivative DAG.
    function diff_result(expression, variable, assumptions) result(result)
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
    end function diff_result

    !> Simplify an expression with the native engine in its owning arena.
    function simplify_result(expression, assumptions) result(result)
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
    end function simplify_result

    !> Refine an expression under an explicit assumption context. The native
    !> simplifier owns the guarded rewrite rules; refine is the named facade
    !> entry point for callers who are supplying domain facts.
    function refine_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        if (present(assumptions)) then
            result = simplify_result(expression, assumptions)
        else
            result = simplify_result(expression)
        end if
    end function refine_result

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
    function expand_result(expression, assumptions) result(result)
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
    end function expand_result

    !> Factor an expression with the native engine in its owning arena.
    function factor_result(expression, assumptions) result(result)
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
    end function factor_result

    !> Return the bounded Taylor polynomial through the requested highest
    !> degree. The result has no order term; unsupported singular or opaque
    !> derivative cases are reported through the common engine result.
    function series_result(expression, variable, point, order) result(result)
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
    end function series_result

    !> Return the exact Taylor coefficient of (variable-point)**order.
    function series_coeff_result(expression, variable, point, order) result(result)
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
    end function series_coeff_result

    !> Solve one equation for one symbol. `roots(1:root_count)` contains the
    !> distinct verified roots; the allocated tail, when present, is internal
    !> solver storage and must not be read. A bare expression is treated as a
    !> residual; an Equal(lhs, rhs) relation becomes lhs-rhs.
    subroutine solve_roots(expression, variable, roots, root_count, ok, why)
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
    end subroutine solve_roots

    !> Solve one square exact linear system with one right-hand side.
    !> `values` contains the verified solution in variable order. This
    !> facade intentionally exposes only the invertible rational fragment;
    !> symbolic coefficients, singular systems, and non-square systems are
    !> reported through `ok` and `why`.
    subroutine linsolve_roots(matrix, right_hand_side, values, ok, why)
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
    end subroutine linsolve_roots

    !> Return the exact determinant of a dense matrix represented as nested
    !> `List` expressions. The matrix owner rejects ragged, empty, and
    !> non-square forms explicitly.
    function det_result(expression) result(result)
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
    end function det_result

    !> Return the exact determinant after deleting one one-based row and
    !> column. The native facade uses Fortran indexing; C and SymPy adapters
    !> translate their zero-based indices at their boundaries.
    function minor_result(expression, row, column) result(result)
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
    end function minor_result

    !> Return the exact rank of a dense matrix represented as nested `List`
    !> expressions. The native RREF owner decides literal exact pivots and
    !> refuses malformed or over-bounded inputs.
    function rank_result(expression) result(result)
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
    end function rank_result

    !> Return the exact inverse of a dense matrix represented as nested `List`
    !> expressions. Singular matrices and malformed forms are refused.
    function inv_result(expression) result(result)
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
    end function inv_result

    !> Return a bounded exact basis for the right null space of a dense matrix.
    function nullspace_result(expression) result(result)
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
    end function nullspace_result

    !> Return a bounded exact reduced matrix and zero-based pivot columns.
    function rref_result(expression) result(result)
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
    end function rref_result

    !> Multiply dense matrices or scale a dense matrix by a scalar.
    function matrix_multiply_result(left, right) result(result)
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
    end function matrix_multiply_result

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
    function re_part_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 1)
    end function re_part_result

    !> Return the imaginary part under the supported complex-domain rules.
    function im_part_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 2)
    end function im_part_result

    !> Return the structural complex conjugate under the supported rules.
    function conjugate_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 3)
    end function conjugate_result

    !> Return the principal argument under the supported branch rules.
    function arg_of_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 4)
    end function arg_of_result

    !> Return the modulus under the supported complex-domain rules.
    function abs_of_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 5)
    end function abs_of_result

    !> Return the rectangular complex expansion under the supported rules.
    function complex_expand_result(expression, assumptions) result(result)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        type(engine_result_t) :: result

        result = complex_operation(expression, assumptions, 6)
    end function complex_expand_result

    !> Assigning text creates one symbol in the default arena. Text is never
    !> parsed as an expression.
    ! ------------------------------------------------ expression-valued API --
    !
    ! Each function returns the resulting expression. When the operation
    ! fails, it stops with the reason, unless the caller passes `ok`, which is
    ! then false, and `message`, which then holds the reason. `condition`
    ! receives a validity condition, for example that a cancelled denominator
    ! is nonzero, and is empty when there is none.

    function value_of(operation, result, ok, message, condition) result(value)
        character(*), intent(in) :: operation
        type(engine_result_t), intent(in) :: result
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message, condition
        type(expr_t) :: value

        if (present(condition)) then
            condition = ""
            if (result%conditional) condition = chars(result%condition)
        end if
        value = checked(operation, result%value, result%ok, chars(result%message), &
            ok, message)
    end function value_of

    function checked(operation, value, good, why, ok, message) result(checked_value)
        character(*), intent(in) :: operation, why
        type(expr_t), intent(in) :: value
        logical, intent(in) :: good
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: checked_value

        if (present(ok)) ok = good
        if (present(message)) message = ""
        if (good) then
            checked_value = value
            return
        end if
        if (.not. present(ok)) error stop operation // ": " // why
        if (present(message)) message = why
        checked_value = expr_t()
    end function checked

    function subs_one(expression, old, new, ok, message) result(value)
        type(expr_t), intent(in) :: expression, old, new
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("subs", subs_result(expression, old, new), ok, message)
    end function subs_one

    function subs_list(expression, old, new, ok, message) result(value)
        type(expr_t), intent(in) :: expression, old(:), new(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("subs", subs_many_result(expression, old, new), ok, message)
    end function subs_list

    function diff_once(expression, variable, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression, variable
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("diff", diff_result(expression, variable, assumptions), &
            ok, message)
    end function diff_once

    function diff_order(expression, variable, order, assumptions, ok, message) &
            result(value)
        type(expr_t), intent(in) :: expression, variable
        integer, intent(in) :: order
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        type(engine_result_t) :: step
        integer :: k

        if (order < 0) error stop "diff: negative order"
        value = expression
        do k = 1, order
            step = diff_result(value, variable, assumptions)
            value = value_of("diff", step, ok, message)
            if (.not. step%ok) return
        end do
        if (present(ok)) ok = .true.
        if (present(message)) message = ""
    end function diff_order

    function integrate_indefinite(expression, variable, ok, message) result(value)
        type(expr_t), intent(in) :: expression, variable
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        type(expr_t) :: antiderivative
        logical :: good
        character(:), allocatable :: why

        call require_pair("integrate", expression, variable)
        call verified_antiderivative(expression%a, expression, variable, &
            antiderivative, good, why)
        value = checked("integrate", antiderivative, good, reason(why), ok, message)
    end function integrate_indefinite

    function integrate_definite(expression, variable, lower, upper, ok, message) &
            result(value)
        type(expr_t), intent(in) :: expression, variable, lower, upper
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        type(expr_t) :: integral
        logical :: good
        character(:), allocatable :: why

        call require_pair("integrate", expression, variable)
        call require_pair("integrate", expression, lower)
        call require_pair("integrate", expression, upper)
        call definite_integral(expression%a, expression, variable, lower, upper, &
            integral, good, why)
        value = checked("integrate", integral, good, reason(why), ok, message)
    end function integrate_definite

    !> The limit of `expression` as `variable` approaches `point`, which may
    !> be `oo_expr()` or `-oo_expr()`. `dir` is "+" from above, "-" from below
    !> and "+-" from both sides, the default. An infinite limit is returned as
    !> `oo_expr()` or `-oo_expr()`.
    function limit(expression, variable, point, dir, ok, message) result(value)
        type(expr_t), intent(in) :: expression, variable, point
        character(*), intent(in), optional :: dir
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        type(limit_point_t) :: target_point
        type(limit_value_t) :: found
        type(expr_t) :: infinity
        integer :: direction
        logical :: good
        character(:), allocatable :: why

        call require_pair("limit", expression, variable)
        call require_pair("limit", expression, point)
        direction = TWO_SIDED
        if (present(dir)) then
            select case (dir)
            case ("+")
                direction = FROM_ABOVE
            case ("-")
                direction = FROM_BELOW
            case ("+-")
                direction = TWO_SIDED
            case default
                error stop "limit: dir must be ""+"", ""-"" or ""+-"""
            end select
        end if
        infinity = oo_expr(expression%a)
        if (point == infinity) then
            target_point = plus_infinity()
        else if (point == -infinity) then
            target_point = minus_infinity()
        else
            target_point = finite_point(point)
        end if
        found = limit_by_rules(expression%a, expression, variable, target_point, &
            direction, good, why)
        select case (found%kind)
        case (LIMIT_FINITE)
            value = found%value
        case (LIMIT_PLUS_INF)
            value = infinity
        case default
            value = -infinity
        end select
        value = checked("limit", value, good, reason(why), ok, message)
    end function limit

    !> The sum of `expression` over `index` = `lower`, ..., `upper` in closed form.
    !> An upper bound `oo_expr()` gives the infinite series: geometric,
    !> exponential and rational terms are summed, and a divergent series gives
    !> `oo_expr()` or `-oo_expr()`.
    function summation(expression, index, lower, upper, ok, message) result(value)
        type(expr_t), intent(in) :: expression, index, lower, upper
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_pair("summation", expression, index)
        if (upper == oo_expr(expression%a)) then
            value = infinite_sum(expression%a, expression, index, lower, good, why)
        else
            value = sum_closed_form(expression%a, expression, index, lower, upper, &
                good, why)
        end if
        value = checked("summation", value, good, reason(why), ok, message)
    end function summation

    function product_expr(expression, index, lower, upper, ok, message) result(value)
        type(expr_t), intent(in) :: expression, index, lower, upper
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_pair("product", expression, index)
        value = product_closed_form(expression%a, expression, index, lower, upper, &
            good, why)
        value = checked("product", value, good, reason(why), ok, message)
    end function product_expr

    !> The native simplification: like terms collected, rational functions
    !> cancelled, trigonometric squares and gamma ratios reduced. With
    !> assumptions, facts about the symbols refine the result; condition
    !> names a requirement the result depends on.
    function simplify(expression, assumptions, ok, message, condition) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message, condition
        type(expr_t) :: value

        value = value_of("simplify", simplify_result(expression, assumptions), ok, &
            message, condition)
    end function simplify

    !> expression rewritten with the facts in assumptions, such as
    !> abs(x*y) = x*y and sqrt(x**2) = x for positive x and y.
    function refine(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("refine", refine_result(expression, assumptions), ok, message)
    end function refine

    function expand(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("expand", expand_result(expression, assumptions), ok, message)
    end function expand

    function factor(expression, assumptions, ok, message, condition) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message, condition
        type(expr_t) :: value

        value = value_of("factor", factor_result(expression, assumptions), ok, &
            message, condition)
    end function factor

    !> The rational function as one quotient of polynomials without common
    !> factors.
    function cancel(expression, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_valid("cancel", expression)
        call poly_cancel(expression%a, expression, value, good, why)
        value = checked("cancel", value, good, reason(why), ok, message)
    end function cancel

    !> Partial fractions of a rational function in `variable`, or in its only
    !> symbol when `variable` is absent.
    function apart(expression, variable, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(expr_t), intent(in), optional :: variable
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_valid("apart", expression)
        if (present(variable)) then
            call require_pair("apart", expression, variable)
            call poly_apart(expression%a, expression, variable, .true., value, good, why)
        else
            call poly_apart(expression%a, expression, expression, .false., value, &
                good, why)
        end if
        value = checked("apart", value, good, reason(why), ok, message)
    end function apart

    !> A sum of fractions as one fraction over a common denominator.
    function together(expression, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_valid("together", expression)
        call poly_together(expression%a, expression, value, good, why)
        value = checked("together", value, good, reason(why), ok, message)
    end function together

    !> The terms of `expression` grouped by powers of `variable`.
    function collect(expression, variable, ok, message) result(value)
        type(expr_t), intent(in) :: expression, variable
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value
        logical :: good
        character(:), allocatable :: why

        call require_pair("collect", expression, variable)
        call poly_collect(expression%a, expression, variable, value, good, why)
        value = checked("collect", value, good, reason(why), ok, message)
    end function collect

    function series(expression, variable, point, order, ok, message) result(value)
        type(expr_t), intent(in) :: expression, variable, point
        integer, intent(in) :: order
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        type(engine_result_t) :: taylor
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        taylor = series_result(expression, variable, point, order)
        if (.not. taylor%ok .and. is_valid(expression)) then
            ! Poles, fractional powers and logarithms: the generalised
            ! expansion of Gruntz's algorithm.
            engine = make_native_engine(expression%a)
            value = generalized_series(engine, expression, variable, point, order, &
                good, why)
            if (good) then
                taylor%ok = .true.
                taylor%value = value
            else
                taylor%message = str(chars(taylor%message)//"; generalised series: "//why)
            end if
        end if
        value = value_of("series", taylor, ok, message)
    end function series

    function series_coeff(expression, variable, point, order, ok, message) &
            result(value)
        type(expr_t), intent(in) :: expression, variable, point
        integer, intent(in) :: order
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("series_coeff", &
            series_coeff_result(expression, variable, point, order), ok, message)
    end function series_coeff

    !> The distinct verified roots of `equation` in `variable`. A bare
    !> expression is a residual, `equal(lhs, rhs)` is lhs - rhs.
    !> All solutions of a system of polynomial equations in the variables, as
    !> solutions(s, j) = value of variables(j) in solution s, from a
    !> lexicographic Groebner basis. Systems with infinitely many solutions
    !> and equations that are not polynomial in the variables are refused.
    function solve_system(equations, variables, ok, message) result(solutions)
        type(expr_t), intent(in) :: equations(:), variables(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: solutions(:, :)
        logical :: good
        character(:), allocatable :: why
        integer :: i

        do i = 1, size(equations)
            call require_pair("solve_system", equations(i), variables(1))
        end do
        call solve_polynomial_system(equations, variables, solutions, good, why)
        call settle("solve_system", good, why, ok, message)
        if (.not. good) then
            if (allocated(solutions)) deallocate (solutions)
            allocate (solutions(0, size(variables)))
        end if
    end function solve_system

    !> a(n) for a linear recurrence with constant coefficients in the
    !> applications name(n + s), such as func("a", [n + 2]) - func("a", [n + 1])
    !> - func("a", [n]). initial holds a(0), a(1), ..., one per order; without
    !> it the constants are C0, C1, ...
    function rsolve(equation, name, n, initial, ok, message) result(solution)
        type(expr_t), intent(in) :: equation, n
        character(*), intent(in) :: name
        type(expr_t), intent(in), optional :: initial(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: solution
        type(expr_t), allocatable :: values(:)
        logical :: good
        character(:), allocatable :: why

        call require_pair("rsolve", equation, n)
        if (present(initial)) then
            values = initial
        else
            allocate (values(0))
        end if
        call rsolve_linear(equation, name, n, values, solution, good, why)
        call settle("rsolve", good, why, ok, message)
    end function rsolve

    !> The set of real x with less(f, g), less_equal(f, g), greater(f, g) or
    !> greater_equal(f, g) for rational functions f, g of x with rational
    !> coefficients, as relations joined by And and Or, or True or False.
    function solve_inequality(relation, variable, ok, message) result(set)
        type(expr_t), intent(in) :: relation, variable
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: set
        logical :: good
        character(:), allocatable :: why

        call require_pair("solve_inequality", relation, variable)
        call solve_univariate_inequality(relation%a, relation, variable, set, good, why)
        call settle("solve_inequality", good, why, ok, message)
    end function solve_inequality

    !> The smallest of the simplified expression, its reduction to multiple
    !> angles and its form with tan(u) = sin(u)/cos(u), as SymPy's trigsimp.
    function trigsimp(expression) result(simplest)
        type(expr_t), intent(in) :: expression
        type(expr_t) :: simplest
        call require_valid("trigsimp", expression)
        simplest = trigsimp_expr(expression)
    end function trigsimp

    !> log(a*b) -> log(a) + log(b), log(a**p) -> p*log(a) and log(exp(u)) -> u
    !> where the assumptions prove a, b > 0 and p, u real, or everywhere with
    !> force = .true.
    function expand_log(expression, assumptions, force) result(expanded)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, intent(in) :: assumptions
        logical, optional, intent(in) :: force
        type(expr_t) :: expanded
        type(assumption_context_t) :: none
        logical :: forced
        call require_valid("expand_log", expression)
        forced = .false.
        if (present(force)) forced = force
        if (present(assumptions)) then
            expanded = expand_log_expr(expression, assumptions, forced)
        else
            none = make_assumption_context(expression%a)
            expanded = expand_log_expr(expression, none, forced)
        end if
    end function expand_log

    !> c*log(a) + d*log(b) -> log(a**c*b**d) where the assumptions prove
    !> a, b > 0 and c, d real, or everywhere with force = .true.
    function logcombine(expression, assumptions, force) result(combined)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, intent(in) :: assumptions
        logical, optional, intent(in) :: force
        type(expr_t) :: combined
        type(assumption_context_t) :: none
        logical :: forced
        call require_valid("logcombine", expression)
        forced = .false.
        if (present(force)) forced = force
        if (present(assumptions)) then
            combined = logcombine_expr(expression, assumptions, forced)
        else
            none = make_assumption_context(expression%a)
            combined = logcombine_expr(expression, none, forced)
        end if
    end function logcombine

    function solve(equation, variable, ok, message) result(roots)
        type(expr_t), intent(in) :: equation, variable
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: roots(:)
        type(expr_t), allocatable :: found(:)
        integer :: root_count
        logical :: good
        character(:), allocatable :: why

        call solve_roots(equation, variable, found, root_count, good, why)
        call settle("solve", good, why, ok, message)
        if (good) then
            roots = found(1:root_count)
        else
            allocate (roots(0))
        end if
    end function solve

    !> The solutions f(x) of an ordinary differential equation in the unknown
    !> `f = func("f", [x])`, given as a residual or `equal(lhs, rhs)` with
    !> `diff(f, x)`, `diff(f, x, 2)`, ... Linear equations with constant
    !> coefficients, linear first-order and separable first-order equations
    !> are solved; the constants are C1, C2, ... unless the initial values
    !> f(x0) = values(1), f'(x0) = values(2), ... fix them.
    function dsolve(equation, f, x, x0, values, ok, message) result(solutions)
        type(expr_t), intent(in) :: equation, f, x
        type(expr_t), intent(in), optional :: x0, values(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: solutions(:)
        logical :: good
        character(:), allocatable :: why

        call require_pair("dsolve", equation, f)
        call require_pair("dsolve", equation, x)
        if (present(x0) .and. present(values)) then
            call dsolve_equation(equation%a, equation, f, x, solutions, good, why, &
                x0, values)
        else
            call dsolve_equation(equation%a, equation, f, x, solutions, good, why)
        end if
        call settle("dsolve", good, why, ok, message)
        if (.not. good) then
            if (allocated(solutions)) deallocate (solutions)
            allocate (solutions(0))
        end if
    end function dsolve

    !> n! as gamma(n + 1), evaluated for a nonnegative integer n.
    impure elemental function factorial(n) result(value)
        type(expr_t), intent(in) :: n
        type(expr_t) :: value
        type(engine_result_t) :: evaluated
        type(native_engine_t) :: engine

        value = gamma(n + 1)
        if (n%kind() /= NK_INT) return
        engine = make_native_engine(n%a)
        evaluated = engine%simplify(value)
        if (evaluated%ok) value = evaluated%value
    end function factorial

    !> The solution of the linear system `matrix` x = `right_hand_side`.
    function linsolve(matrix, right_hand_side, ok, message) result(values)
        type(expr_t), intent(in) :: matrix(:, :), right_hand_side(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: values(:)
        logical :: good
        character(:), allocatable :: why

        call linsolve_roots(matrix, right_hand_side, values, good, why)
        call settle("linsolve", good, why, ok, message)
        if (.not. good) then
            if (allocated(values)) deallocate (values)
            allocate (values(0))
        end if
    end function linsolve

    !> The real part, re(x + i*y) = x for real x and y.
    function re_part(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("re_part", re_part_result(expression, assumptions), ok, message)
    end function re_part

    !> The imaginary part, im(x + i*y) = y for real x and y.
    function im_part(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("im_part", im_part_result(expression, assumptions), ok, message)
    end function im_part

    !> The complex conjugate, x - i*y for real x and y.
    function conjugate(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("conjugate", conjugate_result(expression, assumptions), ok, &
            message)
    end function conjugate

    !> The principal argument in (-pi, pi].
    function arg_of(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("arg_of", arg_of_result(expression, assumptions), ok, message)
    end function arg_of

    !> The modulus, sqrt(x**2 + y**2) for x + i*y with real x and y.
    function abs_of(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("abs_of", abs_of_result(expression, assumptions), ok, message)
    end function abs_of

    !> expression written as re + i*im with real re and im.
    function complex_expand(expression, assumptions, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        type(assumption_context_t), optional, target, intent(in) :: assumptions
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("complex_expand", &
            complex_expand_result(expression, assumptions), ok, message)
    end function complex_expand

    ! ------------------------------------------------------------ matrices --
    !
    ! A matrix is a rank-2 array of expressions. Sums, scalar multiples and
    ! quotients are elementwise operators, and the intrinsic transpose applies.

    function det(matrix, ok, message) result(value)
        type(expr_t), intent(in) :: matrix(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("det", det_result(as_list(matrix)), ok, message)
    end function det

    !> det(x*I - matrix), the characteristic polynomial in `x`.
    function charpoly(matrix, x) result(value)
        type(expr_t), intent(in) :: matrix(:, :), x
        type(expr_t) :: value
        type(native_engine_t) :: engine
        engine = make_native_engine(x%a)
        value = matrix_charpoly(engine, matrix, x)
    end function charpoly

    !> The distinct eigenvalues of `matrix`, with their algebraic
    !> multiplicities in `multiplicities` when it is present.
    function eigenvals(matrix, multiplicities, ok, message) result(values)
        type(expr_t), intent(in) :: matrix(:, :)
        integer, allocatable, intent(out), optional :: multiplicities(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: values(:)
        integer, allocatable :: counts(:)
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_eigenvalues(engine, matrix, sym(matrix(1, 1)%a, "lambda_eigen"), &
            values, counts, good, why)
        call settle("eigenvals", good, why, ok, message)
        if (present(multiplicities)) multiplicities = counts
    end function eigenvals

    !> The eigenvectors of `matrix` as columns; `values(k)` is the eigenvalue
    !> of column k.
    function eigenvects(matrix, values, ok, message) result(vectors)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t), allocatable, intent(out), optional :: values(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: vectors(:, :), found(:)
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_eigenvectors(engine, matrix, sym(matrix(1, 1)%a, "lambda_eigen"), &
            vectors, found, good, why)
        call settle("eigenvects", good, why, ok, message)
        if (present(values)) values = found
    end function eigenvects

    !> matrix = p*d*p**(-1) with d diagonal.
    subroutine diagonalize(matrix, p, d, ok, message)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t), allocatable, intent(out) :: p(:, :), d(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_diagonalize(engine, matrix, sym(matrix(1, 1)%a, "lambda_eigen"), &
            p, d, good, why)
        call settle("diagonalize", good, why, ok, message)
    end subroutine diagonalize

    !> matrix = p*j*p**(-1) with j in Jordan form.
    subroutine jordan_form(matrix, p, j, ok, message)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t), allocatable, intent(out) :: p(:, :), j(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_jordan(engine, matrix, sym(matrix(1, 1)%a, "lambda_eigen"), p, j, &
            good, why)
        call settle("jordan_form", good, why, ok, message)
    end subroutine jordan_form

    !> P*matrix = l*u with l unit lower triangular; row i of P*matrix is row
    !> permutation(i) of matrix.
    subroutine lu(matrix, l, u, permutation, ok, message)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t), allocatable, intent(out) :: l(:, :), u(:, :)
        integer, allocatable, intent(out), optional :: permutation(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        integer, allocatable :: perm(:)
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_lu(engine, matrix, l, u, perm, good, why)
        call settle("lu", good, why, ok, message)
        if (present(permutation)) permutation = perm
    end subroutine lu

    !> matrix = q*r with orthonormal columns in q and r upper triangular.
    subroutine qr(matrix, q, r, ok, message)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t), allocatable, intent(out) :: q(:, :), r(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_qr(engine, matrix, q, r, good, why)
        call settle("qr", good, why, ok, message)
    end subroutine qr

    !> The lower triangular l with matrix = l*transpose(l).
    function cholesky(matrix, ok, message) result(l)
        type(expr_t), intent(in) :: matrix(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: l(:, :)
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_cholesky(engine, matrix, l, good, why)
        call settle("cholesky", good, why, ok, message)
    end function cholesky

    !> The minor of `matrix` without row `row` and column `column`.
    function minor(matrix, row, column, ok, message) result(value)
        type(expr_t), intent(in) :: matrix(:, :)
        integer, intent(in) :: row, column
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        value = value_of("minor", minor_result(as_list(matrix), row, column), ok, &
            message)
    end function minor

    integer function rank(matrix, ok, message)
        type(expr_t), intent(in) :: matrix(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t) :: value

        rank = -1
        value = value_of("rank", rank_result(as_list(matrix)), ok, message)
        if (is_valid(value)) rank = int(value%int_value())
    end function rank

    function inv(matrix, ok, message) result(inverse)
        type(expr_t), intent(in) :: matrix(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: inverse(:, :)

        inverse = as_matrix(value_of("inv", inv_result(as_list(matrix)), ok, message), &
            size(matrix, 1), size(matrix, 2))
    end function inv

    !> A basis of the null space as the columns of the result.
    function nullspace(matrix, ok, message) result(basis)
        type(expr_t), intent(in) :: matrix(:, :)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: basis(:, :)
        type(native_engine_t) :: engine
        logical :: good
        character(:), allocatable :: why

        ! Pivots must be proved nonzero: with sqrt(2) in the entries the
        ! rational elimination took a vanishing pivot for a nonzero one.
        engine = make_native_engine(matrix(1, 1)%a)
        call matrix_nullspace(engine, matrix, basis, good, why)
        call settle("nullspace", good, why, ok, message)
        if (.not. good) then
            if (allocated(basis)) deallocate (basis)
            allocate (basis(size(matrix, 2), 0))
        end if
    end function nullspace

    !> The reduced row echelon form. `pivots` receives the pivot columns.
    function rref(matrix, pivots, ok, message) result(reduced)
        type(expr_t), intent(in) :: matrix(:, :)
        integer, allocatable, intent(out), optional :: pivots(:)
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        type(expr_t), allocatable :: reduced(:, :)
        type(expr_t) :: pair, columns, pivot
        integer :: k

        pair = value_of("rref", rref_result(as_list(matrix)), ok, message)
        if (.not. is_valid(pair)) then
            allocate (reduced(size(matrix, 1), size(matrix, 2)))
            if (present(pivots)) allocate (pivots(0))
            return
        end if
        reduced = as_matrix(pair%arg(1), size(matrix, 1), size(matrix, 2))
        if (present(pivots)) then
            columns = pair%arg(2)
            allocate (pivots(columns%nargs()))
            do k = 1, columns%nargs()
                ! The engine counts columns from zero.
                pivot = columns%arg(k)
                pivots(k) = int(pivot%int_value()) + 1
            end do
        end if
    end function rref

    function matmul_expr(left, right) result(product)
        type(expr_t), intent(in) :: left(:, :), right(:, :)
        type(expr_t), allocatable :: product(:, :)

        if (size(left, 2) /= size(right, 1)) error stop "matmul: inner dimensions differ"
        product = as_matrix(value_of("matmul", &
            matrix_multiply_result(as_list(left), as_list(right))), &
            size(left, 1), size(right, 2))
    end function matmul_expr

    !> The nested List(List(...), ...) that the matrix engine reads.
    function as_list(matrix) result(list)
        type(expr_t), intent(in) :: matrix(:, :)
        type(expr_t) :: list
        type(expr_t) :: rows(size(matrix, 1))
        integer :: i

        if (size(matrix) == 0) error stop "matrix: no entries"
        do i = 1, size(matrix, 1)
            rows(i) = func("List", matrix(i, :))
        end do
        list = func("List", rows)
    end function as_list

    function as_matrix(list, rows, columns) result(matrix)
        type(expr_t), intent(in) :: list
        integer, intent(in) :: rows, columns
        type(expr_t), allocatable :: matrix(:, :)
        type(expr_t) :: row
        integer :: i, j

        allocate (matrix(rows, columns))
        if (.not. is_valid(list)) return
        do i = 1, rows
            row = list%arg(i)
            do j = 1, columns
                matrix(i, j) = row%arg(j)
            end do
        end do
    end function as_matrix

    !> The real value of a closed expression, such as sqrt(2) + pi.
    function evalf(expression, ok, message) result(value)
        type(expr_t), intent(in) :: expression
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message
        real(real64) :: value
        logical :: good
        character(:), allocatable :: why

        call require_valid("evalf", expression)
        call numeric_value(expression, value, good, why)
        call settle("evalf", good, why, ok, message)
    end function evalf

    !> The expression as LaTeX math, without delimiters.
    !> Two-dimensional Unicode rendering, rows separated by new lines, as
    !> SymPy's pretty.
    function pretty(expression) result(text)
        type(expr_t), intent(in) :: expression
        character(:), allocatable :: text
        call require_valid("pretty", expression)
        text = pretty_text(expression)
    end function pretty

    !> Prints pretty(expression).
    subroutine pprint(expression)
        type(expr_t), intent(in) :: expression
        write (*, '(a)') pretty(expression)
    end subroutine pprint

    function latex(expression) result(text)
        type(expr_t), intent(in) :: expression
        character(:), allocatable :: text

        type(str_t) :: no_names(0)

        call require_valid("latex", expression)
        text = chars(print_expr_latex(expression, no_names, no_names))
    end function latex

    subroutine settle(operation, good, why, ok, message)
        character(*), intent(in) :: operation
        logical, intent(in) :: good
        character(:), allocatable, intent(in) :: why
        logical, intent(out), optional :: ok
        character(:), allocatable, intent(out), optional :: message

        if (present(ok)) ok = good
        if (present(message)) message = ""
        if (good) return
        if (.not. present(ok)) error stop operation // ": " // reason(why)
        if (present(message)) message = reason(why)
    end subroutine settle

    function reason(why) result(text)
        character(:), allocatable, intent(in) :: why
        character(:), allocatable :: text

        text = "failed"
        if (allocated(why)) then
            if (len(why) > 0) text = why
        end if
    end function reason

    subroutine require_valid(operation, expression)
        character(*), intent(in) :: operation
        type(expr_t), intent(in) :: expression

        if (.not. is_valid(expression)) error stop operation // ": invalid expression"
    end subroutine require_valid

    subroutine require_pair(operation, expression, other)
        character(*), intent(in) :: operation
        type(expr_t), intent(in) :: expression, other

        call require_valid(operation, expression)
        call require_valid(operation, other)
        if (.not. same_arena(expression, other)) error stop operation // &
            ": expressions belong to different arenas"
    end subroutine require_pair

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
