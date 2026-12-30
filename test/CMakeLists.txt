# Register a test only when its source exists, so a milestone can add the
# registration ahead of the file without breaking configure.
function(fortsym_add_test name source)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${source}")
        return()
    endif()
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE fortsym)
    add_test(NAME ${name} COMMAND ${name})
    # Yacas keeps its algebra in .ys scripts and has to be told where they are.
    # Passing it through the test environment avoids compiling the path in,
    # which would require the Fortran preprocessor.
    if(FORTSYM_YACAS_SCRIPTS)
        set_tests_properties(${name} PROPERTIES
            ENVIRONMENT "FORTSYM_YACAS_SCRIPTS=${FORTSYM_YACAS_SCRIPTS}")
    endif()
endfunction()

# --- utilities ---
fortsym_add_test(test_fortsym_string util/test_fortsym_string.f90)

# Compile the actual application outputs so a generator failure blocks its consumer.
set(_gp_fixtures)
foreach(_generator IN ITEMS rbf_derivatives matern12_hvp matern32_hvp matern52_hvp)
    set(_fixture ${CMAKE_CURRENT_BINARY_DIR}/${_generator}_fixture.f90)
    add_custom_command(OUTPUT ${_fixture}
        COMMAND $<TARGET_FILE:gen_${_generator}> ${_fixture} test
        DEPENDS gen_${_generator}
        VERBATIM)
    list(APPEND _gp_fixtures ${_fixture})
endforeach()
configure_file(codegen/test_gp_generators.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_gp_generators.f90 COPYONLY)
add_executable(test_gp_generators
    ${CMAKE_CURRENT_BINARY_DIR}/test_gp_generators.f90 ${_gp_fixtures})
add_test(NAME test_gp_generators COMMAND test_gp_generators)

set(_series_fixture ${CMAKE_CURRENT_BINARY_DIR}/elementary_series_fixture.f90)
add_custom_command(OUTPUT ${_series_fixture}
    COMMAND $<TARGET_FILE:gen_elementary_series> ${_series_fixture} elementary_series_fixture
    DEPENDS gen_elementary_series
    VERBATIM)
configure_file(codegen/test_polynomial_emit.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_polynomial_emit.f90 COPYONLY)
add_executable(test_polynomial_emit
    ${CMAKE_CURRENT_BINARY_DIR}/test_polynomial_emit.f90 ${_series_fixture})
target_link_libraries(test_polynomial_emit PRIVATE fortsym)
add_test(NAME test_polynomial_emit COMMAND test_polynomial_emit)

# A separate consumer must use the installed package without discovering the
# implementation's C/C++ development packages or retaining the original prefix.
configure_file(install/test_installed_package.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_installed_package.cmake @ONLY)
add_test(NAME test_fortsym_installed_package
    COMMAND ${CMAKE_COMMAND} -DFORTSYM_TEST_CONFIG=$<CONFIG>
        -P ${CMAKE_CURRENT_BINARY_DIR}/test_installed_package.cmake)
set_tests_properties(test_fortsym_installed_package PROPERTIES
    RUN_SERIAL TRUE TIMEOUT 180)

# --- core representation ---
fortsym_add_test(test_fortsym_algebraic core/test_fortsym_algebraic.f90)
fortsym_add_test(test_fortsym_algebraic_expr core/test_fortsym_algebraic_expr.f90)
fortsym_add_test(test_fortsym_arena core/test_fortsym_arena.f90)
fortsym_add_test(test_fortsym_exact core/test_fortsym_exact.f90)
fortsym_add_test(test_fortsym_convenience core/test_fortsym_convenience.f90)
fortsym_add_test(test_fortsym_sign core/test_fortsym_sign.f90)
fortsym_add_test(test_fortsym_simple_codegen core/test_fortsym_simple_codegen.f90)
fortsym_add_test(test_fortsym_subs core/test_fortsym_subs.f90)

# --- exact linear algebra ---
fortsym_add_test(test_fortsym_linalg algebra/test_fortsym_linalg.f90)
fortsym_add_test(test_fortsym_integrate algebra/test_fortsym_integrate.f90)
fortsym_add_test(test_fortsym_defint algebra/test_fortsym_defint.f90)
fortsym_add_test(test_fortsym_complexdom algebra/test_fortsym_complexdom.f90)
fortsym_add_test(test_fortsym_limits algebra/test_fortsym_limits.f90)
fortsym_add_test(test_fortsym_gruntz algebra/test_fortsym_gruntz.f90)
fortsym_add_test(test_fortsym_matrix algebra/test_fortsym_matrix.f90)
fortsym_add_test(test_fortsym_poly algebra/test_fortsym_poly.f90)
fortsym_add_test(test_fortsym_polysolve algebra/test_fortsym_polysolve.f90)
fortsym_add_test(test_fortsym_sums algebra/test_fortsym_sums.f90)
fortsym_add_test(test_fortsym_gosper algebra/test_fortsym_gosper.f90)
fortsym_add_test(test_fortsym_polysystem algebra/test_fortsym_polysystem.f90)
fortsym_add_test(test_fortsym_rsolve algebra/test_fortsym_rsolve.f90)
fortsym_add_test(test_fortsym_inequality algebra/test_fortsym_inequality.f90)
fortsym_add_test(test_fortsym_trigrewrite algebra/test_fortsym_trigrewrite.f90)
fortsym_add_test(test_fortsym_trigsimp algebra/test_fortsym_trigsimp.f90)
fortsym_add_test(test_fortsym_logsimp algebra/test_fortsym_logsimp.f90)

# --- surface syntax ---
fortsym_add_test(test_fortsym_roundtrip io/test_fortsym_roundtrip.f90)
# Build-time compilation fixtures are excluded from fpm auto-test discovery.
configure_file(io/gen_typed_intrinsic_fixture.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/gen_typed_intrinsic_fixture.f90 COPYONLY)
configure_file(io/test_typed_intrinsic_compiled.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_typed_intrinsic_compiled.f90 COPYONLY)
add_executable(gen_typed_intrinsic_fixture
    ${CMAKE_CURRENT_BINARY_DIR}/gen_typed_intrinsic_fixture.f90)
target_link_libraries(gen_typed_intrinsic_fixture PRIVATE fortsym)
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/typed_intrinsic_fixture.f90
    COMMAND $<TARGET_FILE:gen_typed_intrinsic_fixture>
        ${CMAKE_CURRENT_BINARY_DIR}/typed_intrinsic_fixture.f90
    DEPENDS gen_typed_intrinsic_fixture
    VERBATIM)
add_executable(test_typed_intrinsic_compiled
    ${CMAKE_CURRENT_BINARY_DIR}/test_typed_intrinsic_compiled.f90
    ${CMAKE_CURRENT_BINARY_DIR}/typed_intrinsic_fixture.f90)
add_test(NAME test_typed_intrinsic_compiled COMMAND test_typed_intrinsic_compiled)
fortsym_add_test(test_fortsym_latex io/test_fortsym_latex.f90)
fortsym_add_test(test_fortsym_pretty io/test_fortsym_pretty.f90)
fortsym_add_test(test_fortsym_wolfram io/test_fortsym_wolfram.f90)
fortsym_add_test(test_fortsym_wl_statements io/test_fortsym_wl_statements.f90)
fortsym_add_test(test_fortsym_wl_filenamejoin io/test_fortsym_wl_filenamejoin.f90)
fortsym_add_test(test_fortsym_wl_position_union io/test_fortsym_wl_position_union.f90)
fortsym_add_test(test_fortsym_wl_radial_derivative io/test_fortsym_wl_radial_derivative.f90)
fortsym_add_test(test_fortsym_wl_solvenum io/test_fortsym_wl_solvenum.f90)
fortsym_add_test(test_fortsym_plotfamily io/test_fortsym_plotfamily.f90)

# Shared scalar emitter: compile actual CUDA spelling as ordinary host C++.
# Device attributes are erased by the oracle; no CUDA runtime/device is used.
configure_file(codegen/gen_reciprocal_fixture.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/gen_reciprocal_fixture.f90 COPYONLY)
configure_file(codegen/test_reciprocal_host.cpp.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_reciprocal_host.cpp COPYONLY)
add_executable(gen_reciprocal_fixture ${CMAKE_CURRENT_BINARY_DIR}/gen_reciprocal_fixture.f90)
target_link_libraries(gen_reciprocal_fixture PRIVATE fortsym)
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/reciprocal_products.cuh
    COMMAND $<TARGET_FILE:gen_reciprocal_fixture>
        ${CMAKE_CURRENT_BINARY_DIR}/reciprocal_products.cuh
    DEPENDS gen_reciprocal_fixture
    VERBATIM)
add_executable(test_reciprocal_host ${CMAKE_CURRENT_BINARY_DIR}/test_reciprocal_host.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/reciprocal_products.cuh)
target_include_directories(test_reciprocal_host PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
add_test(NAME test_reciprocal_host COMMAND test_reciprocal_host)

# --- engines ---
fortsym_add_test(test_fortsym_native engine/test_fortsym_native.f90)
fortsym_add_test(test_fortsym_native_zero_limits engine/test_fortsym_native_zero_limits.f90)
fortsym_add_test(test_fortsym_zero_soundness engine/test_fortsym_zero_soundness.f90)
fortsym_add_test(test_fortsym_radical_zero engine/test_fortsym_radical_zero.f90)
fortsym_add_test(test_fortsym_identities engine/test_fortsym_identities.f90)
fortsym_add_test(test_fortsym_yacas engine/test_fortsym_yacas.f90)

# --- multi-engine adjudication ---
fortsym_add_test(test_fortsym_council council/test_fortsym_council.f90)

# --- code generation ---
if(TARGET bench_emitted_kernels)
    add_test(NAME test_fortsym_emitted_audit COMMAND bench_emitted_kernels --validate-only)
endif()
fortsym_add_test(test_fortsym_enzyme codegen/test_fortsym_enzyme.f90)
fortsym_add_test(test_fortsym_complex_i codegen/test_fortsym_complex_i.f90)
fortsym_add_test(test_fortsym_kernel_emit codegen/test_fortsym_kernel_emit.f90)
fortsym_add_test(test_fortsym_kernel_refused ../test_cmake/test_fortsym_kernel_refused.f90)
set_tests_properties(test_fortsym_kernel_refused PROPERTIES
    PASS_REGULAR_EXPRESSION "emit_kernel refused refused_leaf")
fortsym_add_test(test_fortsym_metal codegen/test_fortsym_metal.f90)
fortsym_add_test(test_fortsym_kernel_batch codegen/test_fortsym_kernel_batch.f90)
fortsym_add_test(test_fortsym_kernel_typed codegen/test_fortsym_kernel_typed.f90)
fortsym_add_test(test_fortsym_kernel_typed_negpow codegen/test_fortsym_kernel_typed_negpow.f90)
fortsym_add_test(test_fortsym_kernel_taylor codegen/test_fortsym_kernel_taylor.f90)
fortsym_add_test(test_fortsym_kernel_taylor_typed codegen/test_fortsym_kernel_taylor_typed.f90)
fortsym_add_test(test_fortsym_kernel_ir codegen/test_fortsym_kernel_ir.f90)
fortsym_add_test(test_fortsym_rigorous_emit codegen/test_fortsym_rigorous_emit.f90)
fortsym_add_test(test_fortsym_rigorous_functions codegen/test_fortsym_rigorous_functions.f90)
fortsym_add_test(test_fortsym_rigorous_sincos codegen/test_fortsym_rigorous_sincos.f90)
fortsym_add_test(test_fortsym_rigorous_abs codegen/test_fortsym_rigorous_abs.f90)
# These three compile Fortran fixtures that all define the modules `fixture` and
# `leaves` in the working directory. Sharing one directory makes the .mod files
# race under `ctest -j`, so each test gets a private one.
foreach(_rigorous_fixture_test IN ITEMS functions sincos abs)
    set(_name test_fortsym_rigorous_${_rigorous_fixture_test})
    if(TEST ${_name})
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
        set_property(TEST ${_name} PROPERTY
            WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
    endif()
endforeach()
fortsym_add_test(test_fortsym_rigorous_rationals codegen/test_fortsym_rigorous_rationals.f90)
fortsym_add_test(test_fortsym_rigorous_raw_products codegen/test_fortsym_rigorous_raw_products.f90)
if(TEST test_fortsym_rigorous_raw_products)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rigorous-raw-products")
    set_tests_properties(test_fortsym_rigorous_raw_products PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rigorous-raw-products"
        ENVIRONMENT "FORTSYM_TEST_RUNTIME_DIR=${CMAKE_CURRENT_SOURCE_DIR}/codegen/runtime")
endif()
# The complete runtime oracle uses the ordinary external FortNum sources only
# when explicitly supplied. Normal generation coverage has no FortNum dependency.
set(FORTSYM_TEST_FORTNUM_SOURCE_DIR "" CACHE PATH "FortNum sources for exact-rational runtime oracle")
if(FORTSYM_TEST_FORTNUM_SOURCE_DIR AND TARGET test_fortsym_rigorous_rationals)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rigorous-rational-runtime")
    add_test(NAME test_fortsym_rigorous_rationals_runtime
        COMMAND test_fortsym_rigorous_rationals --runtime)
    set_tests_properties(test_fortsym_rigorous_rationals_runtime PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/rigorous-rational-runtime"
        ENVIRONMENT "FORTSYM_TEST_FORTNUM_SOURCE_DIR=${FORTSYM_TEST_FORTNUM_SOURCE_DIR};FORTSYM_TEST_COMPILER=${CMAKE_Fortran_COMPILER}")
endif()

# The emitted leaves are compiled against the reference runtimes, which are
# test fixtures rather than library modules.
if(TEST test_fortsym_rigorous_emit)
    set_property(TEST test_fortsym_rigorous_emit APPEND PROPERTY ENVIRONMENT
        "FORTSYM_TEST_RUNTIME_DIR=${CMAKE_CURRENT_SOURCE_DIR}/codegen/runtime")
endif()
fortsym_add_test(test_fortsym_kernel codegen/test_fortsym_kernel.f90)
fortsym_add_test(test_fortsym_named_constants codegen/test_fortsym_named_constants.f90)
set_property(TEST test_fortsym_named_constants APPEND PROPERTY ENVIRONMENT
    "FORTSYM_TEST_COMPILER=${CMAKE_Fortran_COMPILER}")
fortsym_add_test(test_fortsym_ordered_outputs codegen/test_fortsym_ordered_outputs.f90)
if(TEST test_fortsym_ordered_outputs)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/test_fortsym_ordered_outputs")
    set_property(TEST test_fortsym_ordered_outputs PROPERTY WORKING_DIRECTORY
        "${CMAKE_CURRENT_BINARY_DIR}/work/test_fortsym_ordered_outputs")
    set_property(TEST test_fortsym_ordered_outputs APPEND PROPERTY ENVIRONMENT
        "FORTSYM_TEST_COMPILER=${CMAKE_Fortran_COMPILER}")
endif()
fortsym_add_test(test_fortsym_stability codegen/test_fortsym_stability.f90)
fortsym_add_test(test_fortsym_wl_f90 codegen/test_fortsym_wl_f90.f90)
fortsym_add_test(test_fortsym_wl_f90_null codegen/test_fortsym_wl_f90_null.f90)
fortsym_add_test(test_fortsym_generator_api codegen/test_fortsym_generator_api.f90)
fortsym_add_test(test_fortsym_chain codegen/test_fortsym_chain.f90)
fortsym_add_test(test_fortsym_rewrite_check codegen/test_fortsym_rewrite_check.f90)
if(TEST test_fortsym_chain)
    set_property(TEST test_fortsym_chain APPEND PROPERTY ENVIRONMENT
        "FORTSYM_TEST_COMPILER=${CMAKE_Fortran_COMPILER}")
endif()
# Compiler probes execute generated kernels; /tmp may be mounted noexec.
foreach(_name IN ITEMS test_fortsym_kernel test_fortsym_kernel_emit
        test_fortsym_named_constants
        test_fortsym_complex_i
        test_fortsym_rigorous_emit test_fortsym_kernel_typed
        test_fortsym_kernel_taylor test_fortsym_kernel_taylor_typed
        test_fortsym_wl_f90 test_fortsym_wl_f90_null test_fortsym_chain
        test_fortsym_kernel_batch test_fortsym_enzyme)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
    set_tests_properties(${_name} PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
endforeach()

# --- verification ---
fortsym_add_test(test_fortsym_accuracy verify/test_fortsym_accuracy.f90)
fortsym_add_test(test_fortsym_check verify/test_fortsym_check.f90)
fortsym_add_test(test_fortsym_certificate verify/test_fortsym_certificate.f90)
fortsym_add_test(test_fortsym_numeric verify/test_fortsym_numeric.f90)
fortsym_add_test(test_fortsym_backend codegen/test_fortsym_backend.f90)
fortsym_add_test(test_fortsym_exact_padding core/test_fortsym_exact_padding.f90)
fortsym_add_test(test_fortsym_quadratic core/test_fortsym_quadratic.f90)
fortsym_add_test(test_fortsym_quadratic_linalg algebra/test_fortsym_quadratic_linalg.f90)
fortsym_add_test(test_fortsym_quadratic_poly algebra/test_fortsym_quadratic_poly.f90)
fortsym_add_test(test_fortsym_quadratic_multipoly algebra/test_fortsym_quadratic_multipoly.f90)
fortsym_add_test(test_fortsym_rk verify/test_fortsym_rk.f90)

# --- differential geometry ---
fortsym_add_test(test_fortsym_diff calculus/test_fortsym_diff.f90)
fortsym_add_test(test_fortsym_elliptic calculus/test_fortsym_elliptic.f90)
fortsym_add_test(test_fortsym_elliptic_log calculus/test_fortsym_elliptic_log.f90)
fortsym_add_test(test_fortsym_zeta calculus/test_fortsym_zeta.f90)
fortsym_add_test(test_fortsym_integral_functions calculus/test_fortsym_integral_functions.f90)
fortsym_add_test(test_fortsym_domain calculus/test_fortsym_domain.f90)
fortsym_add_test(test_fortsym_ode calculus/test_fortsym_ode.f90)
fortsym_add_test(test_fortsym_chart calculus/test_fortsym_chart.f90)
fortsym_add_test(test_fortsym_chart_slow calculus/test_fortsym_chart_slow.f90)
fortsym_add_test(test_fortsym_chart_map calculus/test_fortsym_chart_map.f90)
fortsym_add_test(test_fortsym_geometry_metadata calculus/test_fortsym_geometry_metadata.f90)
fortsym_add_test(test_fortsym_notation calculus/test_fortsym_notation.f90)
fortsym_add_test(test_fortsym_metric calculus/test_fortsym_metric.f90)
fortsym_add_test(test_fortsym_form calculus/test_fortsym_form.f90)
fortsym_add_test(test_fortsym_flux calculus/test_fortsym_flux.f90)
fortsym_add_test(test_fortsym_magnetic calculus/test_fortsym_magnetic.f90)
fortsym_add_test(test_fortsym_boozer calculus/test_fortsym_boozer.f90)
fortsym_add_test(test_fortsym_spherical calculus/test_fortsym_spherical.f90)
fortsym_add_test(test_fortsym_magnetic_weak calculus/test_fortsym_magnetic_weak.f90)
fortsym_add_test(test_fortsym_tensor calculus/test_fortsym_tensor.f90)
fortsym_add_test(test_fortsym_connection calculus/test_fortsym_connection.f90)
fortsym_add_test(test_fortsym_products calculus/test_fortsym_products.f90)
fortsym_add_test(test_fortsym_product_heads calculus/test_fortsym_product_heads.f90)
fortsym_add_test(test_fortsym_nullary calculus/test_fortsym_nullary.f90)
fortsym_add_test(test_fortsym_registry calculus/test_fortsym_registry.f90)
fortsym_add_test(test_fortsym_relativity calculus/test_fortsym_relativity.f90)
fortsym_add_test(test_fortsym_spacetime_form calculus/test_fortsym_spacetime_form.f90)
fortsym_add_test(test_fortsym_spacetime_form_tensor calculus/test_fortsym_spacetime_form_tensor.f90)
fortsym_add_test(test_fortsym_spacetime_tensor calculus/test_fortsym_spacetime_tensor.f90)
fortsym_add_test(test_fortsym_toroidal calculus/test_fortsym_toroidal.f90)
fortsym_add_test(test_fortsym_phasespace calculus/test_fortsym_phasespace.f90)
fortsym_add_test(test_fortsym_easy_geometry calculus/test_fortsym_easy_geometry.f90)

# --- executable examples and geometry derivations ---
add_test(NAME example_workflow COMMAND example_workflow)
add_test(NAME example_certificate_matrix COMMAND example_certificate_matrix)
add_test(NAME example_certificate_advection_diffusion
    COMMAND example_certificate_advection_diffusion)
add_test(NAME example_de_sitter COMMAND example_de_sitter)
add_test(NAME example_gps_newtonian_limit COMMAND example_gps_newtonian_limit)
add_test(NAME example_pseudo_riemannian COMMAND example_pseudo_riemannian)
add_test(NAME example_magnetic_flux_coordinates
    COMMAND example_magnetic_flux_coordinates)
add_test(NAME example_nonorthogonal_flux_coordinates
    COMMAND example_nonorthogonal_flux_coordinates)
add_test(NAME example_boozer_coordinates COMMAND example_boozer_coordinates)
add_test(NAME example_spherical_coordinates COMMAND example_spherical_coordinates)
add_test(NAME example_cylindrical_coordinates COMMAND example_cylindrical_coordinates)
add_test(NAME example_cylindrical_fourier COMMAND example_cylindrical_fourier)
add_test(NAME example_fourier_weak_form COMMAND example_fourier_weak_form)
add_test(NAME example_fourier_constitutive_density
    COMMAND example_fourier_constitutive_density)
add_test(NAME example_killing_vectors COMMAND example_killing_vectors)
add_test(NAME example_2d_spacetime_forms COMMAND example_2d_spacetime_forms)
foreach(_doc IN ITEMS doc_quickstart doc_gotchas doc_basics doc_simplify doc_calculus
        doc_solvers doc_matrices doc_derivatives doc_zero_test doc_geometry doc_codegen
        doc_codegen_coulomb doc_plot)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_doc}")
    add_test(NAME ${_doc} COMMAND ${_doc}
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_doc}")
endforeach()
add_test(NAME example_spacetime_tensor_calculus
    COMMAND example_spacetime_tensor_calculus)
add_test(NAME paper_magnetic_native COMMAND paper_magnetic_native)

# --- reading Fortran back ---
fortsym_add_test(test_fortsym_fparse parse_fortran/test_fortsym_fparse.f90)
fortsym_add_test(test_fortran_real_kind parse_fortran/test_fortran_real_kind.f90)

# --- C ABI over SymEngine ---
add_executable(test_fortsym_shim_zero capi/test_fortsym_shim_zero.c)
target_link_libraries(test_fortsym_shim_zero PRIVATE fortsym)
target_include_directories(test_fortsym_shim_zero PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
add_test(NAME test_fortsym_shim_zero COMMAND test_fortsym_shim_zero)
add_executable(test_fortsym_shim_strings capi/test_fortsym_shim_strings.c)
target_link_libraries(test_fortsym_shim_strings PRIVATE fortsym)
target_include_directories(test_fortsym_shim_strings PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
add_test(NAME test_fortsym_shim_strings COMMAND test_fortsym_shim_strings)
add_executable(test_fortsym_capi capi/test_fortsym_capi.c)
target_link_libraries(test_fortsym_capi PRIVATE fortsym)
target_include_directories(test_fortsym_capi PRIVATE ${PROJECT_SOURCE_DIR}/src/capi)
add_test(NAME test_fortsym_capi COMMAND test_fortsym_capi)
add_executable(test_fortsym_spacetime_form_capi capi/test_fortsym_spacetime_form_capi.c)
target_include_directories(test_fortsym_spacetime_form_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_spacetime_form_capi PRIVATE fortsym)
add_test(NAME test_fortsym_spacetime_form_capi COMMAND test_fortsym_spacetime_form_capi)
add_executable(test_fortsym_metric_capi capi/test_fortsym_metric_capi.c)
target_include_directories(test_fortsym_metric_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_metric_capi PRIVATE fortsym)
add_test(NAME test_fortsym_metric_capi COMMAND test_fortsym_metric_capi)
add_executable(test_fortsym_series_capi capi/test_fortsym_series_capi.c)
target_include_directories(test_fortsym_series_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_series_capi PRIVATE fortsym)
add_test(NAME test_fortsym_series_capi COMMAND test_fortsym_series_capi)
add_executable(test_fortsym_solve_capi capi/test_fortsym_solve_capi.c)
target_include_directories(test_fortsym_solve_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_solve_capi PRIVATE fortsym)
add_test(NAME test_fortsym_solve_capi COMMAND test_fortsym_solve_capi)
add_executable(test_fortsym_poly_ode_capi capi/test_fortsym_poly_ode_capi.c)
target_include_directories(test_fortsym_poly_ode_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_poly_ode_capi PRIVATE fortsym)
add_test(NAME test_fortsym_poly_ode_capi COMMAND test_fortsym_poly_ode_capi)
add_executable(test_fortsym_linsolve_capi capi/test_fortsym_linsolve_capi.c)
target_include_directories(test_fortsym_linsolve_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_linsolve_capi PRIVATE fortsym)
add_test(NAME test_fortsym_linsolve_capi COMMAND test_fortsym_linsolve_capi)
add_executable(test_fortsym_matrix_capi capi/test_fortsym_matrix_capi.c)
target_include_directories(test_fortsym_matrix_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_matrix_capi PRIVATE fortsym)
add_test(NAME test_fortsym_matrix_capi COMMAND test_fortsym_matrix_capi)
add_executable(test_fortsym_flux_surface_capi capi/test_fortsym_flux_surface_capi.c)
target_include_directories(test_fortsym_flux_surface_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_flux_surface_capi PRIVATE fortsym)
add_test(NAME test_fortsym_flux_surface_capi COMMAND test_fortsym_flux_surface_capi)
add_executable(test_fortsym_flux_coordinates_capi capi/test_fortsym_flux_coordinates_capi.c)
target_include_directories(test_fortsym_flux_coordinates_capi PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_flux_coordinates_capi PRIVATE fortsym)
add_test(NAME test_fortsym_flux_coordinates_capi COMMAND test_fortsym_flux_coordinates_capi)
add_executable(test_fortsym_header_cpp capi/test_fortsym_header.cpp)
target_include_directories(test_fortsym_header_cpp PRIVATE
    ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_header_cpp PRIVATE fortsym)
add_test(NAME test_fortsym_header_cpp COMMAND test_fortsym_header_cpp)

find_package(Threads REQUIRED)
add_executable(test_fortsym_delegates capi/test_fortsym_delegates.cpp)
target_include_directories(test_fortsym_delegates PRIVATE ${PROJECT_SOURCE_DIR}/src/capi)
target_link_libraries(test_fortsym_delegates PRIVATE fortsym Threads::Threads)
fortsym_add_test(test_fortsym_wl_delegates io/test_fortsym_wl_delegates.f90)
set(_delegate_environment
    "FORTSYM_COUNT_DELEGATES=0;FORTSYM_DISABLE_FLINT_EXACT=0;FORTSYM_DISABLE_FLINT_ALGEBRAIC=0;FORTSYM_DISABLE_SYMENGINE_EVAL=0;FORTSYM_TRACE_DELEGATES=")
set_tests_properties(test_fortsym_wl_delegates PROPERTIES ENVIRONMENT "${_delegate_environment}")
add_test(NAME test_fortsym_delegates COMMAND test_fortsym_delegates)
set_tests_properties(test_fortsym_delegates PROPERTIES ENVIRONMENT "${_delegate_environment}")
foreach(_mode IN ITEMS counted exact-off algebraic-off eval-off)
    set(_environment "${_delegate_environment}")
    list(TRANSFORM _environment REPLACE "^FORTSYM_COUNT_DELEGATES=0$" "FORTSYM_COUNT_DELEGATES=1")
    if(_mode STREQUAL "exact-off")
        list(TRANSFORM _environment REPLACE "^FORTSYM_DISABLE_FLINT_EXACT=0$" "FORTSYM_DISABLE_FLINT_EXACT=1")
    elseif(_mode STREQUAL "algebraic-off")
        list(TRANSFORM _environment REPLACE "^FORTSYM_DISABLE_FLINT_ALGEBRAIC=0$" "FORTSYM_DISABLE_FLINT_ALGEBRAIC=1")
    elseif(_mode STREQUAL "eval-off")
        list(TRANSFORM _environment REPLACE "^FORTSYM_DISABLE_SYMENGINE_EVAL=0$" "FORTSYM_DISABLE_SYMENGINE_EVAL=1")
    endif()
    add_test(NAME test_fortsym_delegates_${_mode} COMMAND test_fortsym_delegates)
    add_test(NAME test_fortsym_wl_delegates_${_mode} COMMAND test_fortsym_wl_delegates ${_mode})
    set_tests_properties(test_fortsym_delegates_${_mode} test_fortsym_wl_delegates_${_mode}
        PROPERTIES ENVIRONMENT "${_environment}")
endforeach()
add_test(NAME test_fortsym_delegate_trace
    COMMAND ${CMAKE_COMMAND} -DFIXTURE=$<TARGET_FILE:test_fortsym_wl_delegates>
        -DRUNNER=$<TARGET_FILE:fortsym_wl_run>
        -DTRACE_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/delegate-trace
        -P ${CMAKE_CURRENT_SOURCE_DIR}/capi/test_delegate_trace.cmake)
add_dependencies(test_fortsym_wl_delegates fortsym_wl_run)

# --- privacy-safe consumer evidence tooling ---
find_package(Python3 3.11 COMPONENTS Interpreter REQUIRED)
if(TARGET fortsym_wl_run)
    add_test(NAME test_fortsym_wl_run_protocol
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/io/test_wl_run_protocol.py
            $<TARGET_FILE:fortsym_wl_run>)
endif()
add_test(NAME test_fortsym_radical_zero_differential
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/python/test_fortsym_radical_zero.py)
set_tests_properties(test_fortsym_radical_zero_differential PROPERTIES
    SKIP_RETURN_CODE 77
    ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>")
add_test(
    NAME test_fortsym_python
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_fortsym_python.py)
set_tests_properties(
    test_fortsym_python
    PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>;FORTSYM_TEST_FC=${CMAKE_Fortran_COMPILER};FORTSYM_TEST_WORK=${CMAKE_CURRENT_BINARY_DIR}")
add_test(
    NAME test_fortsym_sympy
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_fortsym_sympy.py)
set_tests_properties(
    test_fortsym_sympy
    PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>")
add_test(
    NAME test_fortsym_zero_coefficient
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_fortsym_zero_coefficient.py)
set_tests_properties(
    test_fortsym_zero_coefficient
    PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>")
add_test(
    NAME test_fortsym_sympy_differential
    COMMAND
        ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/python/test_fortsym_sympy_differential.py)
set_tests_properties(
    test_fortsym_sympy_differential
    PROPERTIES
        SKIP_RETURN_CODE 77
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>")
add_test(
    NAME test_consumer_audit
    COMMAND
        ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/audit/test_consumer_audit.py)
set_tests_properties(
    test_consumer_audit
    PROPERTIES ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
add_test(
    NAME test_provenance
    COMMAND
        ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/provenance/test_check_provenance.py)
set_tests_properties(
    test_provenance
    PROPERTIES ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
add_test(
    NAME test_release_profile
    COMMAND
        ${Python3_EXECUTABLE}
        ${PROJECT_SOURCE_DIR}/scripts/check_release_profile.py
        ${PROJECT_SOURCE_DIR}/doc/release-profile.toml
        --metadata-only)
set_tests_properties(
    test_release_profile
    PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
add_test(
    NAME test_compatibility_profile
    COMMAND
        ${Python3_EXECUTABLE}
        ${PROJECT_SOURCE_DIR}/scripts/compatibility_profile.py
        ${PROJECT_SOURCE_DIR}/doc/release-profile.toml
        --format json)
set_tests_properties(
    test_compatibility_profile
    PROPERTIES
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})

fortsym_add_test(test_fortsym_lie calculus/test_fortsym_lie.f90)

fortsym_add_test(test_fortsym_cse_dag codegen/test_fortsym_cse_dag.f90)
set_tests_properties(test_fortsym_cse_dag PROPERTIES TIMEOUT 30)
fortsym_add_test(test_fortsym_optimize codegen/test_fortsym_optimize.f90)
fortsym_add_test(test_fortsym_cse_reciprocal codegen/test_fortsym_cse_reciprocal.f90)
foreach(_name IN ITEMS test_fortsym_cse_dag test_fortsym_cse_reciprocal)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
    set_tests_properties(${_name} PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/work/${_name}")
endforeach()

add_executable(generate_precision_family codegen/generate_precision_family.f90)
target_link_libraries(generate_precision_family PRIVATE fortsym)
add_custom_command(OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/symbolic_precision_family.f90
    COMMAND generate_precision_family
        ${CMAKE_CURRENT_BINARY_DIR}/symbolic_precision_family.f90
    COMMAND ${CMAKE_COMMAND} -E compare_files
        ${CMAKE_CURRENT_BINARY_DIR}/symbolic_precision_family.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/codegen/symbolic_precision_family.f90
    DEPENDS generate_precision_family codegen/symbolic_precision_family.f90 VERBATIM)
add_executable(test_precision_family codegen/test_precision_family.f90
    ${CMAKE_CURRENT_BINARY_DIR}/symbolic_precision_family.f90)
target_link_libraries(test_precision_family PRIVATE fortsym fortgen)
add_test(NAME test_precision_family COMMAND test_precision_family)

add_executable(test_external_assumptions engine/test_external_assumptions.f90)
target_link_libraries(test_external_assumptions PRIVATE fortsym)
add_test(NAME test_external_assumptions COMMAND test_external_assumptions)
set_tests_properties(test_external_assumptions PROPERTIES SKIP_RETURN_CODE 77)

add_executable(test_derivation_record derivation/test_derivation_record.f90)
target_link_libraries(test_derivation_record PRIVATE fortsym)
file(SHA256 ${CMAKE_CURRENT_SOURCE_DIR}/derivation/test_derivation_record.f90
    FORTSYM_DERIVATION_TEST_HASH)
add_test(NAME test_derivation_record COMMAND test_derivation_record
    ${CMAKE_CURRENT_BINARY_DIR}/native_derivation.py ${FORTSYM_DERIVATION_TEST_HASH})
add_test(NAME test_sympy_export COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/python/test_sympy_export.py $<TARGET_FILE:test_derivation_record>)
add_test(NAME test_sympy_export_roundtrip COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/python/test_derivation_replay.py)
set_tests_properties(test_sympy_export test_sympy_export_roundtrip PROPERTIES
    ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python;FORTSYM_LIBRARY=$<TARGET_FILE:fortsym>")
set_tests_properties(test_sympy_export_roundtrip PROPERTIES SKIP_RETURN_CODE 77)

# Compile and execute a tensor schedule emitted from FortSym expressions.
find_package(OpenMP REQUIRED COMPONENTS Fortran)
set(tensor_product ${CMAKE_CURRENT_BINARY_DIR}/tensor_apply.f90)
add_custom_command(OUTPUT ${tensor_product}
    COMMAND gen_tensor_apply fortran ${tensor_product} 2 1 0 0 64
    DEPENDS gen_tensor_apply VERBATIM)
add_executable(test_tensor_apply ../test_cmake/test_tensor_apply.f90 ${tensor_product})
target_link_libraries(test_tensor_apply PRIVATE OpenMP::OpenMP_Fortran)
add_test(NAME test_tensor_apply COMMAND test_tensor_apply)

fortsym_add_test(test_fortsym_real_stages codegen/test_fortsym_real_stages.f90)
target_link_libraries(test_fortsym_real_stages PRIVATE fortgen)
configure_file(codegen/test_real_stages_compiled.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_real_stages_compiled.f90 COPYONLY)
add_custom_command(OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.f90
    ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.cuh
    COMMAND $<TARGET_FILE:test_fortsym_real_stages>
        ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.f90
        ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.cuh
    DEPENDS test_fortsym_real_stages VERBATIM)
add_executable(test_real_stages_compiled
    ${CMAKE_CURRENT_BINARY_DIR}/test_real_stages_compiled.f90
    ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.f90)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(test_real_stages_compiled PRIVATE -fno-fast-math -ffp-contract=off)
endif()
add_test(NAME test_real_stages_compiled COMMAND test_real_stages_compiled)

configure_file(codegen/test_real_stages_host.cpp.in
    ${CMAKE_CURRENT_BINARY_DIR}/test_real_stages_host.cpp COPYONLY)
add_executable(test_real_stages_host ${CMAKE_CURRENT_BINARY_DIR}/test_real_stages_host.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/real_stages_fixture.cuh)
target_include_directories(test_real_stages_host PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(test_real_stages_host PRIVATE -fno-fast-math -ffp-contract=off)
endif()
add_test(NAME test_real_stages_host COMMAND test_real_stages_host)
