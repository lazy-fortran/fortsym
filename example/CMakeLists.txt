# Worked examples. They are also registered as CTest execution tests in
# test/CMakeLists.txt, so the derivations cannot silently rot.
add_executable(example_workflow example_workflow.f90)
target_link_libraries(example_workflow PRIVATE fortsym)

add_executable(example_de_sitter example_de_sitter.f90)
target_link_libraries(example_de_sitter PRIVATE fortsym)

add_executable(example_gps_newtonian_limit example_gps_newtonian_limit.f90)
target_link_libraries(example_gps_newtonian_limit PRIVATE fortsym)

add_executable(example_pseudo_riemannian example_pseudo_riemannian.f90)
target_link_libraries(example_pseudo_riemannian PRIVATE fortsym)

add_executable(example_magnetic_flux_coordinates
    example_magnetic_flux_coordinates.f90)
target_link_libraries(example_magnetic_flux_coordinates PRIVATE fortsym)

add_executable(example_nonorthogonal_flux_coordinates
    example_nonorthogonal_flux_coordinates.f90)
target_link_libraries(example_nonorthogonal_flux_coordinates PRIVATE fortsym)

add_executable(example_boozer_coordinates example_boozer_coordinates.f90)
target_link_libraries(example_boozer_coordinates PRIVATE fortsym)

add_executable(example_spherical_coordinates example_spherical_coordinates.f90)
target_link_libraries(example_spherical_coordinates PRIVATE fortsym)

add_executable(example_cylindrical_coordinates example_cylindrical_coordinates.f90)
target_link_libraries(example_cylindrical_coordinates PRIVATE fortsym)

add_executable(example_cylindrical_fourier example_cylindrical_fourier.f90)
target_link_libraries(example_cylindrical_fourier PRIVATE fortsym)

add_executable(example_fourier_weak_form example_fourier_weak_form.f90)
target_link_libraries(example_fourier_weak_form PRIVATE fortsym)

add_executable(example_fourier_constitutive_density
    example_fourier_constitutive_density.f90)
target_link_libraries(example_fourier_constitutive_density PRIVATE fortsym)

add_executable(example_killing_vectors example_killing_vectors.f90)
target_link_libraries(example_killing_vectors PRIVATE fortsym)

add_executable(example_2d_spacetime_forms example_2d_spacetime_forms.f90)
target_link_libraries(example_2d_spacetime_forms PRIVATE fortsym)

add_executable(example_spacetime_tensor_calculus example_spacetime_tensor_calculus.f90)
target_link_libraries(example_spacetime_tensor_calculus PRIVATE fortsym)

add_executable(example_certificate_matrix example_certificate_matrix.f90)
target_link_libraries(example_certificate_matrix PRIVATE fortsym)

add_executable(example_certificate_advection_diffusion
    example_certificate_advection_diffusion.f90)
target_link_libraries(example_certificate_advection_diffusion PRIVATE fortsym)

# Programs whose source and output the documentation pages show.
foreach(_doc IN ITEMS doc_quickstart doc_gotchas doc_basics doc_simplify
        doc_calculus doc_solvers doc_matrices doc_derivatives doc_zero_test
        doc_geometry doc_codegen doc_codegen_coulomb doc_plot)
    add_executable(${_doc} ${_doc}.f90)
    target_link_libraries(${_doc} PRIVATE fortsym)
endforeach()
