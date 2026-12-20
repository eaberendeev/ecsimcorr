target_sources(simulation PRIVATE
    algorithms_ecsim.cpp
    simulation_ecsim.cpp
    simulation_ecsim_base.cpp
    field_system.cpp
    field_smoothing.cpp
    response/response.cpp
    response/response_kernels.cpp
)

if(ENABLE_CUDA)
    target_sources(simulation PRIVATE cuda/cuda_response.cu cuda/cuda_field_solver.cu
        cuda/cuda_particle_push.cpp cuda/cuda_particle_push.cu cuda/cuda_resident.cu)
    target_compile_definitions(simulation PRIVATE BEREN_ENABLE_CUDA)
    target_include_directories(simulation SYSTEM PRIVATE ${PROJECT_SOURCE_DIR}/3rd_party/amgcl)
    target_link_libraries(simulation PRIVATE CUDA::cudart CUDA::cusparse)
    if(TARGET CUDA::cufft)
        target_compile_definitions(simulation PRIVATE BEREN_CUDA_CUFFT)
        target_link_libraries(simulation PRIVATE CUDA::cufft)
    endif()
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set_source_files_properties(response/response_kernels.cpp TARGET_DIRECTORY simulation
        PROPERTIES COMPILE_FLAGS "-Ofast -funroll-loops")
endif()
