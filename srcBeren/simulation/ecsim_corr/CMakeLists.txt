target_sources(simulation PRIVATE
    simulation_ecsim_corr.cpp
    algorithms_ecsim_corr.cpp
)

if(ENABLE_CUDA)
    target_sources(simulation PRIVATE cuda/cuda_trajectory.cpp cuda/cuda_trajectory.cu)
endif()
