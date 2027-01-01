add_library(utils OBJECT
    field_halo.cpp
    sparse.cpp
    util.cpp
    voxel_traversal.cpp
)
target_link_libraries(utils PUBLIC beren_core beren_eigen beren_runtime beren_mpi)
