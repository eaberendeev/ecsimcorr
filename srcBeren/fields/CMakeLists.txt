add_library(fields OBJECT
    maxwell_operators.cpp
    field_boundaries.cpp
    Coil.cpp
    Damping.cpp
    external_fieldsE.cpp
    external_fieldsB.cpp
    solverSLE.cpp
    corrector_solver.cpp
)
target_link_libraries(fields PUBLIC beren_grid utils)
