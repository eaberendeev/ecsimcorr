add_executable(lmat2_assembly main.cpp)
target_link_libraries(lmat2_assembly PRIVATE simulation particles utils beren_runtime configuration beren_test_mpi)
install(TARGETS lmat2_assembly DESTINATION ${BIN_PATH})
