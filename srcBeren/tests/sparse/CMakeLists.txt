add_executable(sparse main.cpp)
target_link_libraries(sparse PRIVATE utils beren_runtime beren_test_mpi)
install(TARGETS sparse DESTINATION ${BIN_PATH})
