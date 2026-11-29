add_executable(parse_fuzzer parse_fuzzer.cpp)
target_link_libraries(parse_fuzzer PRIVATE lenstra_core)
target_compile_options(parse_fuzzer PRIVATE -fsanitize=fuzzer)
target_link_options(parse_fuzzer PRIVATE -fsanitize=fuzzer)
