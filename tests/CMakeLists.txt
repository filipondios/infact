find_package(Catch2 3 REQUIRED)
include(Catch)

# Every task group adds its own tests/test_<module>.cpp; no list to edit.
file(GLOB LENSTRA_TEST_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/test_*.cpp)

add_executable(lenstra_tests ${LENSTRA_TEST_SOURCES})
target_include_directories(lenstra_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(lenstra_tests PRIVATE lenstra_core Catch2::Catch2WithMain)
target_compile_definitions(lenstra_tests PRIVATE
  LENSTRA_FIXTURES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures"
  LENSTRA_BINARY="$<TARGET_FILE:lenstra>")

catch_discover_tests(lenstra_tests)
