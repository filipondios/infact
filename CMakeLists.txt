cmake_minimum_required(VERSION 3.23)
project(lenstra VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(LENSTRA_WERROR "Treat compiler warnings as errors" OFF)
option(LENSTRA_SANITIZE "Build with AddressSanitizer + UndefinedBehaviorSanitizer" OFF)
option(LENSTRA_TSAN "Build with ThreadSanitizer" OFF)

if(LENSTRA_SANITIZE AND LENSTRA_TSAN)
  message(FATAL_ERROR "LENSTRA_SANITIZE (ASan+UBSan) and LENSTRA_TSAN are mutually exclusive")
endif()

# Supported compilers: GCC >= 13, Clang >= 17 (Linux). MSVC is out of scope.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 13)
  message(FATAL_ERROR "GCC >= 13 is required (found ${CMAKE_CXX_COMPILER_VERSION})")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 17)
  message(FATAL_ERROR "Clang >= 17 is required (found ${CMAKE_CXX_COMPILER_VERSION})")
elseif(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  message(WARNING "Unsupported compiler ${CMAKE_CXX_COMPILER_ID}: only GCC >= 13 and Clang >= 17 are supported")
endif()

find_package(gmp REQUIRED)      # target gmp::gmpxx (Conan: gmp/*:enable_cxx=True)
find_package(CLI11 REQUIRED)    # target CLI11::CLI11

# Flags shared by every lenstra target (warnings, sanitizers).
add_library(lenstra_options INTERFACE)
target_compile_features(lenstra_options INTERFACE cxx_std_20)
target_compile_options(lenstra_options INTERFACE
  -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
if(LENSTRA_WERROR)
  target_compile_options(lenstra_options INTERFACE -Werror)
endif()
if(LENSTRA_SANITIZE)
  target_compile_options(lenstra_options INTERFACE
    -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer)
  target_link_options(lenstra_options INTERFACE -fsanitize=address,undefined)
endif()
if(LENSTRA_TSAN)
  target_compile_options(lenstra_options INTERFACE -fsanitize=thread -fno-omit-frame-pointer)
  target_link_options(lenstra_options INTERFACE -fsanitize=thread)
endif()

# One source per header. Each file belongs to a single task group.
add_library(lenstra_core STATIC
  src/primality.cpp        # T1.1
  src/curve.cpp            # T1.2
  src/trial_division.cpp   # T1.3
  src/rho.cpp              # T1.3
  src/ecm.cpp              # T1.3
  src/montgomery.cpp       # T3.4
  src/rng.cpp              # T1.3
  src/perfect_power.cpp    # T2.4
  src/cli.cpp              # T1.4
  src/format.cpp           # T1.4
  src/factor.cpp           # T1.6
)
target_include_directories(lenstra_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lenstra_core PUBLIC cxx_std_20)
target_link_libraries(lenstra_core PUBLIC gmp::gmpxx lenstra_options PRIVATE CLI11::CLI11)

add_executable(lenstra apps/main.cpp)
target_link_libraries(lenstra PRIVATE lenstra_core)

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
endif()
