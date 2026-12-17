# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# Consumer of the installed CMake package of Uno (find_package + Uno::uno), used by CI.
# The C++ language is enabled because the static library of Uno needs the C++ linker and runtime.

cmake_minimum_required(VERSION 3.12)
project(uno_package_consumer LANGUAGES C CXX)

set(UNO_TARGET "Uno::uno" CACHE STRING "Uno target to link against (Uno::uno, Uno::uno_static or Uno::uno_shared)")

# the major version required is that of the sources (the CMake package is compatible within a major version)
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/../../../interfaces/C/Uno_C_API.h UNO_VERSION_LINE REGEX "#define UNO_VERSION_MAJOR")
string(REGEX MATCH "[0-9]+" UNO_REQUIRED_VERSION "${UNO_VERSION_LINE}")
find_package(Uno ${UNO_REQUIRED_VERSION} REQUIRED CONFIG)
message(STATUS "Found Uno ${Uno_VERSION} in ${Uno_DIR}")

add_executable(tests_hs015 ${CMAKE_CURRENT_SOURCE_DIR}/../tests_hs015.c)
target_link_libraries(tests_hs015 PRIVATE ${UNO_TARGET})
if(NOT WIN32)
   target_link_libraries(tests_hs015 PRIVATE m)
endif()
