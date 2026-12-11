# Copyright (c) 2025 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

cmake_minimum_required(VERSION 3.7)
if(${CMAKE_VERSION} VERSION_LESS 3.12)
   cmake_policy(VERSION ${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION})
endif()

project(example_hs015 LANGUAGES C)

# compile options
if (MSVC)
   add_compile_options("$<$<COMPILE_LANGUAGE:C>:/utf-8>")
else()
   set(CMAKE_CXX_FLAGS "-Wall -Wextra -Wnon-virtual-dtor -pedantic -Wunused-value -Wconversion")
   set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG") # disable asserts
endif()
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
   SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wmaybe-uninitialized")
endif()

find_library(UNO REQUIRED)
add_executable(example_hs015 example_hs015.c)

# box-constrained LP solved by Uno's own box LP solver: requires no third-party solver
add_executable(example_box_lp example_box_lp.c)

# link the math library (not on MSVC, where it is part of the C runtime) and Uno
get_filename_component(UNO_DIRECTORY ${UNO} DIRECTORY)
foreach(example example_hs015 example_box_lp)
   if(MSVC)
      target_link_libraries(${example} PUBLIC ${UNO})
   else()
      target_link_libraries(${example} PUBLIC m ${UNO})
   endif()
   target_include_directories(${example} SYSTEM PUBLIC ${UNO_DIRECTORY}/../include)
endforeach()
# optional run with HiGHS as LP solver (requires Uno built with HiGHS)
option(UNO_EXAMPLE_HIGHS "Run hs015 with HiGHS as LP solver" OFF)
if(UNO_EXAMPLE_HIGHS)
   target_compile_definitions(example_hs015 PRIVATE UNO_EXAMPLE_HIGHS)
endif()
