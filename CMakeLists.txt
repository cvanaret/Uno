# Copyright (c) 2018-2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

cmake_minimum_required(VERSION 3.12)

# define the project
project(Uno VERSION 3.0.1
        DESCRIPTION "Uno (Unifying Nonlinear Optimization)"
        LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 17)

# ======================
# Options
# ======================

option(BUILD_STATIC_LIBS "Build using static libraries" ON)
option(BUILD_SHARED_LIBS "Build using shared libraries" OFF)
option(ENABLE_TESTS "Build unit tests" OFF)
option(UNO_PYBIND11_DETAILED_ERRORS "Verbose pybind11 type-conversion error messages" OFF)
option(USE_OPENMP "Build with OpenMP support" ON)
option(UNO_WARNINGS_AS_ERRORS "Treat compiler warnings as errors in Uno's own code (not in third-party code)" OFF)

if(NOT BUILD_STATIC_LIBS AND NOT BUILD_SHARED_LIBS)
   message(FATAL_ERROR "At least one of BUILD_SHARED_LIBS or BUILD_STATIC_LIBS must be ON.")
endif()

# use Fortran compiler for name mangling
enable_language(Fortran)
include(FortranCInterface)
FortranCInterface_HEADER(${CMAKE_BINARY_DIR}/include/fortran_interface.h
        MACRO_NAMESPACE "FC_"
        SYMBOL_NAMESPACE "FC_")

# compile options
if (MSVC)
   add_compile_options("$<$<COMPILE_LANGUAGE:C>:/utf-8>")
   add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:/utf-8>")
   # https://github.com/google/googletest/tree/main/googletest#visual-studio-dynamic-vs-static-runtimes
else()
   add_compile_options(-Wall -Wextra "$<$<COMPILE_LANGUAGE:CXX>:-Wnon-virtual-dtor>" -pedantic -Wunused-value -Wconversion)
   set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG") # disable asserts
endif()
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
   SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wmaybe-uninitialized")
endif()

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake ${CMAKE_CURRENT_SOURCE_DIR}/cmake-library/finders)

# ======================
# Core targets
# ======================

# compile the Uno source files once, whatever the compilation type is (static or shared)
add_library(compiled_uno_files OBJECT)
set_property(TARGET compiled_uno_files PROPERTY POSITION_INDEPENDENT_CODE ON)
# the functions of the C API (marked UNO_API in Uno_C_API.h) are the only symbols exported by the shared library: the
# C++ internals are hidden (ELF/Mach-O), and only the C API is exported from uno.dll (Windows).
# The in-tree executables that use the C++ internals (run_unotest, uno_ampl) link the object files, not the library
set_target_properties(compiled_uno_files PROPERTIES C_VISIBILITY_PRESET hidden CXX_VISIBILITY_PRESET hidden
   VISIBILITY_INLINES_HIDDEN ON)
target_compile_definitions(compiled_uno_files PRIVATE UNO_BUILDING_LIBRARY)
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
   target_compile_definitions(compiled_uno_files PUBLIC _GLIBCXX_USE_CXX11_ABI=1) # C++ ABI
endif()

add_library(uno_dependencies INTERFACE)
target_include_directories(uno_dependencies INTERFACE
   ${CMAKE_CURRENT_SOURCE_DIR}/uno
   ${CMAKE_BINARY_DIR}/include
)

if(ENABLE_TESTS)
   add_executable(run_unotest EXCLUDE_FROM_ALL)
endif()

# warnings as errors, only for Uno's own code: third-party code (e.g. GoogleTest) is not affected
if(UNO_WARNINGS_AS_ERRORS)
   set(UNO_WERROR_FLAG $<IF:$<CXX_COMPILER_ID:MSVC>,/WX,-Werror>)
   target_compile_options(compiled_uno_files PRIVATE ${UNO_WERROR_FLAG})
   if(ENABLE_TESTS)
      target_compile_options(run_unotest PRIVATE ${UNO_WERROR_FLAG})
   endif()
endif()

# ======================
# Sources
# ======================

file(GLOB UNO_SOURCE_FILES CONFIGURE_DEPENDS
   interfaces/C/Uno_C_API.cpp
   uno/Uno.cpp
   uno/ingredients/constraint_relaxation_strategies/*.cpp
   uno/ingredients/constraint_relaxation_strategies/relaxed_problems/*.cpp
   uno/ingredients/globalization_mechanisms/*.cpp
   uno/ingredients/globalization_strategies/*.cpp
   uno/ingredients/globalization_strategies/switching_methods/*.cpp
   uno/ingredients/globalization_strategies/switching_methods/filter_methods/*.cpp
   uno/ingredients/globalization_strategies/switching_methods/filter_methods/filters/*.cpp
   uno/ingredients/globalization_strategies/switching_methods/funnel_methods/*.cpp
   uno/ingredients/hessian_models/*.cpp
   uno/ingredients/hessian_models/quasi_newton/*.cpp
   uno/ingredients/hessian_models/quasi_newton/direct/*.cpp
   uno/ingredients/hessian_models/quasi_newton/inverse/*.cpp
   uno/ingredients/inequality_handling_methods/*.cpp
   uno/ingredients/inequality_handling_methods/interior_point_methods/*.cpp
   uno/ingredients/inequality_handling_methods/interior_point_methods/barrier_problems/*.cpp
   uno/ingredients/inertia_correction_strategies/*.cpp
   uno/ingredients/subproblem/*.cpp
   uno/ingredients/subproblem_solvers/*.cpp
   uno/model/*.cpp
   uno/optimization/*.cpp
   uno/options/*.cpp
   uno/tools/*.cpp
)
target_sources(compiled_uno_files PRIVATE ${UNO_SOURCE_FILES})

file(GLOB TESTS CONFIGURE_DEPENDS
   unotest/unotest.cpp
   unotest/functional_tests/BacktrackingTerminationTests.cpp
   unotest/functional_tests/InnerLoopTimeLimitTests.cpp
   unotest/functional_tests/FixedVariableMultipliersTests.cpp
   unotest/functional_tests/UserTerminationFixedVariablesTests.cpp
   unotest/functional_tests/PreprocessingResidualTests.cpp
   unotest/functional_tests/SecondLevelRestorationTests.cpp
   unotest/functional_tests/SoftRestorationTests.cpp
   unotest/functional_tests/BarrierProblemTests.cpp
   unotest/functional_tests/BLASTests.cpp
   unotest/functional_tests/CAPICallbackSignatureTests.cpp
   unotest/functional_tests/CAPICallbackTests.cpp
   unotest/functional_tests/CAPIInitialDualSignTests.cpp
   unotest/functional_tests/CAPIDuplicateJacobianTests.cpp
   unotest/functional_tests/CAPIHandleTests.cpp
   unotest/functional_tests/CAPIModelTests.cpp
   unotest/functional_tests/CAPIModelLifetimeTests.cpp
   unotest/functional_tests/CAPIResultSizeTests.cpp
   unotest/functional_tests/CAPIOptionsTests.cpp
   unotest/functional_tests/CAPILoggerTests.cpp
   unotest/functional_tests/CAPIStatusCodeTests.cpp
   unotest/functional_tests/CAPIResultTests.cpp
   unotest/functional_tests/BoundRelaxationTests.cpp
   unotest/functional_tests/BoundRelaxationScalingTests.cpp
   unotest/functional_tests/DerivativeFailureAfterAcceptanceTests.cpp
   unotest/functional_tests/FinalEvaluationTests.cpp
   unotest/functional_tests/InitialPointPerturbationTests.cpp
   unotest/functional_tests/HessianOperatorOnlyTests.cpp
   unotest/functional_tests/InterruptTests.cpp
   # parameterized over the available linear solvers (no test instantiated if none is available)
   unotest/functional_tests/IterativeRefinementTests.cpp
   unotest/functional_tests/LAPACKTests.cpp
   unotest/functional_tests/LBFGSTests.cpp
   unotest/functional_tests/LSR1Tests.cpp
   unotest/functional_tests/NewtonSystemTests.cpp
   unotest/functional_tests/PostprocessingEvaluationsTests.cpp
   unotest/functional_tests/PreprocessingTests.cpp
   unotest/functional_tests/UserTerminationTests.cpp
   unotest/functional_tests/ScaledObjectiveWithFixedVariableTests.cpp
   unotest/functional_tests/SolveErrorBoundaryTests.cpp
   unotest/functional_tests/StagnationTests.cpp
   unotest/unit_tests/*.cpp
   unotest/C_header/*.c
)
if(ENABLE_TESTS)
   target_sources(run_unotest PRIVATE ${TESTS})
endif()

# ======================
# Helper function
# ======================

# function that links an existing library to Uno
function(link_to_uno library_name library_path)
   target_link_libraries(uno_dependencies INTERFACE ${library_path})

   # add a preprocessor definition
   string(TOUPPER ${library_name} library_name_upper)
   target_compile_definitions(uno_dependencies INTERFACE HAS_${library_name_upper})

   # include the corresponding directory
   get_filename_component(directory ${library_path} DIRECTORY)
   target_include_directories(uno_dependencies SYSTEM INTERFACE ${directory})

   message(STATUS "Found ${library_name}")
endfunction()

# ======================
# Dependencies
# ======================

# HSL (MA27/MA57/MA86)
# runtime loading: don't link libhsl, dlopen it on first use and resolve MA27/MA57/MA86 by symbol name
# (see uno/ingredients/subproblem_solvers/HSL).
option(HSL_RUNTIME_LOADING "Load HSL (MA27/MA57/MA86) at runtime via dlopen instead of linking" OFF)
set(_compile_ma57 OFF)
set(_compile_ma27 OFF)
set(_compile_ma86 OFF)
if(HSL_RUNTIME_LOADING)
   # dlopen-based loading targets a shared libuno; a static-only build never links and
   # would silently accept unresolved HSL symbols. Require a shared build.
   if(NOT BUILD_SHARED_LIBS)
      message(FATAL_ERROR "HSL_RUNTIME_LOADING=ON requires a shared build. Set -DBUILD_SHARED_LIBS=ON.")
   endif()
   message(STATUS "HSL: runtime loading enabled (libhsl resolved via dlopen)")
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/HSL/HSLLoader.cpp)
   target_compile_definitions(uno_dependencies INTERFACE HAS_HSL HSL_RUNTIME_LOADING)
   target_link_libraries(uno_dependencies INTERFACE ${CMAKE_DL_LIBS})
   set(_compile_ma57 ON)
   set(_compile_ma27 ON)
   set(_compile_ma86 ON)
   if(ENABLE_TESTS)
      # stub HSL library (MA27 only) to test the runtime loading without the real libhsl
      add_library(uno_hsl_stub SHARED EXCLUDE_FROM_ALL unotest/hsl_stub/hsl_stub.c)
      add_dependencies(run_unotest uno_hsl_stub)
      target_sources(run_unotest PRIVATE unotest/functional_tests/HSLRuntimeLoadingTests.cpp
         unotest/functional_tests/HSLLoadAttemptsTests.cpp)
      target_compile_definitions(run_unotest PRIVATE UNO_TEST_HSL_STUB_PATH="$<TARGET_FILE:uno_hsl_stub>")
   endif()
else()
   find_library(HSL hsl)
   if(HSL)
      link_to_uno(hsl ${HSL})
      # the libHSL extensions (LIBHSL_isfunctional, LIBHSL_version) are optional: a shared libhsl may be hot-swapped
      # with a library that does not provide them (e.g. libcoinhsl), so they are looked up at runtime.
      # A static libhsl cannot be swapped: they are called directly if it provides them (checked at configure time)
      target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/HSL/LinkedHSL.cpp)
      # static or shared: guessed from the file name (auto), which is ambiguous for a .lib on MSVC (static library or
      # import library of a DLL, assumed). HSL_LINKING=static or shared overrides the guess
      set(HSL_LINKING "auto" CACHE STRING "How the libhsl given in HSL is linked: auto (from its file name), static or shared")
      set_property(CACHE HSL_LINKING PROPERTY STRINGS auto static shared)
      if(HSL_LINKING STREQUAL "auto")
         if(HSL MATCHES "\\.a$" AND NOT HSL MATCHES "\\.dll\\.a$")
            set(_hsl_is_static ON)
         else()
            set(_hsl_is_static OFF)
            if(HSL MATCHES "\\.lib$")
               message(STATUS "HSL: ${HSL} is assumed to be the import library of a DLL (set HSL_LINKING=static otherwise)")
            endif()
         endif()
      elseif(HSL_LINKING STREQUAL "static")
         set(_hsl_is_static ON)
      elseif(HSL_LINKING STREQUAL "shared")
         set(_hsl_is_static OFF)
      else()
         message(FATAL_ERROR "HSL_LINKING must be auto, static or shared (got \"${HSL_LINKING}\")")
      endif()
      if(_hsl_is_static)
         target_compile_definitions(compiled_uno_files PRIVATE HSL_STATIC_LINKING)
         # whether the static library provides the libHSL extensions (a static libcoinhsl does not): a program is
         # linked against it, first with an HSL routine only (the check is possible), then with the extensions. Only
         # the members of the archive that the program references are linked, with the Fortran runtime
         include(CheckCSourceCompiles)
         set(_hsl_check_libraries ${HSL})
         if(NOT MSVC)
            foreach(_directory ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
               list(APPEND _hsl_check_libraries "-L${_directory}")
            endforeach()
         endif()
         list(APPEND _hsl_check_libraries ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
         set(CMAKE_REQUIRED_INCLUDES ${CMAKE_BINARY_DIR}/include)
         set(CMAKE_REQUIRED_LIBRARIES ${_hsl_check_libraries})
         set(CMAKE_REQUIRED_QUIET ON)
         # checked again at each configuration (HSL may have changed)
         unset(UNO_HSL_STATIC_LINKS CACHE)
         unset(UNO_HSL_STATIC_HAS_EXTENSIONS CACHE)
         check_c_source_compiles("
            #include \"fortran_interface.h\"
            void FC_GLOBAL(ma27id, MA27ID)(int* icntl, double* cntl);
            int main(void) { FC_GLOBAL(ma27id, MA27ID)(0, 0); return 0; }" UNO_HSL_STATIC_LINKS)
         check_c_source_compiles("
            #include <stdbool.h>
            #include \"fortran_interface.h\"
            void FC_GLOBAL(ma27id, MA27ID)(int* icntl, double* cntl);
            bool LIBHSL_isfunctional(void);
            void LIBHSL_version(int* major, int* minor, int* patch);
            int main(void) { int a, b, c; FC_GLOBAL(ma27id, MA27ID)(0, 0); LIBHSL_version(&a, &b, &c); return LIBHSL_isfunctional() ? 0 : 1; }"
            UNO_HSL_STATIC_HAS_EXTENSIONS)
         unset(CMAKE_REQUIRED_INCLUDES)
         unset(CMAKE_REQUIRED_LIBRARIES)
         unset(CMAKE_REQUIRED_QUIET)
         if(UNO_HSL_STATIC_LINKS AND NOT UNO_HSL_STATIC_HAS_EXTENSIONS)
            message(STATUS "HSL: static ${HSL} without the libHSL extensions (e.g. CoinHSL): assumed to provide the HSL routines")
            target_compile_definitions(compiled_uno_files PRIVATE HSL_STATIC_WITHOUT_EXTENSIONS)
         elseif(UNO_HSL_STATIC_LINKS)
            message(STATUS "HSL: static ${HSL}: LIBHSL_isfunctional and LIBHSL_version are called directly")
         else()
            message(STATUS "HSL: static ${HSL}: could not link a test program, assumed to provide LIBHSL_isfunctional and LIBHSL_version")
         endif()
      else()
         message(STATUS "HSL: shared ${HSL}: LIBHSL_isfunctional and LIBHSL_version are optional, looked up at runtime")
         target_link_libraries(uno_dependencies INTERFACE ${CMAKE_DL_LIBS})
      endif()
      set(_compile_ma57 ON)
      set(_compile_ma27 ON)
      set(_compile_ma86 ON)
   else()
      find_library(MA57 ma57)
      if(MA57)
         link_to_uno(ma57 ${MA57})
         set(_compile_ma57 ON)
      endif()
      find_library(MA27 ma27)
      if(MA27)
         link_to_uno(ma27 ${MA27})
         set(_compile_ma27 ON)
      endif()
      find_library(MA86 ma86)
      if(MA86)
         link_to_uno(ma86 ${MA86})
         set(_compile_ma86 ON)
      endif()
   endif()
endif()
if(_compile_ma57)
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/MA57/MA57Solver.cpp)
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/MA57SolverTests.cpp)
   endif()
endif()
if(_compile_ma27)
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/MA27/MA27Solver.cpp)
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/MA27SolverTests.cpp)
   endif()
endif()
if(_compile_ma86)
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/MA86/MA86Solver.cpp)
   target_compile_definitions(uno_dependencies INTERFACE HAS_MA86)
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/MA86SolverTests.cpp)
   endif()
endif()

# BQPD
find_library(BQPD bqpd)
if(BQPD)
   link_to_uno(bqpd ${BQPD})
   target_sources(compiled_uno_files PRIVATE
           uno/ingredients/subproblem_solvers/BQPD/BQPDSolver.cpp
           uno/ingredients/subproblem_solvers/BQPD/BQPDQuadraticProgram.cpp)
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/BQPDSolverTests.cpp
         unotest/functional_tests/BQPDQuadraticProgramTests.cpp
         unotest/functional_tests/BQPDHessianErrorTests.cpp
         unotest/functional_tests/BQPDConcurrencyTests.cpp
         unotest/functional_tests/SQPPathTests.cpp
         unotest/functional_tests/TrustRegionFilterTheoryTests.cpp)
   endif()
endif()

# HiGHS
# an explicit -DHIGHS=<libs> (+ -DHIGHS_INCLUDE_DIR) takes precedence over the CMake package
if(NOT HIGHS)
   find_package(highs CONFIG QUIET)
endif()
if(NOT HIGHS AND TARGET highs::highs)
   # the exported target carries include dirs, highs_extras, BLAS::BLAS (set BLAS_LIBRARIES) and Threads
   target_link_libraries(uno_dependencies INTERFACE highs::highs)
   set(HIGHS highs::highs)
else()
   find_library(HIGHS highs)
   if(HIGHS)
      target_link_libraries(uno_dependencies INTERFACE ${HIGHS})
      target_include_directories(uno_dependencies SYSTEM INTERFACE ${HIGHS_INCLUDE_DIR})
   endif()
endif()
if(HIGHS)
   target_compile_definitions(uno_dependencies INTERFACE HAS_HIGHS)

   target_sources(compiled_uno_files PRIVATE
           uno/ingredients/subproblem_solvers/HiGHS/HiGHSSolver.cpp
           uno/ingredients/subproblem_solvers/HiGHS/HiGHSQuadraticProgram.cpp)
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/HiGHSSolverTests.cpp
         unotest/functional_tests/HiGHSSQPTests.cpp)
   endif()

   message(STATUS "Found HIGHS")

   # HiPO: optional sparse symmetric indefinite linear solver that ships inside libhighs when HiGHS is
   # built with HiPO. It cannot be auto-detected reliably (HiGHS does not install the FactorHighs C API
   # header, and HConfig.h defines HIPO even in HiGHS builds that do not expose the FactorHighs C API),
   # so it is enabled explicitly with -DHIGHS_WITH_HIPO=ON. The C API header is vendored in Uno
   # (uno/ingredients/subproblem_solvers/HiPO/FactorHighs_c_api.h); the FactorHighs_* symbols are
   # resolved from the linked libhighs.
   option(HIGHS_WITH_HIPO "Enable the HiPO linear solver (requires a HiGHS built with HiPO support)" OFF)
   if(HIGHS_WITH_HIPO)
      target_compile_definitions(uno_dependencies INTERFACE HAS_HIPO)
      target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/HiPO/HiPOSolver.cpp)
      if(ENABLE_TESTS)
         target_sources(run_unotest PRIVATE unotest/functional_tests/HiPOSolverTests.cpp)
      endif()
      message(STATUS "HiPO linear solver enabled (HIGHS_WITH_HIPO=ON)")
   endif()
endif()

# MUMPS
find_package(MUMPS)
if(MUMPS_LIBRARY)
   target_link_libraries(uno_dependencies INTERFACE ${MUMPS_LIBRARY} ${MUMPS_COMMON_LIBRARY} ${MUMPS_PORD_LIBRARY})
   target_compile_definitions(uno_dependencies INTERFACE HAS_MUMPS)

   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/MUMPS/MUMPSSolver.cpp)
   target_include_directories(uno_dependencies SYSTEM INTERFACE ${MUMPS_INCLUDE_DIR})
   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/MUMPSSolverTests.cpp)
   endif()

   if(NOT MUMPS_MPISEQ_LIBRARY) # parallel
      find_package(MPI REQUIRED)
      target_link_libraries(uno_dependencies INTERFACE MPI::MPI_CXX MPI::MPI_Fortran)
      target_compile_definitions(uno_dependencies INTERFACE HAS_MPI MUMPS_PARALLEL)

      find_package(BLACS REQUIRED)
      target_link_libraries(uno_dependencies INTERFACE ${BLACS_LIBRARY})
      target_include_directories(uno_dependencies SYSTEM INTERFACE ${BLACS_INCLUDE_DIRS})

      find_package(ScaLAPACK REQUIRED)
      target_link_libraries(uno_dependencies INTERFACE ${ScaLAPACK_LIBRARY})
      target_include_directories(uno_dependencies SYSTEM INTERFACE ${ScaLAPACK_INCLUDE_DIRS})
   else()
      # link dummy parallel library (provided by MUMPS distribution)
      link_to_uno(MUMPS_MPISEQ_LIBRARY ${MUMPS_MPISEQ_LIBRARY})
   endif()

   find_package(METIS REQUIRED)
   target_link_libraries(uno_dependencies INTERFACE ${METIS_LIBRARY})
   target_include_directories(uno_dependencies SYSTEM INTERFACE ${METIS_INCLUDE_DIRS})

   if(USE_OPENMP)
      find_package(OpenMP REQUIRED)
      target_link_libraries(uno_dependencies INTERFACE OpenMP::OpenMP_CXX)
   endif()

   message(STATUS "Found MUMPS")
endif()

# SPRAL SSIDS
find_library(SPRAL NAMES spral)
if(SPRAL)
   target_link_libraries(uno_dependencies INTERFACE ${SPRAL})
   target_compile_definitions(uno_dependencies INTERFACE HAS_SPRAL)

   target_include_directories(uno_dependencies SYSTEM INTERFACE ${SPRAL_INCLUDE_DIR})
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/SSIDS/SSIDSSolver.cpp)

   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/SSIDSSolverTests.cpp)
   endif()

   if(USE_OPENMP)
      find_package(OpenMP REQUIRED)
      target_link_libraries(uno_dependencies INTERFACE OpenMP::OpenMP_CXX)
   endif()

   message(STATUS "Found SPRAL")
endif()

# smf
find_library(SMF NAMES smf_c)
find_path(SMF_INCLUDE_DIR NAMES smf/smf_c.h)
if(SMF AND SMF_INCLUDE_DIR)
   target_link_libraries(uno_dependencies INTERFACE ${SMF})
   # libsmf_c is a shared library: the installed libuno, uno_ampl and unopy keep the path to it in their rpath (on
   # Linux) once the install step has stripped the build rpath. Not when cross-compiling (e.g. BinaryBuilder), where
   # the library is found through the JLL dependencies
   if(NOT CMAKE_CROSSCOMPILING AND NOT WIN32 AND NOT APPLE)
      get_filename_component(SMF_LIBRARY_DIRECTORY ${SMF} DIRECTORY)
      list(APPEND CMAKE_INSTALL_RPATH ${SMF_LIBRARY_DIRECTORY})
   endif()
   target_compile_definitions(uno_dependencies INTERFACE HAS_SMF)

   target_include_directories(uno_dependencies SYSTEM INTERFACE ${SMF_INCLUDE_DIR})
   target_sources(compiled_uno_files PRIVATE uno/ingredients/subproblem_solvers/SMF/SMFSolver.cpp)

   if(ENABLE_TESTS)
      target_sources(run_unotest PRIVATE unotest/functional_tests/SMFSolverTests.cpp)
   endif()

   message(STATUS "Found smf")
endif()

# METIS
find_library(METIS metis)
if(METIS)
   link_to_uno(metis ${METIS})
endif()

# helper function: resolve a mixed list of -lflags and relative paths to absolute paths
function(resolve_library_paths input_list output_list)
   set(result)
   foreach(entry IN LISTS ${input_list})
      if(entry MATCHES "^-l")
         list(APPEND result "${entry}")
      else()
         get_filename_component(absolute_entry "${entry}" ABSOLUTE)
         list(APPEND result "${absolute_entry}")
      endif()
   endforeach()
   set(${output_list} "${result}" PARENT_SCOPE)
endfunction()

# LAPACK
if(LAPACK_LIBRARIES)
   resolve_library_paths(LAPACK_LIBRARIES ABSOLUTE_LAPACK_LIBRARIES)
   target_link_libraries(uno_dependencies INTERFACE ${ABSOLUTE_LAPACK_LIBRARIES})
else()
   find_package(LAPACK REQUIRED)
   target_link_libraries(uno_dependencies INTERFACE LAPACK::LAPACK)
endif()

# BLAS
if(BLAS_LIBRARIES)
   resolve_library_paths(BLAS_LIBRARIES ABSOLUTE_BLAS_LIBRARIES)
   target_link_libraries(uno_dependencies INTERFACE ${ABSOLUTE_BLAS_LIBRARIES})
else()
   find_package(BLAS REQUIRED)
   target_link_libraries(uno_dependencies INTERFACE BLAS::BLAS)
endif()

# additional libraries to link against
set(AUXILIARY_LIBRARIES "" CACHE STRING "Additional libraries to link against")
if(AUXILIARY_LIBRARIES)
   resolve_library_paths(AUXILIARY_LIBRARIES ABSOLUTE_AUXILIARY_LIBRARIES)
   target_link_libraries(uno_dependencies INTERFACE ${ABSOLUTE_AUXILIARY_LIBRARIES})
endif()

# ======================
# Link core
# ======================

# Fortran runtime (filtered for Apple architectures) even when static libraries are linked
set(FORTRAN_LIBS ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
if(APPLE)
   list(REMOVE_ITEM FORTRAN_LIBS gcc)
   list(REMOVE_ITEM FORTRAN_LIBS emutls_w)
   list(REMOVE_ITEM FORTRAN_LIBS heapt_w)
endif()
target_link_libraries(uno_dependencies INTERFACE ${FORTRAN_LIBS})
# the Fortran runtime libraries are linked by name, but Uno's libraries and executables are linked by the C++ compiler,
# which may not search the Fortran compiler's directories. This is the case for flang (FortranRuntime and FortranDecimal
# live in the LLVM installation, e.g. /usr/lib/llvm-20/lib, which clang++ does not search).
if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang" AND CMAKE_VERSION VERSION_GREATER_EQUAL 3.13)
   target_link_directories(uno_dependencies INTERFACE ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
endif()

target_link_libraries(compiled_uno_files PUBLIC uno_dependencies)

# ======================
# Final libraries
# ======================

set(UNO_PUBLIC_HEADERS
   interfaces/C/Uno_C_API.h
   interfaces/C/uno_int.h
   interfaces/Fortran/uno_c.f90
   interfaces/Fortran/uno_fortran.f90
)

include(GNUInstallDirs)  # ensures CMAKE_INSTALL_INCLUDEDIR is set to "include"

# uno_dependencies (Uno's own include directories, HAS_* definitions, dependency libraries) is only used to build Uno:
# it is not part of the installed CMake package (see "CMake package" below). An installed library only exposes the
# public headers, plus, for the static library, the libraries Uno depends on.
get_target_property(UNO_DEPENDENCY_LIBRARIES uno_dependencies INTERFACE_LINK_LIBRARIES)
if(NOT UNO_DEPENDENCY_LIBRARIES)
   set(UNO_DEPENDENCY_LIBRARIES "")
endif()
get_target_property(UNO_DEPENDENCY_LINK_DIRECTORIES uno_dependencies INTERFACE_LINK_DIRECTORIES)
if(NOT UNO_DEPENDENCY_LINK_DIRECTORIES)
   set(UNO_DEPENDENCY_LINK_DIRECTORIES "")
endif()

if(BUILD_STATIC_LIBS)
   add_library(uno_static STATIC $<TARGET_OBJECTS:compiled_uno_files>)
   target_link_libraries(uno_static PUBLIC $<BUILD_INTERFACE:uno_dependencies>)
   # a consumer of the installed static library must also link the libraries Uno depends on
   foreach(library IN LISTS UNO_DEPENDENCY_LIBRARIES)
      target_link_libraries(uno_static INTERFACE $<INSTALL_INTERFACE:${library}>)
   endforeach()
   if(UNO_DEPENDENCY_LINK_DIRECTORIES)
      foreach(directory IN LISTS UNO_DEPENDENCY_LINK_DIRECTORIES)
         target_link_directories(uno_static INTERFACE $<INSTALL_INTERFACE:${directory}>)
      endforeach()
   endif()
   target_include_directories(uno_static INTERFACE $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
   set_target_properties(uno_static PROPERTIES OUTPUT_NAME "uno" POSITION_INDEPENDENT_CODE ON)
   set_target_properties(uno_static PROPERTIES PUBLIC_HEADER "${UNO_PUBLIC_HEADERS}")
endif()

# the version in the C header (that a program compiled against Uno sees) must be the version of the library: the
# SOVERSION of the shared library is derived from the latter
file(READ ${CMAKE_CURRENT_SOURCE_DIR}/interfaces/C/Uno_C_API.h UNO_C_API_HEADER)
foreach(component MAJOR MINOR PATCH)
   string(REGEX MATCH "#define[ \t]+UNO_VERSION_${component}[ \t]+([0-9]+)" _ "${UNO_C_API_HEADER}")
   if(NOT CMAKE_MATCH_1 STREQUAL PROJECT_VERSION_${component})
      message(FATAL_ERROR "UNO_VERSION_${component} in interfaces/C/Uno_C_API.h (${CMAKE_MATCH_1}) differs from "
         "PROJECT_VERSION_${component} in CMakeLists.txt (${PROJECT_VERSION_${component}})")
   endif()
endforeach()
unset(UNO_C_API_HEADER)

if(BUILD_SHARED_LIBS)
   add_library(uno_shared SHARED $<TARGET_OBJECTS:compiled_uno_files>)
   # the dependencies are linked into the shared library: consumers do not need them
   target_link_libraries(uno_shared PRIVATE uno_dependencies)
   target_include_directories(uno_shared INTERFACE $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
   set_target_properties(uno_shared PROPERTIES OUTPUT_NAME "uno")
   # the ABI of the C API changes only with the major version: a program records the soname libuno.so.<major>
   # (libuno.<major>.dylib on macOS), and the dynamic linker refuses to load a library of another major version
   # instead of letting it run with mismatched function signatures. The real file is libuno.so.<major>.<minor>.<patch>,
   # and libuno.so is the symlink used at link time
   set_target_properties(uno_shared PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
   set_target_properties(uno_shared PROPERTIES PUBLIC_HEADER "${UNO_PUBLIC_HEADERS}")
   # only the functions of the C API (uno_*) are exported: the hidden visibility does not apply to the instantiations of
   # the C++ standard library templates nor to the symbols of the static libraries linked into libuno (e.g. HiGHS,
   # MUMPS, BQPD, BLAS), which would clash with other copies of these libraries in the program
   if(APPLE)
      set(UNO_EXPORTED_SYMBOLS_FILE ${CMAKE_CURRENT_SOURCE_DIR}/cmake/libuno.exported_symbols)
      set_property(TARGET uno_shared APPEND_STRING PROPERTY LINK_FLAGS
         " -Wl,-exported_symbols_list,${UNO_EXPORTED_SYMBOLS_FILE}")
      set_property(TARGET uno_shared APPEND PROPERTY LINK_DEPENDS ${UNO_EXPORTED_SYMBOLS_FILE})
   elseif(NOT WIN32)
      set(UNO_VERSION_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/cmake/libuno.map)
      set_property(TARGET uno_shared APPEND_STRING PROPERTY LINK_FLAGS " -Wl,--version-script=${UNO_VERSION_SCRIPT}")
      set_property(TARGET uno_shared APPEND PROPERTY LINK_DEPENDS ${UNO_VERSION_SCRIPT})
   endif()
   if (MSVC)
      set_target_properties(uno_shared PROPERTIES MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
   endif()
endif()

if(BUILD_STATIC_LIBS)
   set(DEFAULT_UNO_LIB uno_static)
else()
   set(DEFAULT_UNO_LIB uno_shared)
endif()

# ======================
# AMPL executable
# ======================

find_library(AMPLSOLVER asl2)
set(AMPLSOLVER_INCLUDE_DIR "" CACHE STRING
   "Directories of the ASL2 headers (asl.h and the generated arith.h). Detected from AMPLSOLVER if empty")
if(AMPLSOLVER)
   # the classic ASL is not supported. Its library is rejected by name: the headers found next to it may be those of the
   # ASL2 (a build tree or an installation of ampl/asl can contain both variants)
   get_filename_component(amplsolver_library_name ${AMPLSOLVER} NAME)
   if(amplsolver_library_name MATCHES "^(lib)?asl\\.")
      message(FATAL_ERROR "${AMPLSOLVER} is the classic ASL, which is not supported: set AMPLSOLVER to the ASL2 "
         "(see interfaces/AMPL/README.md)")
   endif()

   # the directories of the ASL2 headers (asl.h, and arith.h generated by the build of the ASL2), depending on how the
   # ASL2 was built:
   # - makefile (src/solvers2): the library (amplsolver.a) and all the headers in a single directory
   # - CMake build tree of ampl/asl: <build>/lib/libasl2.a, the generated headers in <build>/include, the other headers in
   #   <source>/src/solvers2
   # - CMake installation of ampl/asl (or a binary package): <prefix>/lib/libasl2.a, all the headers in
   #   <prefix>/include/asl2
   if(AMPLSOLVER_INCLUDE_DIR)
      set(amplsolver_include_directories ${AMPLSOLVER_INCLUDE_DIR})
   else()
      get_filename_component(amplsolver_library_directory ${AMPLSOLVER} DIRECTORY)
      # the generated headers of a build tree come before the source directory (which may hold an arith.h of another build)
      set(amplsolver_header_hints ${amplsolver_library_directory} ${amplsolver_library_directory}/../include/asl2)
      get_filename_component(amplsolver_build_directory ${amplsolver_library_directory} DIRECTORY)
      if(EXISTS ${amplsolver_build_directory}/CMakeCache.txt)
         load_cache(${amplsolver_build_directory} READ_WITH_PREFIX amplsolver_ CMAKE_HOME_DIRECTORY)
         list(APPEND amplsolver_header_hints ${amplsolver_build_directory}/include
            ${amplsolver_CMAKE_HOME_DIRECTORY}/src/solvers2)
      endif()
      # searched at each configuration, in case AMPLSOLVER changes
      unset(AMPLSOLVER_ASL_HEADER_DIRECTORY CACHE)
      unset(AMPLSOLVER_ARITH_HEADER_DIRECTORY CACHE)
      find_path(AMPLSOLVER_ASL_HEADER_DIRECTORY asl.h HINTS ${amplsolver_header_hints} NO_DEFAULT_PATH)
      find_path(AMPLSOLVER_ARITH_HEADER_DIRECTORY arith.h HINTS ${amplsolver_header_hints} NO_DEFAULT_PATH)
      if(AMPLSOLVER_ASL_HEADER_DIRECTORY AND AMPLSOLVER_ARITH_HEADER_DIRECTORY)
         set(amplsolver_include_directories ${AMPLSOLVER_ASL_HEADER_DIRECTORY} ${AMPLSOLVER_ARITH_HEADER_DIRECTORY})
         list(REMOVE_DUPLICATES amplsolver_include_directories)
      else()
         # the headers may still be found by the compiler (e.g. in a default include path)
         message(WARNING "The ASL2 headers (asl.h, arith.h) were not found for ${AMPLSOLVER}: set AMPLSOLVER_INCLUDE_DIR")
         set(amplsolver_include_directories ${amplsolver_library_directory})
      endif()
   endif()

   # asl.h must be that of the ASL2 (the makefile builds of both variants are called amplsolver.a)
   foreach(directory ${amplsolver_include_directories})
      if(EXISTS ${directory}/asl.h)
         file(STRINGS "${directory}/asl.h" asl2_marker REGEX "#define _ASL_EW_")
         if(NOT asl2_marker)
            message(FATAL_ERROR "${directory}/asl.h is the header of the classic ASL, which is not supported: "
               "set AMPLSOLVER to the ASL2 (see interfaces/AMPL/README.md)")
         endif()
         break()
      endif()
   endforeach()
   message(STATUS "Found ASL2: ${AMPLSOLVER}")
   message(STATUS "ASL2 include directories: ${amplsolver_include_directories}")

   add_executable(uno_ampl EXCLUDE_FROM_ALL interfaces/AMPL/AMPLModel.cpp interfaces/AMPL/uno_ampl.cpp)
   # the object files: uno_ampl uses the C++ internals, which the Uno libraries do not export
   target_link_libraries(uno_ampl PRIVATE compiled_uno_files ${AMPLSOLVER} uno_dependencies ${CMAKE_DL_LIBS})
   target_compile_definitions(uno_ampl PRIVATE HAS_AMPLSOLVER)
   target_include_directories(uno_ampl PRIVATE ${amplsolver_include_directories})
endif()

# =========================
# unopy (pybind11 bindings)
# =========================

if(SKBUILD)
   find_package(pybind11 CONFIG REQUIRED)
   message(STATUS "Building Python extension (SKBUILD detected).")

   file(GLOB PYTHON_MODULE_FILES
      interfaces/Python/cpp_classes/*.cpp
      interfaces/Python/python_modules/*.cpp
      interfaces/Python/unopy.cpp
   )

   # pybind11_add_module enables LTO in Release unless CMAKE_INTERPROCEDURAL_OPTIMIZATION is defined.
   # LTO only covers the binding glue here (compiled_uno_files is not built with -flto) and makes the
   # final link expensive for every wheel, so disable it unless the user explicitly asked for IPO
   if(NOT DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION)
      set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF)
   endif()

   pybind11_add_module(unopy SHARED $<TARGET_OBJECTS:compiled_uno_files> ${PYTHON_MODULE_FILES})

   target_link_libraries(unopy PUBLIC uno_dependencies)

   if(MINGW)
	   target_link_options(unopy PRIVATE -static-libstdc++)
	endif()

   if(UNO_PYBIND11_DETAILED_ERRORS)
      target_compile_definitions(unopy PRIVATE PYBIND11_DETAILED_ERROR_MESSAGES)
   endif()

   # The binding TUs are dominated by pybind11 template instantiation and must be recompiled for each
   # Python version (they cannot be shared via ccache), so make them cheap:
   # - precompile the pybind11 headers once per build
   # - compile the binding glue at a lower optimization level. This only affects the binding sources:
   #   the solver itself (compiled_uno_files, linked in via $<TARGET_OBJECTS>) keeps the build type's flags
   if(NOT CMAKE_VERSION VERSION_LESS 3.16)
      target_precompile_headers(unopy PRIVATE
         <pybind11/pybind11.h>
         <pybind11/numpy.h>
         <pybind11/stl.h>
         <pybind11/functional.h>
      )
   endif()
   set(UNO_PYTHON_BINDINGS_OPT_FLAG "-O1" CACHE STRING
      "Optimization flag for the pybind11 binding sources (empty: use the build type's flags)")
   if(UNO_PYTHON_BINDINGS_OPT_FLAG AND NOT MSVC)
      # target options come after CMAKE_CXX_FLAGS_<CONFIG> on the command line, so this overrides -O3
      target_compile_options(unopy PRIVATE ${UNO_PYTHON_BINDINGS_OPT_FLAG})
   endif()

   # also installs the optional subpackages unopy.scipy and unopy.gemseo
   install(DIRECTORY interfaces/Python/unopy/ DESTINATION unopy
           PATTERN "__pycache__" EXCLUDE)
   install(TARGETS unopy
           LIBRARY DESTINATION unopy    # Linux/macOS: unopy/unopy.so
           RUNTIME DESTINATION unopy    # Windows: unopy/unopy.pyd
   )
endif()

# ======================
# GoogleTest unit tests
# ======================

if(ENABLE_TESTS)
   include(FetchContent)

   FetchContent_Declare(
      googletest
      URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.zip
   )
   # do not install gtest in install()
   set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
   set(INSTALL_GMOCK OFF CACHE BOOL "" FORCE)

   set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
   FetchContent_MakeAvailable(googletest)
   message(STATUS "Fetched GoogleTest")

   enable_testing()

   # the object files: the tests use the C++ internals, which the Uno libraries do not export
   target_link_libraries(run_unotest PUBLIC GTest::gtest compiled_uno_files uno_dependencies ${CMAKE_DL_LIBS})
   if (MSVC)
      set_target_properties(run_unotest PROPERTIES MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
   endif()

   # tests of AMPLModel against the ASL2 (built only if the ASL2 is found)
   if(AMPLSOLVER)
      target_sources(run_unotest PRIVATE interfaces/AMPL/AMPLModel.cpp unotest/functional_tests/AMPLHessianPointTests.cpp
         unotest/functional_tests/AMPLInitialDualTests.cpp)
      target_include_directories(run_unotest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/interfaces/AMPL)
      target_include_directories(run_unotest SYSTEM PRIVATE ${amplsolver_include_directories})
      target_link_libraries(run_unotest PRIVATE ${AMPLSOLVER})
      target_compile_definitions(run_unotest PRIVATE
         UNO_TEST_HS015_PATH="${CMAKE_CURRENT_SOURCE_DIR}/interfaces/AMPL/examples/hs015.nl"
         UNO_TEST_DATA_DIRECTORY="${CMAKE_CURRENT_SOURCE_DIR}/unotest/data")
   endif()

   include(GoogleTest)
   gtest_discover_tests(run_unotest DISCOVERY_MODE PRE_TEST)

   # end-to-end tests of the AMPL interface (uno_ampl)
   if(AMPLSOLVER)
      add_dependencies(run_unotest uno_ampl)
      # a feasibility problem (no objective) is valid AMPL
      add_test(NAME AMPL_feasibility_problem_without_objective
         COMMAND $<TARGET_FILE:uno_ampl> ${CMAKE_CURRENT_SOURCE_DIR}/unotest/data/feasibility_no_objective.nl logger=DISCRETE)
      set_tests_properties(AMPL_feasibility_problem_without_objective PROPERTIES
         PASS_REGULAR_EXPRESSION "Optimization status:[ \t]+Success")
      # the solve result codes written into the .sol file (-AMPL): solved, iteration and time limits, invalid option
      set(UNO_AMPL_SOLVE_CODE_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/unotest/scripts/check_ampl_solve_code.sh)
      set(UNO_AMPL_HS015 ${CMAKE_CURRENT_SOURCE_DIR}/interfaces/AMPL/examples/hs015.nl)
      add_test(NAME AMPL_solve_code_solved COMMAND bash ${UNO_AMPL_SOLVE_CODE_SCRIPT} $<TARGET_FILE:uno_ampl> ${UNO_AMPL_HS015} 0)
      add_test(NAME AMPL_solve_code_iteration_limit COMMAND bash ${UNO_AMPL_SOLVE_CODE_SCRIPT} $<TARGET_FILE:uno_ampl>
         ${UNO_AMPL_HS015} 400 max_iterations=2)
      add_test(NAME AMPL_solve_code_time_limit COMMAND bash ${UNO_AMPL_SOLVE_CODE_SCRIPT} $<TARGET_FILE:uno_ampl>
         ${UNO_AMPL_HS015} 401 time_limit=0)
      # an invalid option: the .sol file is written although the solve did not start
      add_test(NAME AMPL_solve_code_invalid_option COMMAND bash ${UNO_AMPL_SOLVE_CODE_SCRIPT} $<TARGET_FILE:uno_ampl>
         ${UNO_AMPL_HS015} 503 max_iterations=-1)
   endif()

   # end-to-end check of iterative refinement (pivoting tolerance increased, or scaling switched on, at the first
   # iteration) on Mittelmann's NARX_CFy instance. Requires the AMPL interface and the path to NARX_CFy.nl
   set(UNO_NARX_CFY_NL "" CACHE FILEPATH "Path to Mittelmann's NARX_CFy.nl instance (optional end-to-end test)")
   set(UNO_NARX_CFY_LINEAR_SOLVERS "MA57" CACHE STRING "Linear solvers tested on NARX_CFy (among MA27, MA57, MUMPS)")
   if(AMPLSOLVER AND UNO_NARX_CFY_NL)
      foreach(linear_solver ${UNO_NARX_CFY_LINEAR_SOLVERS})
         # only the solvers that are compiled and that support the pivoting tolerance increase
         if((linear_solver STREQUAL "MA57" AND _compile_ma57) OR (linear_solver STREQUAL "MA27" AND _compile_ma27) OR
               (linear_solver STREQUAL "MUMPS" AND MUMPS_LIBRARY))
            add_dependencies(run_unotest uno_ampl)
            # without scaling: the pivoting tolerance is increased
            add_test(NAME NARX_CFy_iterative_refinement_${linear_solver}
               COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/unotest/scripts/check_iterative_refinement_first_iteration.sh
                  $<TARGET_FILE:uno_ampl> ${UNO_NARX_CFY_NL} ${linear_solver} pivoting)
            # with on-demand scaling: the scaling is switched on first
            add_test(NAME NARX_CFy_iterative_refinement_scaling_${linear_solver}
               COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/unotest/scripts/check_iterative_refinement_first_iteration.sh
                  $<TARGET_FILE:uno_ampl> ${UNO_NARX_CFY_NL} ${linear_solver} scaling)
         else()
            message(STATUS "NARX_CFy iterative refinement test skipped for ${linear_solver} (solver not available)")
         endif()
      endforeach()
   endif()
endif()

#########################################
# install library (and AMPL executable) #
#########################################

set(INSTALL_TARGETS "")
if(TARGET uno_static)
   list(APPEND INSTALL_TARGETS uno_static)
endif()
if(TARGET uno_shared)
   list(APPEND INSTALL_TARGETS uno_shared)
endif()
install(TARGETS ${INSTALL_TARGETS}
   COMPONENT libuno
   EXPORT UnoTargets
   RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}  # DLLs on windows
   ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}  # static libraries
   LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}  # shared libraries
   PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/uno # headers
)
# uno_ampl is not part of the default build (EXCLUDE_FROM_ALL): it is installed only if it was built. For the same reason,
# it is not exported: find_package(Uno) fails if an exported target is not installed
if(TARGET uno_ampl)
   install(TARGETS uno_ampl
      COMPONENT libuno
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
      OPTIONAL
   )
endif()

#################
# CMake package #
#################
# find_package(Uno) provides Uno::uno (the default library: static if built, shared otherwise), and
# Uno::uno_static and/or Uno::uno_shared
include(CMakePackageConfigHelpers)
set(UNO_INSTALL_CMAKEDIR ${CMAKE_INSTALL_LIBDIR}/cmake/Uno)
set(UNO_DEFAULT_LIBRARY ${DEFAULT_UNO_LIB})
# packages that provide the imported targets (e.g. OpenMP::OpenMP_CXX) the static library depends on
set(UNO_STATIC_PACKAGE_DEPENDENCIES "")
if(BUILD_STATIC_LIBS)
   foreach(library IN LISTS UNO_DEPENDENCY_LIBRARIES)
      if(library MATCHES "^([A-Za-z0-9_]+)::")
         list(APPEND UNO_STATIC_PACKAGE_DEPENDENCIES ${CMAKE_MATCH_1})
      endif()
   endforeach()
   list(REMOVE_DUPLICATES UNO_STATIC_PACKAGE_DEPENDENCIES)
endif()

install(EXPORT UnoTargets
   NAMESPACE Uno::
   DESTINATION ${UNO_INSTALL_CMAKEDIR}
   COMPONENT libuno
)
configure_package_config_file(cmake/UnoConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/UnoConfig.cmake
   INSTALL_DESTINATION ${UNO_INSTALL_CMAKEDIR}
)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/UnoConfigVersion.cmake
   VERSION ${PROJECT_VERSION}
   COMPATIBILITY SameMajorVersion
)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/UnoConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/UnoConfigVersion.cmake
   DESTINATION ${UNO_INSTALL_CMAKEDIR}
   COMPONENT libuno
)

# pkg-config file (uno.pc), for the shared library only: the static library also needs the libraries of its
# dependencies
if(BUILD_SHARED_LIBS)
   # relocatable: the prefix is relative to the location of uno.pc (e.g. cmake --install --prefix <prefix>), unless the
   # installation directories are absolute
   if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}" OR IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
      set(UNO_PC_PREFIX "${CMAKE_INSTALL_PREFIX}")
      set(UNO_PC_LIBDIR "${CMAKE_INSTALL_FULL_LIBDIR}")
      set(UNO_PC_INCLUDEDIR "${CMAKE_INSTALL_FULL_INCLUDEDIR}")
   else()
      file(RELATIVE_PATH UNO_PC_RELATIVE_PREFIX "/prefix/${CMAKE_INSTALL_LIBDIR}/pkgconfig" "/prefix")
      set(UNO_PC_PREFIX "\${pcfiledir}/${UNO_PC_RELATIVE_PREFIX}")
      set(UNO_PC_LIBDIR "\${prefix}/${CMAKE_INSTALL_LIBDIR}")
      set(UNO_PC_INCLUDEDIR "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
   endif()
   configure_file(cmake/uno.pc.in ${CMAKE_CURRENT_BINARY_DIR}/uno.pc @ONLY)
   install(FILES ${CMAKE_CURRENT_BINARY_DIR}/uno.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
endif()
