// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Runtime behavior of HSL_RUNTIME_LOADING, without the real (licensed) libhsl:
// - no library: the HSL solvers are not advertised and requesting one fails with a clear exception (no crash);
// - a partial library (the stub, which exports MA27 only): only MA27 is advertised and usable;
// - the library name is resolved as documented: libhsl_path option > UNO_HSL_LIBRARY environment variable;
// - libhsl_path is never silently ignored or replaced by another library.
// The HSLLibraryPath tests (end-to-end, through the C API) need the real libhsl: they run when UNO_TEST_LIBHSL is set.

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gtest/gtest.h>
#ifndef _WIN32
#include <dlfcn.h>
#endif
#include "CAPITestProblem.hpp"
#include "Uno.hpp"
#include "ingredients/inequality_handling_methods/InequalityHandlingMethodFactory.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/HSL/HSLLoader.hpp"
#include "ingredients/subproblem_solvers/MA27/MA27Solver.hpp"
#include "ingredients/subproblem_solvers/MA57/MA57Solver.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "options/Options.hpp"

using namespace uno;

namespace {
   // stub library built alongside the tests (path injected by CMake)
   const std::string stub_library = UNO_TEST_HSL_STUB_PATH;
   const std::string missing_library = "uno-nonexistent-directory/libhsl-missing";

   // set (or unset) an environment variable for the lifetime of the object, then restore it
   class ScopedEnvironmentVariable {
   public:
      ScopedEnvironmentVariable(const char* name, const std::optional<std::string>& value): name(name) {
         if (const char* previous = std::getenv(name); previous != nullptr) {
            this->previous_value = previous;
         }
         set(value);
      }
      ~ScopedEnvironmentVariable() {
         set(this->previous_value);
      }
      ScopedEnvironmentVariable(const ScopedEnvironmentVariable&) = delete;
      ScopedEnvironmentVariable& operator=(const ScopedEnvironmentVariable&) = delete;

   private:
      const char* name;
      std::optional<std::string> previous_value{};

      void set(const std::optional<std::string>& value) const {
#ifdef _WIN32
         _putenv_s(this->name, value.has_value() ? value->c_str() : "");
#else
         if (value.has_value()) {
            setenv(this->name, value->c_str(), 1);
         }
         else {
            unsetenv(this->name);
         }
#endif
      }
   };

   Options make_options(const std::string& linear_solver, const std::optional<std::string>& libhsl_path = std::nullopt) {
      Options options;
      options.set_string("linear_solver", linear_solver);
      options.set_bool("MA57_use_scaling", true);
      if (libhsl_path.has_value()) {
         options.set_string("libhsl_path", *libhsl_path);
      }
      return options;
   }

   bool is_available(const std::string& solver) {
      const auto solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers();
      return std::find(solvers.begin(), solvers.end(), solver) != solvers.end();
   }

   // the factory rejects an HSL solver whose symbols cannot be resolved, with an explicit message
   void expect_not_functional(const Options& options) {
      try {
         SymmetricIndefiniteLinearSolverFactory::create(options);
         FAIL() << "the factory created " << options.get_string("linear_solver") << " without the HSL routines";
      }
      catch (const std::invalid_argument& exception) {
         EXPECT_NE(std::string(exception.what()).find("not functional"), std::string::npos) << exception.what();
      }
   }

   // the factory rejects an explicit libhsl_path that cannot be loaded, with an explicit message
   void expect_not_loadable(const Options& options) {
      try {
         SymmetricIndefiniteLinearSolverFactory::create(options);
         FAIL() << "the factory created " << options.get_string("linear_solver") << " although libhsl_path cannot be loaded";
      }
      catch (const std::invalid_argument& exception) {
         EXPECT_NE(std::string(exception.what()).find("could not be loaded"), std::string::npos) << exception.what();
      }
   }

   // another name of the same library file ("directory/./library"): the loader compares the names, dlopen the files
   std::string alias_of(const std::string& library) {
      const size_t separator = library.find_last_of("/\\");
      if (separator == std::string::npos) {
         return "./" + library;
      }
      return library.substr(0, separator) + "/." + library.substr(separator);
   }

   // number of calls to the stub's ma27id (checks that Uno called into the dlopen'd library)
   std::optional<int> stub_ma27id_calls() {
#ifdef _WIN32
      return std::nullopt;
#else
      // RTLD_NOLOAD: only succeeds if Uno has loaded the stub
      void* handle = dlopen(stub_library.c_str(), RTLD_NOW | RTLD_NOLOAD);
      if (handle == nullptr) {
         return std::nullopt;
      }
      // get the symbol from the stub lib
      const auto* calls = static_cast<const int*>(dlsym(handle, "uno_hsl_stub_ma27id_calls"));
      const std::optional<int> result = (calls != nullptr) ? std::optional<int>{*calls} : std::nullopt;
      dlclose(handle);
      return result;
#endif
   }
} // namespace

// each test starts and ends with no HSL library loaded (the loader caches the first successful load)
class HSLRuntimeLoading: public testing::Test {
protected:
   void SetUp() override {
      unload_hsl_library();
   }

   void TearDown() override {
      unload_hsl_library();
   }
};

TEST_F(HSLRuntimeLoading, MissingLibraryIsReportedCleanly) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   EXPECT_FALSE(load_hsl_library());
   EXPECT_FALSE(hsl_library_is_functional());
   EXPECT_FALSE(ma27_symbols_available());
   EXPECT_FALSE(ma57_symbols_available());
   EXPECT_FALSE(ma86_symbols_available());

   // the HSL solvers are not advertised
   EXPECT_FALSE(is_available("MA27"));
   EXPECT_FALSE(is_available("MA57"));
   EXPECT_FALSE(is_available("MA86"));

   // requesting one fails cleanly, also with an explicit (missing) libhsl_path
   for (const std::string solver: {"MA27", "MA57", "MA86"}) {
      SCOPED_TRACE(solver);
      expect_not_functional(make_options(solver));
      expect_not_loadable(make_options(solver, missing_library));
   }

   // constructing a solver directly throws instead of calling a null function pointer
   EXPECT_THROW(MA27Solver{}, std::runtime_error);
   EXPECT_THROW(MA57Solver{true}, std::runtime_error);
}

TEST_F(HSLRuntimeLoading, PartialLibraryOnlyProvidesItsSolvers) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   ASSERT_TRUE(load_hsl_library()) << "could not load the stub " << stub_library;
   EXPECT_TRUE(ma27_symbols_available());
   EXPECT_FALSE(ma57_symbols_available());
   EXPECT_FALSE(ma86_symbols_available());
   EXPECT_TRUE(hsl_library_is_functional());

   // only MA27 is advertised...
   EXPECT_TRUE(is_available("MA27"));
   EXPECT_FALSE(is_available("MA57"));
   EXPECT_FALSE(is_available("MA86"));

   // ... and only MA27 can be created
   const auto solver = SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27"));
   EXPECT_NE(solver, nullptr);
   expect_not_functional(make_options("MA57"));
   expect_not_functional(make_options("MA86"));
}

TEST_F(HSLRuntimeLoading, SolverCallsIntoTheLoadedLibrary) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   // the stub stays mapped once loaded (RTLD_NODELETE): its counter may include the calls of previous tests
   const int previous_calls = stub_ma27id_calls().value_or(0);
   const auto solver = SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27"));
   ASSERT_NE(solver, nullptr);
#ifdef _WIN32
   GTEST_SKIP() << "the stub call counter is only read on POSIX systems";
#else
   // the MA27 constructor calls ma27id once, through the function pointer resolved in the stub
   EXPECT_EQ(stub_ma27id_calls(), std::optional<int>{previous_calls + 1});
#endif
}

TEST_F(HSLRuntimeLoading, EnvironmentVariableIsHonored) {
   // no libhsl_path option: the library is taken from UNO_HSL_LIBRARY
   {
      const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
      EXPECT_TRUE(is_available("MA27"));
      EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27")), nullptr);
   }
   unload_hsl_library();
   {
      const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
      EXPECT_FALSE(is_available("MA27"));
   }
}

TEST_F(HSLRuntimeLoading, LibhslPathOptionTakesPrecedence) {
   // the libhsl_path option wins over a (missing) library in UNO_HSL_LIBRARY
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", stub_library)), nullptr);
   EXPECT_TRUE(ma27_symbols_available());
}

// without linear_solver, the default linear solver is picked once libhsl_path is loaded: the HSL solvers of libhsl_path
// come first (the stub provides MA27 only)
TEST_F(HSLRuntimeLoading, DefaultLinearSolverHonorsLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   Options options;
   options.set_string("libhsl_path", stub_library);
   const auto solver = SymmetricIndefiniteLinearSolverFactory::create(options);
   ASSERT_NE(solver, nullptr);
   EXPECT_NE(dynamic_cast<const MA27Solver*>(solver.get()), nullptr);
}

// same through the C API: libhsl_path is set after the creation of the solver, and linear_solver is not set. No
// iteration is performed (the stub cannot factorize): the linear solver picked for the solve is MA27
TEST_F(HSLRuntimeLoading, CAPIDefaultLinearSolverHonorsLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   uno_model* model = capi_test::create_hs015_model();
   uno_solver* solver = capi_test::new_solver();
   ASSERT_NE(model, nullptr);
   ASSERT_NE(solver, nullptr);
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_preset(solver, "ipopt"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(solver, "libhsl_path", stub_library.c_str()), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_integer_option(solver, "max_iterations", 0), UNO_STATUS_SUCCESS);
   const char* value{nullptr};
   EXPECT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_NOT_SET);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, "MA27");
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

namespace {
   // a bound-constrained model large enough for the auto preset to pick the ipopt preset (if a linear solver is
   // available): min sum_i (x_i - 1)^2 s.t. 0 <= x <= 0.5
   constexpr uno_int large_number_variables = 2000;

   uno_int large_objective(uno_int number_variables, const double* x, uno_evaluation_context* /*context*/, double* objective_value,
         void* /*user_data*/) {
      *objective_value = 0.;
      for (uno_int index = 0; index < number_variables; ++index) {
         *objective_value += (x[index] - 1.) * (x[index] - 1.);
      }
      return 0;
   }

   uno_int large_gradient(uno_int number_variables, const double* x, uno_evaluation_context* /*context*/, double* gradient,
         void* /*user_data*/) {
      for (uno_int index = 0; index < number_variables; ++index) {
         gradient[index] = 2. * (x[index] - 1.);
      }
      return 0;
   }

   uno_int large_hessian(uno_int /*number_variables*/, uno_int /*number_constraints*/, uno_int number_hessian_nonzeros,
         const double* /*x*/, uno_evaluation_context* /*context*/, double objective_multiplier, const double* /*multipliers*/,
         double* hessian_values, void* /*user_data*/) {
      for (uno_int index = 0; index < number_hessian_nonzeros; ++index) {
         hessian_values[index] = 2. * objective_multiplier;
      }
      return 0;
   }

   uno_model* create_large_model() {
      const std::vector<double> lower_bounds(large_number_variables, 0.);
      const std::vector<double> upper_bounds(large_number_variables, 0.5);
      uno_model* model = capi_test::new_model(UNO_PROBLEM_QUADRATIC, large_number_variables, lower_bounds.data(),
         upper_bounds.data(), UNO_ZERO_BASED_INDEXING);
      std::vector<uno_int> diagonal(large_number_variables);
      for (uno_int index = 0; index < large_number_variables; ++index) {
         diagonal[static_cast<size_t>(index)] = index;
      }
      EXPECT_EQ(uno_set_objective(model, UNO_MINIMIZE, large_objective, large_gradient), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_lagrangian_hessian(model, large_number_variables, UNO_LOWER_TRIANGLE, diagonal.data(),
         diagonal.data(), large_hessian), UNO_STATUS_SUCCESS);
      return model;
   }
} // namespace

// the auto preset checks whether a linear solver is available with the library of libhsl_path: here, its MA27 is the only
// linear solver of a build without MUMPS, SSIDS and HiPO, and the large model calls for the ipopt preset. No iteration is
// performed (the stub cannot factorize)
TEST_F(HSLRuntimeLoading, AutoPresetHonorsLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   uno_model* model = create_large_model();
   uno_solver* solver = capi_test::new_solver();
   ASSERT_NE(model, nullptr);
   ASSERT_NE(solver, nullptr);
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(solver, "libhsl_path", stub_library.c_str()), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_integer_option(solver, "max_iterations", 0), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   const char* value{nullptr};
   ASSERT_EQ(uno_get_solver_string_option(solver, "inequality_handling_method", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, "interior_point");
   ASSERT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, "MA27");
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

// libhsl_path is never silently ignored, also by the auto preset: if it cannot be loaded, the options cannot be resolved
TEST_F(HSLRuntimeLoading, AutoPresetRejectsLibhslPathThatCannotBeLoaded) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   uno_model* model = capi_test::create_hs015_model();
   uno_solver* solver = capi_test::new_solver();
   ASSERT_NE(model, nullptr);
   ASSERT_NE(solver, nullptr);
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(solver, "libhsl_path", missing_library.c_str()), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_INVALID_OPTIONS);
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

// the available linear solvers with the user options: the HSL solvers of libhsl_path come first, as when the default
// linear solver is picked
TEST_F(HSLRuntimeLoading, AvailableSolversHonorLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   EXPECT_FALSE(is_available("MA27")); // the default library cannot be loaded
   Options user_options;
   user_options.set_string("libhsl_path", stub_library);
   const std::vector<std::string> solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers(user_options);
   ASSERT_FALSE(solvers.empty());
   EXPECT_EQ(solvers.front(), "MA27");
   EXPECT_EQ(SymmetricIndefiniteLinearSolverFactory::default_solver(user_options), std::optional<std::string>{"MA27"});
}

// a libhsl_path that cannot be loaded is an error, also when listing the available solvers and strategies
TEST_F(HSLRuntimeLoading, AvailableSolversRejectLibhslPathThatCannotBeLoaded) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   Options user_options;
   user_options.set_string("libhsl_path", missing_library);
   EXPECT_THROW((void) SymmetricIndefiniteLinearSolverFactory::available_solvers(user_options), std::invalid_argument);
   EXPECT_THROW((void) InequalityHandlingMethodFactory::available_strategies(user_options), std::invalid_argument);
}

// the interior-point method is available if a linear solver is available with the user options
TEST_F(HSLRuntimeLoading, InteriorPointIsAvailableWithLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   const auto has_interior_point = [](const std::vector<std::string>& strategies) {
      return std::find(strategies.begin(), strategies.end(), "interior_point") != strategies.end();
   };
   // without libhsl_path: only if the build has another linear solver (e.g. MUMPS)
   const bool other_linear_solver = !SymmetricIndefiniteLinearSolverFactory::available_solvers().empty();
   EXPECT_EQ(has_interior_point(InequalityHandlingMethodFactory::available_strategies(Options{})), other_linear_solver);
   Options user_options;
   user_options.set_string("libhsl_path", stub_library);
   EXPECT_TRUE(has_interior_point(InequalityHandlingMethodFactory::available_strategies(user_options)));
}

// the list printed by uno_ampl --strategies (with the user options of the command line)
TEST_F(HSLRuntimeLoading, PrintedStrategiesHonorLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   Options user_options;
   user_options.set_string("libhsl_path", stub_library);
   std::ostringstream output;
   std::streambuf* const previous_buffer = std::cout.rdbuf(output.rdbuf());
   Uno::print_available_strategies(user_options);
   std::cout.rdbuf(previous_buffer);
   const std::string text = output.str();
   EXPECT_NE(text.find("interior_point"), std::string::npos) << text;
   EXPECT_NE(text.find("- Linear solvers: MA27"), std::string::npos) << text;
}

// libhsl_path is never silently ignored or replaced by another library (e.g. the default library or UNO_HSL_LIBRARY)

TEST_F(HSLRuntimeLoading, SameExplicitLibraryCanBeRequestedAgain) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   ASSERT_TRUE(load_hsl_library(stub_library));
   EXPECT_TRUE(load_hsl_library(stub_library));
   // a probe (no name) keeps the explicit library
   EXPECT_TRUE(load_hsl_library());
   EXPECT_TRUE(ma27_symbols_available());
   EXPECT_TRUE(load_hsl_library(stub_library));
}

TEST_F(HSLRuntimeLoading, ExplicitLibraryThatCannotBeLoadedIsAnError) {
   // nothing loaded yet
   {
      const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
      EXPECT_THROW((void) load_hsl_library(missing_library), std::invalid_argument);
   }
   unload_hsl_library();
   // a library (UNO_HSL_LIBRARY) was loaded by a probe: no silent fallback to it
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   ASSERT_TRUE(is_available("MA27")); // the probe of available_solvers()
   EXPECT_THROW((void) load_hsl_library(missing_library), std::invalid_argument);
   expect_not_loadable(make_options("MA27", missing_library));
   // the probed library is still usable without libhsl_path
   EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27")), nullptr);
}

TEST_F(HSLRuntimeLoading, ExplicitLibraryReplacesAProbedLibrary) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   // the probe of available_solvers() loads UNO_HSL_LIBRARY
   ASSERT_TRUE(is_available("MA27"));
   // libhsl_path names another library: it replaces the probed one
   const std::string requested_library = alias_of(stub_library);
   EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", requested_library)), nullptr);
   EXPECT_TRUE(load_hsl_library(requested_library));
   // the explicit library is now in use: another explicit library is rejected
   EXPECT_THROW((void) load_hsl_library(stub_library), std::invalid_argument);
}

// a library loaded without libhsl_path is not replaced while an HSL solver is using it: the solver keeps calling its
// function pointers (which, on Windows, would point into an unloaded library)
TEST_F(HSLRuntimeLoading, LibraryInUseIsNotReplaced) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   const std::string requested_library = alias_of(stub_library);
   {
      const auto solver = SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27"));
      ASSERT_NE(solver, nullptr);
      EXPECT_THROW((void) load_hsl_library(requested_library), std::invalid_argument);
      EXPECT_THROW(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", requested_library)),
         std::invalid_argument);
      // the library in use is unchanged
      EXPECT_TRUE(ma27_symbols_available());
      EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27")), nullptr);
   }
   // no solver is alive anymore: the library can be replaced
   EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", requested_library)), nullptr);
}

TEST_F(HSLRuntimeLoading, SecondExplicitLibraryIsAnError) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   ASSERT_TRUE(load_hsl_library(stub_library));
   // HSL solvers may be using the first explicit library: it cannot be replaced
   EXPECT_THROW((void) load_hsl_library(alias_of(stub_library)), std::invalid_argument);
   EXPECT_THROW((void) load_hsl_library(missing_library), std::invalid_argument);
   EXPECT_THROW(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", alias_of(stub_library))),
      std::invalid_argument);
   // the first library is still in use
   EXPECT_TRUE(ma27_symbols_available());
   EXPECT_NE(SymmetricIndefiniteLinearSolverFactory::create(make_options("MA27", stub_library)), nullptr);
}

#ifndef _WIN32
// libuno does not export LIBHSL_isfunctional, the symbol of the real libhsl: it would clash with it when another HSL
// user is in the same process
TEST_F(HSLRuntimeLoading, LibhslSymbolIsNotExported) {
   EXPECT_EQ(dlsym(RTLD_DEFAULT, "LIBHSL_isfunctional"), nullptr);
}
#endif

#ifdef _WIN32
// a library given by its bare name is not loaded from the current directory (DLL planting), but it is loaded from a
// directory of PATH
TEST_F(HSLRuntimeLoading, BareNameIsNotLoadedFromTheCurrentDirectory) {
   const std::filesystem::path stub_path{stub_library};
   const std::filesystem::path directory = std::filesystem::temp_directory_path() / "uno_dll_planting_test";
   std::filesystem::create_directories(directory);
   const std::string bare_name = "uno_planted_hsl.dll";
   std::filesystem::copy_file(stub_path, directory / bare_name, std::filesystem::copy_options::overwrite_existing);
   const std::filesystem::path previous_directory = std::filesystem::current_path();
   std::filesystem::current_path(directory);
   {
      const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", bare_name);
      EXPECT_FALSE(load_hsl_library());
      // a drive-relative entry of PATH ("C:") is not the current directory of the drive either
      const std::string drive_relative = directory.root_name().string();
      const char* path = std::getenv("PATH");
      const ScopedEnvironmentVariable path_variable("PATH", drive_relative + ";" + (path != nullptr ? path : ""));
      EXPECT_FALSE(load_hsl_library());
   }
   std::filesystem::current_path(previous_directory);
   // from a directory of PATH
   {
      const char* path = std::getenv("PATH");
      const ScopedEnvironmentVariable path_variable("PATH", directory.string() + ";" + (path != nullptr ? path : ""));
      const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", bare_name);
      EXPECT_TRUE(load_hsl_library());
   }
}
#endif

TEST_F(HSLRuntimeLoading, LibraryCanBeReloaded) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   ASSERT_TRUE(load_hsl_library(stub_library));
   unload_hsl_library();
   EXPECT_FALSE(ma27_symbols_available());
   ASSERT_TRUE(load_hsl_library(stub_library));
   EXPECT_TRUE(ma27_symbols_available());
}

// End-to-end tests of the libhsl_path option with the real libhsl, through the C API (as the users set it). They run
// when the environment variable UNO_TEST_LIBHSL contains the path of the real libhsl (self-hosted CI runner), and are
// skipped otherwise. libhsl_path, set after the creation of the solver, must be honored, and never be silently replaced by
// another library (e.g. one loaded by a probe of the available solvers).
namespace {
   // the path of the real libhsl, or nullopt
   std::optional<std::string> real_library() {
      const char* path = std::getenv("UNO_TEST_LIBHSL");
      if (path == nullptr || std::string(path).empty()) {
         return std::nullopt;
      }
      return std::string(path);
   }

   struct SolveOutcome {
      uno_int optimize_status{-1};
      uno_int optimization_status{-1};
      double objective{0.};
   };

   // solves hs015 with the ipopt preset and the given linear solver (and libhsl_path, if any)
   SolveOutcome solve_hs015(const std::string& linear_solver, const std::optional<std::string>& libhsl_path) {
      SolveOutcome outcome{};
      uno_model* model = capi_test::create_hs015_model();
      uno_solver* solver = capi_test::new_solver();
      EXPECT_NE(model, nullptr);
      EXPECT_NE(solver, nullptr);
      EXPECT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_solver_preset(solver, "ipopt"), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_solver_string_option(solver, "linear_solver", linear_solver.c_str()), UNO_STATUS_SUCCESS);
      if (libhsl_path.has_value()) {
         EXPECT_EQ(uno_set_solver_string_option(solver, "libhsl_path", libhsl_path->c_str()), UNO_STATUS_SUCCESS);
      }
      outcome.optimize_status = uno_optimize(solver, model);
      if (outcome.optimize_status == UNO_STATUS_SUCCESS) {
         EXPECT_EQ(uno_get_optimization_status(solver, &outcome.optimization_status), UNO_STATUS_SUCCESS);
         EXPECT_EQ(uno_get_solution_objective(solver, &outcome.objective), UNO_STATUS_SUCCESS);
      }
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return outcome;
   }

   void expect_solved(const SolveOutcome& outcome) {
      EXPECT_EQ(outcome.optimize_status, UNO_STATUS_SUCCESS);
      EXPECT_EQ(outcome.optimization_status, UNO_OPTIMIZATION_SUCCESS);
      EXPECT_NEAR(outcome.objective, 306.5, 1e-4);
   }

   // the HSL library could not be used: the solve stops before the first iteration
   void expect_not_solved(const SolveOutcome& outcome) {
      EXPECT_EQ(outcome.optimize_status, UNO_STATUS_SUCCESS);
      EXPECT_EQ(outcome.optimization_status, UNO_OPTIMIZATION_ALGORITHMIC_ERROR);
   }
} // namespace

class HSLLibraryPath: public testing::Test {
protected:
   void SetUp() override {
      unload_hsl_library();
      const std::optional<std::string> library = real_library();
      if (!library.has_value()) {
         GTEST_SKIP() << "set UNO_TEST_LIBHSL to the path of the real libhsl to run these tests";
      }
      this->libhsl = *library;
      // UNO_TEST_LIBHSL is set: it must be a functional libhsl (no silent skip)
      ASSERT_TRUE(load_hsl_library(this->libhsl)) << this->libhsl;
      ASSERT_TRUE(ma57_symbols_available() && ma27_symbols_available()) << this->libhsl << " does not provide MA27/MA57";
      unload_hsl_library();
   }

   void TearDown() override {
      unload_hsl_library();
   }

   std::string libhsl{};
};

// libhsl_path with no other HSL library around: all the HSL solvers come from it
TEST_F(HSLLibraryPath, AllHSLSolversUseLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   for (const std::string linear_solver: {"MA27", "MA57", "MA86"}) {
      SCOPED_TRACE(linear_solver);
      expect_solved(solve_hs015(linear_solver, this->libhsl));
   }
}

// another (default) HSL library was loaded by a probe of the available solvers: libhsl_path replaces it. The stub
// (MA27 only) plays the role of the default library: MA57 is only available in the library of libhsl_path
TEST_F(HSLLibraryPath, LibhslPathReplacesTheProbedDefaultLibrary) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", stub_library);
   ASSERT_TRUE(is_available("MA27"));
   ASSERT_FALSE(is_available("MA57")); // the stub is loaded
   expect_solved(solve_hs015("MA57", this->libhsl));
   EXPECT_TRUE(ma57_symbols_available());
}

// the default library (UNO_HSL_LIBRARY) is functional, but libhsl_path cannot be loaded: no silent fallback to the
// default library
TEST_F(HSLLibraryPath, LibhslPathThatCannotBeLoadedIsAnError) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", this->libhsl);
   ASSERT_TRUE(is_available("MA57"));
   for (const std::string linear_solver: {"MA27", "MA57", "MA86"}) {
      SCOPED_TRACE(linear_solver);
      expect_not_solved(solve_hs015(linear_solver, missing_library));
   }
   // without libhsl_path, the default library is used
   expect_solved(solve_hs015("MA57", std::nullopt));
}

// libhsl_path naming the library that is already loaded (by a probe or by another solver) is fine
TEST_F(HSLLibraryPath, SeveralSolversCanUseTheSameLibhslPath) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", this->libhsl);
   expect_solved(solve_hs015("MA57", this->libhsl));
   expect_solved(solve_hs015("MA27", this->libhsl));
   expect_solved(solve_hs015("MA57", std::nullopt));
   expect_solved(solve_hs015("MA57", this->libhsl));
}

// once a library is loaded with libhsl_path, another libhsl_path is an error (only one HSL library per process); the
// first library remains usable
TEST_F(HSLLibraryPath, AnotherLibhslPathIsAnError) {
   const ScopedEnvironmentVariable environment("UNO_HSL_LIBRARY", missing_library);
   expect_solved(solve_hs015("MA57", this->libhsl));
   expect_not_solved(solve_hs015("MA57", alias_of(this->libhsl)));
   expect_not_solved(solve_hs015("MA57", stub_library));
   expect_solved(solve_hs015("MA57", this->libhsl));
}
