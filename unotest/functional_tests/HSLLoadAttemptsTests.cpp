// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// With HSL runtime loading and no HSL library, a solve that does not use an HSL solver (e.g. a QP solved by BQPD)
// searches for the library at most once: the availability of the HSL solvers is resolved once per solve. A failed search
// is not cached beyond the solve: a later explicit libhsl_path or a change of UNO_HSL_LIBRARY is honored

#include <cstdlib>
#include <optional>
#include <string>
#include <gtest/gtest.h>
#include "CAPITestProblem.hpp"
#include "ingredients/subproblem_solvers/HSL/HSLLoader.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "options/Options.hpp"

using namespace uno;

namespace {
   const std::string stub_library = UNO_TEST_HSL_STUB_PATH;
   const std::string missing_library = "uno-nonexistent-directory/libhsl-missing";
   const std::string failed_load_message = "could not load the HSL library";

   void set_environment_variable(const char* name, const std::optional<std::string>& value) {
#ifdef _WIN32
      _putenv_s(name, value.has_value() ? value->c_str() : "");
#else
      if (value.has_value()) {
         setenv(name, value->c_str(), 1);
      }
      else {
         unsetenv(name);
      }
#endif
   }

   class ScopedLibraryVariable {
   public:
      explicit ScopedLibraryVariable(const std::string& value) {
         if (const char* previous = std::getenv("UNO_HSL_LIBRARY"); previous != nullptr) {
            this->previous_value = previous;
         }
         set_environment_variable("UNO_HSL_LIBRARY", value);
      }
      ~ScopedLibraryVariable() {
         set_environment_variable("UNO_HSL_LIBRARY", this->previous_value);
      }
   private:
      std::optional<std::string> previous_value{};
   };

   uno_int append_to_string(const char* buffer, uno_int length, void* user_data) {
      static_cast<std::string*>(user_data)->append(buffer, static_cast<size_t>(length));
      return length;
   }

   size_t count_occurrences(const std::string& text, const std::string& pattern) {
      size_t count = 0;
      for (size_t position = text.find(pattern); position != std::string::npos; position = text.find(pattern, position + 1)) {
         ++count;
      }
      return count;
   }

   // solves hs015 with filtersqp (BQPD) and returns the number of failed searches for the HSL library
   size_t number_failed_searches_during_solve() {
      uno_model* model = capi_test::create_hs015_model();
      uno_solver* solver = capi_test::new_solver();
      std::string output;
      EXPECT_EQ(uno_set_solver_logger_stream_callback(solver, append_to_string, &output), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_solver_preset(solver, "filtersqp"), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_set_solver_string_option(solver, "logger", "DEBUG"), UNO_STATUS_SUCCESS);
      EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
      uno_int optimization_status{-1};
      EXPECT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_SUCCESS);
      EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_SUCCESS);
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return count_occurrences(output, failed_load_message);
   }

   class HSLLoadAttempts: public testing::Test {
   protected:
      void SetUp() override {
#if !defined(HAS_BQPD)
         GTEST_SKIP() << "BQPD not available";
#endif
         unload_hsl_library();
      }

      void TearDown() override {
         unload_hsl_library();
      }
   };

   bool is_available(const Options& options, const std::string& solver) {
      for (const std::string& available: SymmetricIndefiniteLinearSolverFactory::available_solvers(options)) {
         if (available == solver) {
            return true;
         }
      }
      return false;
   }
} // namespace

TEST_F(HSLLoadAttempts, MissingLibraryIsSearchedAtMostOncePerSolve) {
   const ScopedLibraryVariable environment(missing_library);
   for (size_t solve = 0; solve < 3; ++solve) {
      EXPECT_LE(number_failed_searches_during_solve(), size_t{1}) << "solve " << solve;
   }
}

// a failed search is not cached beyond the enumeration: the library of a later environment variable is loaded
TEST_F(HSLLoadAttempts, LaterEnvironmentChangeIsHonored) {
   {
      const ScopedLibraryVariable environment(missing_library);
      EXPECT_FALSE(is_available(Options{}, "MA27"));
   }
   const ScopedLibraryVariable environment(stub_library);
   EXPECT_TRUE(is_available(Options{}, "MA27"));
}

// a failed search is not cached beyond the enumeration: a later explicit libhsl_path is loaded
TEST_F(HSLLoadAttempts, LaterLibhslPathIsHonored) {
   const ScopedLibraryVariable environment(missing_library);
   EXPECT_FALSE(is_available(Options{}, "MA27"));
   Options options;
   options.set_string("libhsl_path", stub_library);
   EXPECT_TRUE(is_available(options, "MA27"));
}
