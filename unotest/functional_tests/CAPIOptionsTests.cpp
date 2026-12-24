// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Tests of the functions of the C API that deal with options: they report errors with status codes and never throw

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <set>
#include <string>
#include <type_traits>
#include <vector>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/mman.h>
#include <unistd.h>
#endif
#include "CAPITestProblem.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"

using namespace uno;
using namespace uno::capi_test;

// the declarations are noexcept for C++ callers
static_assert(noexcept(uno_set_solver_integer_option(nullptr, nullptr, 0)));
static_assert(noexcept(uno_set_solver_double_option(nullptr, nullptr, 0.)));
static_assert(noexcept(uno_set_solver_bool_option(nullptr, nullptr, false)));
static_assert(noexcept(uno_set_solver_string_option(nullptr, nullptr, nullptr)));
static_assert(noexcept(uno_get_option_type(nullptr, nullptr)));
static_assert(noexcept(uno_load_solver_option_file(nullptr, nullptr)));
static_assert(noexcept(uno_set_solver_preset(nullptr, nullptr)));
static_assert(noexcept(uno_get_number_options()));
static_assert(noexcept(uno_get_option(0, nullptr, nullptr)));
static_assert(noexcept(uno_optimize(nullptr, nullptr)));
static_assert(std::is_same_v<decltype(uno_optimize(nullptr, nullptr)), uno_int>);
static_assert(noexcept(uno_get_solver_integer_option(nullptr, nullptr, nullptr)));
static_assert(noexcept(uno_get_solver_double_option(nullptr, nullptr, nullptr)));
static_assert(noexcept(uno_get_solver_bool_option(nullptr, nullptr, nullptr)));
static_assert(noexcept(uno_get_solver_string_option(nullptr, nullptr, nullptr)));

namespace {
   // owns a C API solver
   class CAPIOptionsTests: public ::testing::Test {
   protected:
      void SetUp() override {
         this->solver = new_solver();
         ASSERT_NE(this->solver, nullptr);
      }

      void TearDown() override {
         uno_destroy_solver(this->solver);
      }

      // values of options that must be available
      uno_int integer_option(const char* option_name) const {
         uno_int value{-1};
         EXPECT_EQ(uno_get_solver_integer_option(this->solver, option_name, &value), UNO_STATUS_SUCCESS) << option_name;
         return value;
      }

      double double_option(const char* option_name) const {
         double value{-1.};
         EXPECT_EQ(uno_get_solver_double_option(this->solver, option_name, &value), UNO_STATUS_SUCCESS) << option_name;
         return value;
      }

      bool bool_option(const char* option_name) const {
         bool value{false};
         EXPECT_EQ(uno_get_solver_bool_option(this->solver, option_name, &value), UNO_STATUS_SUCCESS) << option_name;
         return value;
      }

      std::string string_option(const char* option_name) const {
         const char* value{nullptr};
         EXPECT_EQ(uno_get_solver_string_option(this->solver, option_name, &value), UNO_STATUS_SUCCESS) << option_name;
         return (value != nullptr) ? std::string{value} : std::string{"<null>"};
      }

      uno_solver* solver{nullptr};
   };

   // writes a temporary option file and removes it at destruction
   class TemporaryFile {
   public:
      TemporaryFile(std::string name, const std::string& content): name(std::move(name)) {
         std::ofstream file(this->name);
         file << content;
      }
      ~TemporaryFile() {
         std::remove(this->name.c_str());
      }
      TemporaryFile(const TemporaryFile&) = delete;
      TemporaryFile& operator=(const TemporaryFile&) = delete;

      const std::string name;
   };
} // namespace

TEST_F(CAPIOptionsTests, SettersSucceed) {
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, "max_iterations", 50), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "primal_tolerance", 1e-6), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_bool_option(this->solver, "print_solution", true), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "hessian_model", "LBFGS"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->integer_option("max_iterations"), 50);
   EXPECT_EQ(this->double_option("primal_tolerance"), 1e-6);
   EXPECT_TRUE(this->bool_option("print_solution"));
   EXPECT_EQ(this->string_option("hessian_model"), "LBFGS");
}

TEST_F(CAPIOptionsTests, NullArgumentsAreInvalid) {
   EXPECT_EQ(uno_set_solver_integer_option(nullptr, "max_iterations", 50), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, nullptr, 50), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_double_option(nullptr, "primal_tolerance", 1e-6), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, nullptr, 1e-6), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_bool_option(nullptr, "print_solution", true), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_bool_option(this->solver, nullptr, true), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_string_option(nullptr, "logger", "INFO"), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, nullptr, "INFO"), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "logger", nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_preset(nullptr, "ipopt"), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_set_solver_preset(this->solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_load_solver_option_file(nullptr, "uno.opt"), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_load_solver_option_file(this->solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
}

TEST_F(CAPIOptionsTests, UnknownOptionIsNotFound) {
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, "max_iteration", 50), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "primal_tol", 1e-6), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_set_solver_bool_option(this->solver, "print_solutions", true), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "loger", "INFO"), UNO_STATUS_NOT_FOUND);
}

TEST_F(CAPIOptionsTests, WrongTypeIsReported) {
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, "primal_tolerance", 1), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "max_iterations", 50.), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_set_solver_bool_option(this->solver, "logger", true), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "print_solution", "yes"), UNO_STATUS_WRONG_TYPE);
}

// regression test for #1070: the misspelled value is rejected by the setter, and the solver can still be used
TEST_F(CAPIOptionsTests, InvalidStringValueIsRejected) {
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "logger", "SOLENT"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "hessian_model", "BFGS"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "linear_solver", "MA97"), UNO_STATUS_INVALID_VALUE);
}

// numerical values that would break the algorithms (NaN, out of range) are rejected by the setters
TEST_F(CAPIOptionsTests, InvalidNumericalValueIsRejected) {
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "primal_tolerance", std::nan("")), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "LS_backtracking_ratio", 1.), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, "quasi_newton_memory_size", 0), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, "max_iterations", -1), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_double_option(this->solver, "primal_tolerance", 0.), UNO_STATUS_SUCCESS);
}

TEST_F(CAPIOptionsTests, FailedSetterLeavesTheOptionsUnchanged) {
   ASSERT_EQ(uno_set_solver_string_option(this->solver, "logger", "DISCRETE"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(this->solver, "logger", "SOLENT"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(this->string_option("logger"), "DISCRETE");
   ASSERT_EQ(uno_set_solver_preset(this->solver, "ipopt"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_preset(this->solver, "snopt"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(this->string_option("preset"), "ipopt");
   EXPECT_EQ(this->string_option("inequality_handling_method"), "interior_point");
}

TEST_F(CAPIOptionsTests, PresetCanBeSetAsAnOption) {
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "preset", "filtersqp"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("globalization_mechanism"), "TR");
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "preset", "ipopt"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("globalization_mechanism"), "LS");
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "preset", "snopt"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_preset(this->solver, "auto"), UNO_STATUS_SUCCESS);
}

TEST_F(CAPIOptionsTests, StringsHaveABoundedLength) {
   const std::string longest(Options::max_string_length, 'a');
   const std::string too_long(Options::max_string_length + 1, 'a');
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "libhsl_path", longest.c_str()), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("libhsl_path"), longest);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "libhsl_path", too_long.c_str()), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(this->string_option("libhsl_path"), longest); // unchanged
   EXPECT_EQ(uno_set_solver_string_option(this->solver, "logger", too_long.c_str()), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_preset(this->solver, too_long.c_str()), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_load_solver_option_file(this->solver, too_long.c_str()), UNO_STATUS_INVALID_FILE);
   // a too long option name cannot exist
   EXPECT_EQ(uno_set_solver_integer_option(this->solver, too_long.c_str(), 1), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, too_long.c_str(), "INFO"), UNO_STATUS_NOT_FOUND);
   uno_int value{};
   EXPECT_EQ(uno_get_solver_integer_option(this->solver, too_long.c_str(), &value), UNO_STATUS_NOT_FOUND);
   const char* string_value{nullptr};
   EXPECT_EQ(uno_get_solver_string_option(this->solver, too_long.c_str(), &string_value), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(string_value, nullptr);
   uno_int type{-2};
   EXPECT_EQ(uno_get_option_type(too_long.c_str(), &type), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(type, -2);
}

TEST(CAPIStrings, ModelNameHasABoundedLength) {
   uno_model* model = new_unconstrained_model(UNO_PROBLEM_NONLINEAR, 1, UNO_ZERO_BASED_INDEXING);
   ASSERT_NE(model, nullptr);
   const std::string longest(Options::max_string_length, 'a');
   const std::string too_long(Options::max_string_length + 1, 'a');
   EXPECT_EQ(uno_set_model_name(model, longest.c_str()), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_model_name(model, too_long.c_str()), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_model_name(model, nullptr), UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
}

#if defined(__unix__) || defined(__APPLE__)
// a string that is not null-terminated, followed by an unreadable page: reading past it would crash. Uno reads at most
// UNO_MAX_STRING_LENGTH + 1 characters
TEST_F(CAPIOptionsTests, UnterminatedStringsAreNotReadPastTheMaximumLength) {
   const size_t page_size = static_cast<size_t>(sysconf(_SC_PAGESIZE));
   const size_t length = Options::max_string_length + 1;
   const size_t number_pages = (length + page_size - 1) / page_size + 1;
   void* memory = mmap(nullptr, number_pages * page_size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
   ASSERT_NE(memory, MAP_FAILED);
   char* guard_page = static_cast<char*>(memory) + (number_pages - 1) * page_size;
   ASSERT_EQ(mprotect(guard_page, page_size, PROT_NONE), 0);
   char* string = guard_page - length;
   std::memset(string, 'a', length);

   EXPECT_EQ(uno_set_solver_string_option(this->solver, "libhsl_path", string), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_set_solver_string_option(this->solver, string, "INFO"), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_set_solver_preset(this->solver, string), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_load_solver_option_file(this->solver, string), UNO_STATUS_INVALID_FILE);
   uno_int type{};
   EXPECT_EQ(uno_get_option_type(string, &type), UNO_STATUS_NOT_FOUND);
   bool value{};
   EXPECT_EQ(uno_get_solver_bool_option(this->solver, string, &value), UNO_STATUS_NOT_FOUND);
   uno_model* model = new_unconstrained_model(UNO_PROBLEM_NONLINEAR, 1, UNO_ZERO_BASED_INDEXING);
   EXPECT_EQ(uno_set_model_name(model, string), UNO_STATUS_INVALID_VALUE);
   uno_destroy_model(model);
   munmap(memory, number_pages * page_size);
}
#endif

namespace {
   // the type of an option, or -2 if uno_get_option_type failed
   uno_int option_type(const char* option_name, uno_int expected_status = UNO_STATUS_SUCCESS) {
      uno_int type{-2};
      EXPECT_EQ(uno_get_option_type(option_name, &type), expected_status) << (option_name ? option_name : "null");
      return type;
   }
} // namespace

// the option types do not depend on the solver
TEST(CAPIOptions, OptionTypes) {
   EXPECT_EQ(option_type("max_iterations"), UNO_OPTION_TYPE_INTEGER);
   EXPECT_EQ(option_type("primal_tolerance"), UNO_OPTION_TYPE_DOUBLE);
   EXPECT_EQ(option_type("print_solution"), UNO_OPTION_TYPE_BOOL);
   EXPECT_EQ(option_type("logger"), UNO_OPTION_TYPE_STRING);
   // the type is written only upon success
   EXPECT_EQ(option_type("loger", UNO_STATUS_NOT_FOUND), -2);
   EXPECT_EQ(option_type(nullptr, UNO_STATUS_INVALID_ARGUMENT), -2);
   EXPECT_EQ(uno_get_option_type("logger", nullptr), UNO_STATUS_INVALID_ARGUMENT);
}

TEST_F(CAPIOptionsTests, OptionFileIsLoaded) {
   const TemporaryFile file("unotest_capi_options.opt", "# comment\nmax_iterations 42\nlogger DISCRETE\n");
   EXPECT_EQ(uno_load_solver_option_file(this->solver, file.name.c_str()), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->integer_option("max_iterations"), 42);
   EXPECT_EQ(this->string_option("logger"), "DISCRETE");
}

TEST_F(CAPIOptionsTests, MissingOptionFileIsInvalid) {
   EXPECT_EQ(uno_load_solver_option_file(this->solver, "this_option_file_does_not_exist.opt"), UNO_STATUS_INVALID_FILE);
}

TEST_F(CAPIOptionsTests, MalformedOptionFileIsInvalid) {
   const TemporaryFile file("unotest_capi_malformed_options.opt", "max_iterations 10 20\n");
   EXPECT_EQ(uno_load_solver_option_file(this->solver, file.name.c_str()), UNO_STATUS_INVALID_FILE);
}

TEST_F(CAPIOptionsTests, OptionFileErrorsLeaveTheOptionsUnchanged) {
   ASSERT_EQ(uno_set_solver_integer_option(this->solver, "max_iterations", 7), UNO_STATUS_SUCCESS);
   {
      const TemporaryFile file("unotest_capi_unknown_option.opt", "max_iterations 42\nloger INFO\n");
      EXPECT_EQ(uno_load_solver_option_file(this->solver, file.name.c_str()), UNO_STATUS_NOT_FOUND);
   }
   {
      const TemporaryFile file("unotest_capi_invalid_value.opt", "max_iterations 42\nlogger SOLENT\n");
      EXPECT_EQ(uno_load_solver_option_file(this->solver, file.name.c_str()), UNO_STATUS_INVALID_VALUE);
   }
   {
      const TemporaryFile file("unotest_capi_invalid_preset.opt", "max_iterations 42\npreset snopt\n");
      EXPECT_EQ(uno_load_solver_option_file(this->solver, file.name.c_str()), UNO_STATUS_INVALID_VALUE);
   }
   EXPECT_EQ(this->integer_option("max_iterations"), 7);
}

TEST_F(CAPIOptionsTests, GetOptionVisitsAllOptionsSortedByName) {
   const uno_int number_options = uno_get_number_options();
   ASSERT_EQ(static_cast<size_t>(number_options), Options::option_types.size());
   std::string previous_name{};
   for (uno_int index = 0; index < number_options; ++index) {
      const char* name = nullptr;
      uno_int type = UNO_OPTION_TYPE_NOT_FOUND;
      ASSERT_EQ(uno_get_option(index, &name, &type), UNO_STATUS_SUCCESS) << index;
      ASSERT_NE(name, nullptr);
      EXPECT_EQ(type, option_type(name)) << name;
      // sorted by name, without duplicates
      EXPECT_LT(previous_name, std::string(name)) << index;
      previous_name = name;
      // the name remains valid: a second call returns the same pointer
      const char* same_name = nullptr;
      uno_int same_type = UNO_OPTION_TYPE_NOT_FOUND;
      ASSERT_EQ(uno_get_option(index, &same_name, &same_type), UNO_STATUS_SUCCESS);
      EXPECT_EQ(same_name, name);
   }
}

TEST_F(CAPIOptionsTests, GetOptionReportsInvalidArguments) {
   const char* name = "untouched";
   uno_int type = -42;
   EXPECT_EQ(uno_get_option(-1, &name, &type), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_get_option(uno_get_number_options(), &name, &type), UNO_STATUS_INVALID_INDEX);
   EXPECT_EQ(uno_get_option(0, nullptr, &type), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_option(0, &name, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   // the outputs are written only if it succeeded
   EXPECT_STREQ(name, "untouched");
   EXPECT_EQ(type, -42);
}

TEST_F(CAPIOptionsTests, GettersReportUnknownOptions) {
   uno_int integer_value{-1};
   double double_value{-1.};
   bool bool_value{false};
   const char* string_value{nullptr};
   EXPECT_EQ(uno_get_solver_integer_option(this->solver, "max_iteration", &integer_value), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_get_solver_double_option(this->solver, "primal_tol", &double_value), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_get_solver_bool_option(this->solver, "print_solutions", &bool_value), UNO_STATUS_NOT_FOUND);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "loger", &string_value), UNO_STATUS_NOT_FOUND);
   // the values are untouched
   EXPECT_EQ(integer_value, -1);
   EXPECT_EQ(double_value, -1.);
   EXPECT_FALSE(bool_value);
   EXPECT_EQ(string_value, nullptr);
}

TEST_F(CAPIOptionsTests, GettersReportWrongTypes) {
   uno_int integer_value{-1};
   double double_value{-1.};
   bool bool_value{false};
   const char* string_value{nullptr};
   EXPECT_EQ(uno_get_solver_integer_option(this->solver, "primal_tolerance", &integer_value), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_get_solver_double_option(this->solver, "max_iterations", &double_value), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_get_solver_bool_option(this->solver, "logger", &bool_value), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "print_solution", &string_value), UNO_STATUS_WRONG_TYPE);
   EXPECT_EQ(integer_value, -1);
   EXPECT_EQ(double_value, -1.);
   EXPECT_FALSE(bool_value);
   EXPECT_EQ(string_value, nullptr);
}

TEST_F(CAPIOptionsTests, GettersRejectNullArguments) {
   uno_int integer_value{-1};
   const char* string_value{nullptr};
   EXPECT_EQ(uno_get_solver_integer_option(nullptr, "max_iterations", &integer_value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_integer_option(this->solver, nullptr, &integer_value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_integer_option(this->solver, "max_iterations", nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_double_option(this->solver, "primal_tolerance", nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_bool_option(this->solver, "print_solution", nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_string_option(nullptr, "logger", &string_value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, nullptr, &string_value), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "logger", nullptr), UNO_STATUS_INVALID_ARGUMENT);
}

TEST_F(CAPIOptionsTests, GettersReturnTheDefaultValues) {
   Options default_options;
   DefaultOptions::load(default_options);
   EXPECT_EQ(this->integer_option("max_iterations"), default_options.get_int("max_iterations"));
   EXPECT_EQ(this->double_option("primal_tolerance"), default_options.get_double("primal_tolerance"));
   EXPECT_EQ(this->bool_option("print_solution"), default_options.get_bool("print_solution"));
   EXPECT_EQ(this->string_option("logger"), default_options.get_string("logger"));
   EXPECT_EQ(this->string_option("preset"), default_options.get_string("preset"));
}

// #925: the options that have no default value (preset-dependent, option_file) are reported as not set
TEST_F(CAPIOptionsTests, OptionsWithoutDefaultAreNotSet) {
   const char* string_value{nullptr};
   EXPECT_EQ(this->string_option("preset"), "auto");
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "globalization_mechanism", &string_value), UNO_STATUS_NOT_SET);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "hessian_model", &string_value), UNO_STATUS_NOT_SET);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "option_file", &string_value), UNO_STATUS_NOT_SET);
   EXPECT_EQ(string_value, nullptr);
   // a preset sets them
   ASSERT_EQ(uno_set_solver_preset(this->solver, "filtersqp"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("globalization_mechanism"), "TR");
   EXPECT_EQ(this->string_option("hessian_model"), "exact");
   // back to auto: not set again
   ASSERT_EQ(uno_set_solver_preset(this->solver, "auto"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_solver_string_option(this->solver, "globalization_mechanism", &string_value), UNO_STATUS_NOT_SET);
   // the user can set them
   ASSERT_EQ(uno_set_solver_string_option(this->solver, "globalization_mechanism", "LS"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("globalization_mechanism"), "LS");
}

// #925: listing the options and getting their values never throws. Exactly the options without a default value
// are not set: the preset-dependent options, the options that are paths (option_file, libhsl_path, dump_kkt_path),
// linear_solver (picked at the solve) and, in a build without the corresponding solvers, QP_solver and LP_solver
TEST_F(CAPIOptionsTests, AllOptionsCanBeQueried) {
   Options default_options;
   DefaultOptions::load(default_options);
   std::set<std::string> options_not_set{};
   const uno_int number_options = uno_get_number_options();
   for (uno_int index = 0; index < number_options; ++index) {
      const char* name{nullptr};
      uno_int type{UNO_OPTION_TYPE_NOT_FOUND};
      ASSERT_EQ(uno_get_option(index, &name, &type), UNO_STATUS_SUCCESS) << index;
      uno_int status{UNO_STATUS_ERROR};
      if (type == UNO_OPTION_TYPE_INTEGER) {
         uno_int value{};
         status = uno_get_solver_integer_option(this->solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_DOUBLE) {
         double value{};
         status = uno_get_solver_double_option(this->solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_BOOL) {
         bool value{};
         status = uno_get_solver_bool_option(this->solver, name, &value);
      }
      else if (type == UNO_OPTION_TYPE_STRING) {
         const char* value{nullptr};
         status = uno_get_solver_string_option(this->solver, name, &value);
         if (status == UNO_STATUS_SUCCESS) {
            EXPECT_NE(value, nullptr) << name;
         }
      }
      else {
         ADD_FAILURE() << "unknown type for " << name;
      }
      const uno_int expected_status = default_options.contains(name) ? UNO_STATUS_SUCCESS : UNO_STATUS_NOT_SET;
      EXPECT_EQ(status, expected_status) << name;
      if (status == UNO_STATUS_NOT_SET) {
         options_not_set.insert(name);
      }
   }
   for (const char* preset_dependent_option: {"constraint_relaxation_strategy", "inequality_handling_method",
         "globalization_mechanism", "globalization_strategy", "hessian_model", "inertia_correction_strategy"}) {
      EXPECT_EQ(options_not_set.count(preset_dependent_option), 1) << preset_dependent_option;
   }
   EXPECT_EQ(options_not_set.count("option_file"), 1);
}

TEST_F(CAPIOptionsTests, StringOverriddenBySolverIsReportedAfterTheSolve) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   // without a Hessian, the solver falls back to L-BFGS
   uno_model* model = new_unconstrained_model(UNO_PROBLEM_NONLINEAR, number_variables, UNO_ZERO_BASED_INDEXING);
   double constraints_lower_bounds[] = {1., 0.};
   double constraints_upper_bounds[] = {Inf, Inf};
   uno_int jacobian_row_indices[] = {0, 1, 0, 1};
   uno_int jacobian_column_indices[] = {0, 0, 1, 1};
   double x0[] = {-2., 1.};
   uno_set_objective(model, UNO_MINIMIZE, objective_function, objective_gradient);
   uno_set_constraints(model, number_constraints, constraint_functions, constraints_lower_bounds,
      constraints_upper_bounds, 4, jacobian_row_indices, jacobian_column_indices, jacobian);
   uno_set_variable_upper_bound(model, 0, 0.5);
   uno_set_initial_primal_iterate(model, x0);
   ASSERT_EQ(uno_set_solver_preset(this->solver, available_preset()), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(this->solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(this->string_option("hessian_model"), "exact");
   ASSERT_EQ(uno_optimize(this->solver, model), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("hessian_model"), "LBFGS");
   // after a change of options, the value of the user/preset/default options is reported again
   ASSERT_EQ(uno_set_solver_integer_option(this->solver, "max_iterations", 100), UNO_STATUS_SUCCESS);
   EXPECT_EQ(this->string_option("hessian_model"), "exact");
   uno_destroy_model(model);
}

// after a successful solve, the getters return the options used by the solve, including the values picked by the
// "auto" preset, until the options are modified or the next optimization
TEST(CAPIOptimize, AutoPresetValuesCanBeReadAfterTheSolve) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_integer_option(solver, "max_iterations", 123), UNO_STATUS_SUCCESS);
   const char* value{nullptr};
   ASSERT_EQ(uno_get_solver_string_option(solver, "preset", &value), UNO_STATUS_SUCCESS);
   ASSERT_STREQ(value, "auto");
   value = nullptr;
   for (const char* option_name: {"globalization_mechanism", "globalization_strategy", "inequality_handling_method"}) {
      EXPECT_EQ(uno_get_solver_string_option(solver, option_name, &value), UNO_STATUS_NOT_SET) << option_name;
   }
   EXPECT_EQ(value, nullptr);

   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   // the values picked by the "auto" preset
   for (const char* option_name: {"globalization_mechanism", "globalization_strategy", "inequality_handling_method",
         "constraint_relaxation_strategy", "inertia_correction_strategy"}) {
      value = nullptr;
      ASSERT_EQ(uno_get_solver_string_option(solver, option_name, &value), UNO_STATUS_SUCCESS) << option_name;
      const std::vector<std::string> possible_values = Options::get_possible_values(option_name);
      EXPECT_NE(std::find(possible_values.begin(), possible_values.end(), std::string{value}), possible_values.end())
         << option_name << " = " << value;
   }
   // the model has a Hessian
   ASSERT_EQ(uno_get_solver_string_option(solver, "hessian_model", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, "exact");
   // the user and default options used by the solve
   uno_int max_iterations{};
   EXPECT_EQ(uno_get_solver_integer_option(solver, "max_iterations", &max_iterations), UNO_STATUS_SUCCESS);
   EXPECT_EQ(max_iterations, 123);
   Options default_options;
   DefaultOptions::load(default_options);
   bool print_solution{};
   EXPECT_EQ(uno_get_solver_bool_option(solver, "print_solution", &print_solution), UNO_STATUS_SUCCESS);
   EXPECT_EQ(print_solution, default_options.get_bool("print_solution"));
   // a numerical option set by the preset picked by "auto"
   double primal_tolerance{};
   EXPECT_EQ(uno_get_solver_double_option(solver, "primal_tolerance", &primal_tolerance), UNO_STATUS_SUCCESS);
   EXPECT_GT(primal_tolerance, 0.);
   // options that are not set by the solve either
   EXPECT_EQ(uno_get_solver_string_option(solver, "option_file", &value), UNO_STATUS_NOT_SET);

   // modifying an option discards the options of the solve
   ASSERT_EQ(uno_set_solver_integer_option(solver, "max_iterations", 50), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_solver_string_option(solver, "globalization_mechanism", &value), UNO_STATUS_NOT_SET);
   EXPECT_EQ(uno_get_solver_integer_option(solver, "max_iterations", &max_iterations), UNO_STATUS_SUCCESS);
   EXPECT_EQ(max_iterations, 50);
   // so does a failed optimization
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_solver_string_option(solver, "globalization_mechanism", &value), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_optimize(solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_get_solver_string_option(solver, "globalization_mechanism", &value), UNO_STATUS_NOT_SET);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

namespace {
   // state shared with the termination callback through user_data
   struct OptionModifyingState {
      uno_solver* solver{nullptr};
      int number_calls{0};
   };

   // a termination callback that modifies the options of the solver during the solve
   uno_int option_modifying_termination(const uno_iterate* /*iterate*/, void* user_data) {
      auto* state = static_cast<OptionModifyingState*>(user_data);
      ++state->number_calls;
      uno_set_solver_integer_option(state->solver, "max_iterations", 7);
      return 0;
   }
} // namespace

// options modified during the solve (here from a callback) do not correspond to the solve: after the solve, the getters
// return the value set by the user, otherwise by the preset, otherwise the default value. The "auto" preset distinguishes
// the two: its values are known only after the solve. Whether the solve converges is irrelevant (it depends on the
// method picked by "auto" for the available subproblem solvers)
TEST(CAPIOptimize, OptionsModifiedDuringTheSolveAreReportedAfterTheSolve) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   OptionModifyingState state{solver, 0};
   ASSERT_EQ(uno_set_solver_callbacks(solver, nullptr, option_modifying_termination, &state), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   // the options were modified during the solve, and the result of the solve is available
   ASSERT_GT(state.number_calls, 0);
   uno_int optimization_status{-1};
   ASSERT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_SUCCESS);
   // the value set during the solve
   uno_int max_iterations{};
   EXPECT_EQ(uno_get_solver_integer_option(solver, "max_iterations", &max_iterations), UNO_STATUS_SUCCESS);
   EXPECT_EQ(max_iterations, 7);
   // not the values picked by the "auto" preset for the solve
   const char* value{nullptr};
   EXPECT_EQ(uno_get_solver_string_option(solver, "globalization_mechanism", &value), UNO_STATUS_NOT_SET);
   // the next solve without option modification: its options are reported
   ASSERT_EQ(uno_set_solver_callbacks(solver, nullptr, nullptr, nullptr), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_get_solver_string_option(solver, "globalization_mechanism", &value), UNO_STATUS_SUCCESS);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

// an option overridden by the solver is reported after the solve, even if it had no value (here with the "auto" preset)
TEST(CAPIOptimize, OverrideOfAnOptionWithoutValueIsReportedAfterTheSolve) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   // hs015 without a Hessian: the solver falls back to L-BFGS
   uno_model* model = new_unconstrained_model(UNO_PROBLEM_NONLINEAR, number_variables, UNO_ZERO_BASED_INDEXING);
   double constraints_lower_bounds[] = {1., 0.};
   double constraints_upper_bounds[] = {Inf, Inf};
   uno_int jacobian_row_indices[] = {0, 1, 0, 1};
   uno_int jacobian_column_indices[] = {0, 0, 1, 1};
   double x0[] = {-2., 1.};
   uno_set_objective(model, UNO_MINIMIZE, objective_function, objective_gradient);
   uno_set_constraints(model, number_constraints, constraint_functions, constraints_lower_bounds,
      constraints_upper_bounds, 4, jacobian_row_indices, jacobian_column_indices, jacobian);
   uno_set_variable_upper_bound(model, 0, 0.5);
   uno_set_initial_primal_iterate(model, x0);
   uno_solver* solver = new_solver();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   const char* value{nullptr};
   ASSERT_EQ(uno_get_solver_string_option(solver, "hessian_model", &value), UNO_STATUS_NOT_SET);
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "hessian_model", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, "LBFGS");
   uno_destroy_solver(solver);
   uno_destroy_model(model);
}

TEST(CAPIOptimize, NullArgumentsAreRejected) {
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   EXPECT_EQ(uno_optimize(nullptr, model), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_optimize(solver, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   EXPECT_EQ(uno_optimize(nullptr, nullptr), UNO_STATUS_INVALID_ARGUMENT);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

TEST(CAPIOptimize, ModelWithoutObjectiveAndConstraintsIsRejected) {
   uno_solver* solver = new_solver();
   uno_model* model = new_unconstrained_model(UNO_PROBLEM_NONLINEAR, 2, UNO_ZERO_BASED_INDEXING);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_INVALID_MODEL);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

// without any subproblem solver, the "auto" preset cannot be resolved
TEST(CAPIOptimize, AutoPresetWithoutSubproblemSolverIsRejected) {
   if (available_preset() != nullptr) {
      GTEST_SKIP() << "a subproblem solver is available";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_INVALID_OPTIONS);
   uno_int optimization_status{-1};
   EXPECT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_NOT_AVAILABLE);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

// an error raised during the optimization (here, an unavailable linear solver) is reported by the optimization status
TEST(CAPIOptimize, UnavailableLinearSolverIsReportedByTheOptimizationStatus) {
   const std::vector<std::string> available_solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers();
   if (available_solvers.empty()) {
      GTEST_SKIP() << "no linear solver available for the ipopt preset";
   }
   const char* unavailable_solver{nullptr};
   for (const char* linear_solver: {"MA57", "MA27", "MA86", "SSIDS", "MUMPS", "SMF"}) {
      if (std::find(available_solvers.begin(), available_solvers.end(), linear_solver) == available_solvers.end()) {
         unavailable_solver = linear_solver;
         break;
      }
   }
   if (unavailable_solver == nullptr) {
      GTEST_SKIP() << "all the linear solvers are available";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_preset(solver, "ipopt"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(solver, "linear_solver", unavailable_solver), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   uno_int optimization_status{-1};
   EXPECT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_ALGORITHMIC_ERROR);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

// the default linear solver is picked when the solve starts, once all the options (e.g. libhsl_path) are known: before
// the solve, linear_solver has no value (unless the user sets it). After the solve, it is the solver picked by Uno
TEST(CAPIOptimize, DefaultLinearSolverIsPickedAtTheSolve) {
   const std::vector<std::string> available_solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers();
   if (available_solvers.empty()) {
      GTEST_SKIP() << "no linear solver available for the ipopt preset";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_preset(solver, "ipopt"), UNO_STATUS_SUCCESS);
   const char* value{nullptr};
   EXPECT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_NOT_SET);
   EXPECT_EQ(value, nullptr);

   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   uno_int optimization_status{-1};
   ASSERT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, available_solvers.front().c_str());

   // a value set by the user is kept
   const std::string user_solver = available_solvers.back();
   ASSERT_EQ(uno_set_solver_string_option(solver, "linear_solver", user_solver.c_str()), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, user_solver.c_str());
   ASSERT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_get_solver_string_option(solver, "linear_solver", &value), UNO_STATUS_SUCCESS);
   EXPECT_STREQ(value, user_solver.c_str());
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}

// #1070: an invalid logger used to throw from uno_optimize. It is now rejected by the setter and the solve goes ahead
TEST(CAPIOptimize, SolveAfterRejectedOption) {
   if (available_preset() == nullptr) {
      GTEST_SKIP() << "no subproblem solver available";
   }
   uno_solver* solver = new_solver();
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_solver_preset(solver, available_preset()), UNO_STATUS_SUCCESS);
   ASSERT_EQ(uno_set_solver_string_option(solver, "logger", "SILENT"), UNO_STATUS_SUCCESS);
   EXPECT_EQ(uno_set_solver_string_option(solver, "logger", "SOLENT"), UNO_STATUS_INVALID_VALUE);
   EXPECT_EQ(uno_optimize(solver, model), UNO_STATUS_SUCCESS);
   uno_int optimization_status{-1};
   uno_int solution_status{-1};
   EXPECT_EQ(uno_get_optimization_status(solver, &optimization_status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(optimization_status, UNO_OPTIMIZATION_SUCCESS);
   EXPECT_EQ(uno_get_solution_status(solver, &solution_status), UNO_STATUS_SUCCESS);
   EXPECT_EQ(solution_status, UNO_SOLUTION_FEASIBLE_KKT_POINT);
   uno_destroy_model(model);
   uno_destroy_solver(solver);
}
