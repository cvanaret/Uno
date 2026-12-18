// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <gtest/gtest.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <vector>
#include "ingredients/constraint_relaxation_strategies/ConstraintRelaxationStrategyFactory.hpp"
#include "ingredients/globalization_mechanisms/GlobalizationMechanismFactory.hpp"
#include "ingredients/globalization_strategies/GlobalizationStrategyFactory.hpp"
#include "ingredients/hessian_models/HessianSubproblemSolverJointFactory.hpp"
#include "ingredients/inequality_handling_methods/InequalityHandlingMethodFactory.hpp"
#include "ingredients/inertia_correction_strategies/InertiaCorrectionStrategyFactory.hpp"
#include "ingredients/subproblem_solvers/LPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Strings.hpp"
#include "tools/Exceptions.hpp"

using namespace uno;

namespace {
   // the string options that accept any string
   const std::vector<std::string> free_string_options{"option_file", "libhsl_path", "dump_kkt_path"};

   bool is_possible_value(const std::string& option_name, const std::string& value) {
      const std::vector<std::string> possible_values = Options::get_possible_values(option_name);
      return std::find(possible_values.begin(), possible_values.end(), value) != possible_values.end();
   }

   template <typename Container>
   void expect_possible_values(const std::string& option_name, const Container& values) {
      for (const auto& value: values) {
         EXPECT_TRUE(is_possible_value(option_name, value)) << value << " is not a possible value of " << option_name;
      }
   }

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

// regression test for #1070: a misspelled value is rejected when it is set, not when the solver runs
TEST(Options, InvalidLoggerValueIsRejectedWhenSet) {
   Options options;
   EXPECT_THROW(options.set_string("logger", "SOLENT"), InvalidOptionValue);
   EXPECT_FALSE(options.get_string_optional("logger").has_value());
   EXPECT_NO_THROW(options.set_string("logger", "SILENT"));
   EXPECT_EQ(options.get_string("logger"), "SILENT");
}

TEST(Options, InvalidValueLeavesThePreviousValue) {
   Options options;
   options.set_string("hessian_model", "LBFGS");
   EXPECT_THROW(options.set_string("hessian_model", "BFGS"), InvalidOptionValue);
   EXPECT_EQ(options.get_string("hessian_model"), "LBFGS");
}

TEST(Options, InvalidValueErrorListsThePossibleValues) {
   Options options;
   try {
      options.set_string("globalization_mechanism", "trust_region");
      FAIL() << "the value should have been rejected";
   }
   catch (const InvalidOptionValue& exception) {
      const std::string message = exception.what();
      EXPECT_NE(message.find("trust_region"), std::string::npos);
      EXPECT_NE(message.find("TR, LS"), std::string::npos);
   }
}

TEST(Options, AllPossibleValuesAreAccepted) {
   for (const auto& [option_name, option_type]: Options::option_types) {
      for (const std::string& value: Options::get_possible_values(option_name)) {
         Options options;
         EXPECT_NO_THROW(options.set_string(option_name, value)) << option_name << " = " << value;
      }
   }
}

TEST(Options, EnumeratedStringOptionsAreCaseSensitiveUnlessTheFactoryIsNot) {
   Options options;
   EXPECT_THROW(options.set_string("hessian_model", "lbfgs"), InvalidOptionValue);
   EXPECT_THROW(options.set_string("linear_solver", "ma57"), InvalidOptionValue);
   EXPECT_THROW(options.set_string("QP_solver", "bqpd"), InvalidOptionValue);
   // the factories accept HIGHS/HiGHS and HIPO/HiPO
   EXPECT_NO_THROW(options.set_string("QP_solver", "HIGHS"));
   EXPECT_NO_THROW(options.set_string("LP_solver", "HiGHS"));
   EXPECT_NO_THROW(options.set_string("linear_solver", "HiPO"));
}

TEST(Options, FreeStringOptionsAcceptAnyValue) {
   for (const std::string& option_name: free_string_options) {
      Options options;
      EXPECT_TRUE(Options::get_possible_values(option_name).empty()) << option_name;
      EXPECT_NO_THROW(options.set_string(option_name, "any value/at all.txt")) << option_name;
   }
}

// a new string option must either declare its possible values or be explicitly free
TEST(Options, EveryStringOptionHasPossibleValuesOrIsFree) {
   for (const auto& [option_name, option_type]: Options::option_types) {
      if (option_type == OptionType::STRING) {
         const bool is_free = std::find(free_string_options.begin(), free_string_options.end(), option_name) !=
            free_string_options.end();
         EXPECT_NE(is_free, !Options::get_possible_values(option_name).empty()) << option_name;
      }
      else {
         EXPECT_TRUE(Options::get_possible_values(option_name).empty()) << option_name;
      }
   }
}

TEST(Options, DefaultValuesArePossibleValues) {
   Options default_options;
   EXPECT_NO_THROW(DefaultOptions::load(default_options));
   for (const auto& [option_name, option_type]: Options::option_types) {
      if (option_type == OptionType::STRING && !Options::get_possible_values(option_name).empty()) {
         const std::optional<std::string> value = default_options.get_string_optional(option_name);
         if (value.has_value()) {
            EXPECT_TRUE(is_possible_value(option_name, *value)) << option_name << " = " << *value;
         }
      }
   }
}

TEST(Options, PresetValuesArePossibleValues) {
   for (const std::string& preset: Options::get_possible_values("preset")) {
      if (preset != "auto") {
         Options options;
         EXPECT_NO_THROW(Presets::set(options, preset)) << preset;
      }
   }
}

// the possible values must contain everything the factories can create (in any build)
TEST(Options, PossibleValuesContainTheFactoryStrategies) {
   expect_possible_values("constraint_relaxation_strategy", ConstraintRelaxationStrategyFactory::available_strategies);
   expect_possible_values("globalization_mechanism", GlobalizationMechanismFactory::available_strategies);
   expect_possible_values("globalization_strategy", GlobalizationStrategyFactory::available_strategies);
   expect_possible_values("hessian_model", HessianSubproblemSolverJointFactory::available_strategies);
   expect_possible_values("inertia_correction_strategy", InertiaCorrectionStrategyFactory::available_strategies);
   expect_possible_values("inequality_handling_method", InequalityHandlingMethodFactory::available_strategies(Options{}));
   expect_possible_values("QP_solver", QPSolverFactory::available_solvers);
   expect_possible_values("LP_solver", LPSolverFactory::available_solvers);
   expect_possible_values("linear_solver", SymmetricIndefiniteLinearSolverFactory::available_solvers());
}

TEST(Options, UnknownOptionIsNotFound) {
   Options options;
   EXPECT_THROW(options.set_string("loger", "SILENT"), OptionNotFound);
   EXPECT_THROW(options.set_integer("max_iteration", 10), OptionNotFound);
   EXPECT_THROW(options.set("max_iteration", "10"), OptionNotFound);
   EXPECT_THROW(static_cast<void>(options.get_option_type("max_iteration")), OptionNotFound);
}

TEST(Options, WrongTypeIsReported) {
   Options options;
   EXPECT_THROW(options.set_integer("primal_tolerance", 1), OptionWrongType);
   EXPECT_THROW(options.set_double("max_iterations", 10.), OptionWrongType);
   EXPECT_THROW(options.set_bool("logger", true), OptionWrongType);
   EXPECT_THROW(options.set_string("print_solution", "yes"), OptionWrongType);
}

TEST(Options, UnparsableValueIsInvalid) {
   Options options;
   EXPECT_THROW(options.set("max_iterations", "ten"), InvalidOptionValue);
   EXPECT_THROW(options.set("max_iterations", "99999999999999999999"), InvalidOptionValue);
   EXPECT_THROW(options.set("primal_tolerance", "small"), InvalidOptionValue);
   EXPECT_THROW(options.set("print_solution", "maybe"), InvalidOptionValue);
   EXPECT_THROW(options.set("logger", "SOLENT"), InvalidOptionValue);
   EXPECT_NO_THROW(options.set("logger", "INFO"));
}

TEST(Options, MissingOptionFileIsInvalid) {
   Options options;
   EXPECT_THROW(Options::load_option_file(options, "this_option_file_does_not_exist.opt"), InvalidOptionFile);
}

TEST(Options, MalformedOptionFileIsInvalid) {
   const TemporaryFile file("unotest_malformed_options.opt", "max_iterations 10 20\n");
   Options options;
   EXPECT_THROW(Options::load_option_file(options, file.name), InvalidOptionFile);
}

// a # starts a comment only at the start of a token, and a value can be quoted to contain spaces (e.g. paths)
TEST(Options, OptionFileValuesCanContainSpacesAndHashes) {
   const TemporaryFile file("unotest_quoted_options.opt",
      "# comment\n"
      "max_iterations 10 # trailing comment\n"
      "libhsl_path /opt/hsl#2/libhsl.so\n"
      "dump_kkt_path \"/home/my user/kkt dumps\"   #comment\n"
      "   \n"
      "logger \"DEBUG\"\n");
   Options options;
   Options::load_option_file(options, file.name);
   EXPECT_EQ(options.get_int("max_iterations"), 10);
   EXPECT_EQ(options.get_string("libhsl_path"), "/opt/hsl#2/libhsl.so");
   EXPECT_EQ(options.get_string("dump_kkt_path"), "/home/my user/kkt dumps");
   EXPECT_EQ(options.get_string("logger"), "DEBUG");
}

TEST(Options, OptionLineTokenization) {
   using Tokens = std::optional<std::vector<std::string>>;
   EXPECT_EQ(Options::tokenize_option_line(""), Tokens(std::vector<std::string>{}));
   EXPECT_EQ(Options::tokenize_option_line("  # only a comment"), Tokens(std::vector<std::string>{}));
   EXPECT_EQ(Options::tokenize_option_line("a b#c #d"), Tokens(std::vector<std::string>({"a", "b#c"})));
   EXPECT_EQ(Options::tokenize_option_line("a \"#b c\""), Tokens(std::vector<std::string>({"a", "#b c"})));
   EXPECT_EQ(Options::tokenize_option_line(R"(a "x\"y\\z")"), Tokens(std::vector<std::string>({"a", R"(x"y\z)"})));
   EXPECT_EQ(Options::tokenize_option_line("a \"\""), Tokens(std::vector<std::string>({"a", ""})));
   // unterminated quote, or text glued to the closing quote
   EXPECT_EQ(Options::tokenize_option_line("a \"b"), std::nullopt);
   EXPECT_EQ(Options::tokenize_option_line("a \"b\"c"), std::nullopt);
}

TEST(Options, OptionFileWithUnterminatedQuoteIsMalformed) {
   const TemporaryFile file("unotest_unterminated_quote.opt", "dump_kkt_path \"/home/kkt\n");
   Options options;
   EXPECT_THROW(Options::load_option_file(options, file.name), InvalidOptionFile);
}

TEST(Options, OptionFileWithInvalidValueIsRejected) {
   const TemporaryFile file("unotest_invalid_value_options.opt", "max_iterations 10\nlogger SOLENT\n");
   Options options;
   EXPECT_THROW(Options::load_option_file(options, file.name), InvalidOptionValue);
}

TEST(Options, ExceptionsDeriveFromTheStandardExceptions) {
   Options options;
   EXPECT_THROW(options.set_string("loger", "SILENT"), OutOfRange);
   EXPECT_THROW(options.set_integer("primal_tolerance", 1), InvalidArgument);
   EXPECT_THROW(options.set_string("logger", "SOLENT"), InvalidArgument);
   EXPECT_THROW(Options::load_option_file(options, "this_option_file_does_not_exist.opt"), InvalidArgument);
}

TEST(Options, Contains) {
   Options options;
   EXPECT_FALSE(options.contains("logger"));
   options.set_string("logger", "INFO");
   EXPECT_TRUE(options.contains("logger"));
   EXPECT_FALSE(options.contains("loger"));
}

// the message of an exception thrown by "function", or an empty string if it does not throw
template <typename Exception, typename Function>
std::string exception_message(Function&& function) {
   try {
      function();
   }
   catch (const Exception& exception) {
      return exception.what();
   }
   return "";
}

TEST(Options, StringValuesHaveABoundedLength) {
   Options options;
   const std::string longest(Options::max_string_length, 'a');
   const std::string too_long(Options::max_string_length + 1, 'a');
   EXPECT_NO_THROW(options.set_string("libhsl_path", longest));
   EXPECT_THROW(options.set_string("libhsl_path", too_long), InvalidOptionValue);
   EXPECT_EQ(options.get_string("libhsl_path"), longest); // unchanged
   EXPECT_THROW(options.set_string("logger", too_long), InvalidOptionValue);
   // setter for an option with unknown type (option files, AMPL command line)
   EXPECT_THROW(options.set("libhsl_path", too_long), InvalidOptionValue);
   EXPECT_THROW(options.set("max_iterations", too_long), InvalidOptionValue);
}

TEST(Options, StringValuesWithANullCharacterAreRejected) {
   Options options;
   // would be silently truncated when passed to a C function (e.g. dlopen)
   EXPECT_THROW(options.set_string("libhsl_path", std::string("lib\0hsl.so", 10)), InvalidOptionValue);
   EXPECT_THROW(options.set("libhsl_path", std::string("lib\0hsl.so", 10)), InvalidOptionValue);
}

TEST(Options, ErrorMessagesDoNotEchoLongStrings) {
   Options options;
   const std::string huge(1000000, 'a');
   for (const std::string& message: {
         exception_message<InvalidOptionValue>([&]() { options.set_string("logger", huge); }),
         exception_message<InvalidOptionValue>([&]() { options.set("max_iterations", huge); }),
         exception_message<OptionNotFound>([&]() { options.set_string(huge, "INFO"); }),
         exception_message<OptionNotFound>([&]() { options.set(huge, "INFO"); }),
         exception_message<OptionNotFound>([&]() { (void)Options::get_option_type(huge); })}) {
      EXPECT_FALSE(message.empty());
      EXPECT_LT(message.size(), 200u) << message.substr(0, 200);
   }
}

TEST(Options, OptionFileWithTooLongValueIsRejected) {
   const TemporaryFile file("unotest_too_long_value_options.opt",
      "libhsl_path " + std::string(Options::max_string_length + 1, 'a') + "\n");
   Options options;
   EXPECT_THROW(Options::load_option_file(options, file.name), InvalidOptionValue);
}

// the C API guarantees that every string it returns (e.g. by the option iterator) fits the maximum length
TEST(Options, OptionNamesFitTheMaximumLength) {
   for (const auto& [option_name, type]: Options::option_types) {
      EXPECT_LE(option_name.size(), Options::max_string_length) << option_name;
   }
}

TEST(Strings, AbbreviateDoesNotCutAUTF8Character) {
   EXPECT_EQ(abbreviate("short"), "short");
   // 63 ASCII characters, then "é" (2 bytes) across the 64-byte boundary
   const std::string string = std::string(63, 'a') + "\xC3\xA9" + std::string(100, 'b');
   const std::string abbreviated = abbreviate(string);
   EXPECT_EQ(abbreviated.substr(0, 63), std::string(63, 'a'));
   EXPECT_EQ(abbreviated.substr(63, 4), "... ");
   EXPECT_NE(abbreviated.find("(165 bytes)"), std::string::npos);
}

// numerical values that would break the algorithms (infinite loops, divisions by zero) are rejected when they are set
TEST(Options, InvalidNumericalValuesAreRejectedWhenSet) {
   Options options;
   const double nan = std::numeric_limits<double>::quiet_NaN();
   EXPECT_THROW(options.set_double("primal_tolerance", nan), InvalidOptionValue);
   EXPECT_THROW(options.set_double("unbounded_objective_threshold", nan), InvalidOptionValue);
   EXPECT_THROW(options.set_double("LS_backtracking_ratio", 1.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("LS_backtracking_ratio", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("TR_radius", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("primal_tolerance", -1e-8), InvalidOptionValue);
   EXPECT_THROW(options.set_integer("quasi_newton_memory_size", 0), InvalidOptionValue);
   EXPECT_THROW(options.set_integer("max_iterations", -1), InvalidOptionValue);
   EXPECT_THROW(options.set("time_limit", "-1"), InvalidOptionValue);
   EXPECT_THROW(options.set("LS_backtracking_ratio", "nan"), InvalidOptionValue);
   // the previous value is kept
   EXPECT_FALSE(options.contains("LS_backtracking_ratio"));

   // valid values (including the limits of closed ranges, 0 tolerances and the unbounded filter)
   options.set_double("primal_tolerance", 0.);
   options.set_double("LS_backtracking_ratio", 0.5);
   options.set_double("time_limit", std::numeric_limits<double>::infinity());
   options.set_double("unbounded_objective_threshold", -1e20);
   options.set_integer("quasi_newton_memory_size", 1);
   options.set_integer("filter_capacity", 0);
   options.set_integer("max_iterations", 0);
}

// option values that prevented the first iteration from finishing (review H3): a zero initial primal regularization
// (the inertia correction keeps selecting 0) and an infinite trust-region radius (the radius is divided after a
// rejected trial point and stays infinite)
TEST(Options, ValuesThatPreventTerminationAreRejected) {
   Options options;
   const double inf = std::numeric_limits<double>::infinity();
   EXPECT_THROW(options.set_double("primal_regularization_initial_factor", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("primal_regularization_initial_factor", -1e-4), InvalidOptionValue);
   EXPECT_THROW(options.set_double("primal_regularization_initial_factor", inf), InvalidOptionValue);
   EXPECT_THROW(options.set_double("TR_radius", inf), InvalidOptionValue);
   EXPECT_THROW(options.set("TR_radius", "inf"), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_initial_parameter", inf), InvalidOptionValue);
   // other options whose invalid values break the algorithms (division by zero, empty fraction-to-boundary step,
   // nonpositive thresholds)
   EXPECT_THROW(options.set_double("barrier_tau_min", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_tau_min", 1.5), InvalidOptionValue);
   EXPECT_THROW(options.set_double("dual_regularization_fraction", -1.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("quasi_newton_delta_lower_bound", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("regularization_failure_threshold", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("LS_min_step_length_safety_factor", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("TR_activity_tolerance", -1.), InvalidOptionValue);
   EXPECT_FALSE(options.contains("primal_regularization_initial_factor"));
   EXPECT_FALSE(options.contains("TR_radius"));

   // valid values
   options.set_double("primal_regularization_initial_factor", 1e-4);
   options.set_double("TR_radius", 1e30);
   options.set_double("barrier_tau_min", 0.99);
   options.set_double("dual_regularization_fraction", 0.);
   // infinity remains valid for the time limit
   options.set_double("time_limit", inf);
}

// these parameters of the interior-point method were only checked by assertions: in Release mode, an invalid value placed
// the initial point outside of the bounds, or emptied the interval into which the bound multipliers are reset
TEST(Options, InteriorPointSafeguardsAreValidated) {
   Options options;
   const double inf = std::numeric_limits<double>::infinity();
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k1", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k1", -1.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k1", inf), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k2", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k2", -1.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_push_variable_to_interior_k2", 0.6), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_k_sigma", -1.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_k_sigma", 0.5), InvalidOptionValue);
   EXPECT_THROW(options.set_double("barrier_k_sigma", inf), InvalidOptionValue);
   EXPECT_FALSE(options.contains("barrier_push_variable_to_interior_k1"));
   EXPECT_FALSE(options.contains("barrier_push_variable_to_interior_k2"));
   EXPECT_FALSE(options.contains("barrier_k_sigma"));

   // valid values (including the limits of the closed ranges)
   options.set_double("barrier_push_variable_to_interior_k1", 1e-2);
   options.set_double("barrier_push_variable_to_interior_k2", 0.5);
   options.set_double("barrier_k_sigma", 1.);
   options.set_double("barrier_k_sigma", 1e10);
}

// the residuals are compared with tolerances expressed in a norm: the squared L2 norm is not a valid residual norm (its
// unscaling by the objective scaling was also wrong: a squared residual scales with the square of the factor). It
// remains a valid norm of the progress measures (review H5)
TEST(Options, SquaredL2NormIsNotAResidualNorm) {
   Options options;
   EXPECT_THROW(options.set_string("residual_norm", "L2_squared"), InvalidOptionValue);
   EXPECT_THROW(options.set("residual_norm", "L2_squared"), InvalidOptionValue);
   EXPECT_FALSE(options.contains("residual_norm"));
   for (const char* norm: {"L1", "L2", "INF"}) {
      EXPECT_NO_THROW(options.set_string("residual_norm", norm)) << norm;
   }
   EXPECT_NO_THROW(options.set_string("progress_norm", "L2_squared"));
}

// the function scaling factors are min(1, threshold / gradient norm), bounded below by function_scaling_lower_bound: a
// lower bound above 1 produced factors above 1, flagged as "not scaled" and applied inconsistently (the objective and
// the constraint bounds scaled, the gradient and the constraint values not) (review M1)
TEST(Options, FunctionScalingParametersAreValidated) {
   Options options;
   const double inf = std::numeric_limits<double>::infinity();
   EXPECT_THROW(options.set_double("function_scaling_lower_bound", 2.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("function_scaling_lower_bound", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("function_scaling_lower_bound", -1e-8), InvalidOptionValue);
   EXPECT_THROW(options.set_double("function_scaling_threshold", 0.), InvalidOptionValue);
   EXPECT_THROW(options.set_double("function_scaling_threshold", inf), InvalidOptionValue);
   EXPECT_FALSE(options.contains("function_scaling_lower_bound"));
   EXPECT_FALSE(options.contains("function_scaling_threshold"));
   // limits of the valid ranges
   options.set_double("function_scaling_lower_bound", 1.);
   options.set_double("function_scaling_lower_bound", 1e-8);
   options.set_double("function_scaling_threshold", 1e-5);
}

// the default and preset values are valid
TEST(Options, DefaultAndPresetNumericalValuesAreValid) {
   Options options;
   EXPECT_NO_THROW(DefaultOptions::load(options));
   for (const std::string preset: {"filtersqp", "filterslp", "funnelsqp", "ipopt"}) {
      Options preset_options;
      EXPECT_NO_THROW(Presets::set(preset_options, preset)) << preset;
   }
}

// options renamed in Uno 3.0: the new names exist (with the default values of the old names), and the old names are
// rejected with a message that gives the new name
TEST(Options, RenamedOptions) {
   const std::vector<std::pair<std::string, std::string>> renamed_options{
      {"gamma_alpha", "LS_min_step_length_safety_factor"},
      {"least_square_multiplier_max_norm", "least_squares_multipliers_max_norm"},
      {"primal_regularization_lb", "primal_regularization_lower_bound"},
      {"threshold_unsuccessful_attempts", "primal_regularization_fast_increase_trigger"},
   };
   Options default_options;
   DefaultOptions::load(default_options);
   EXPECT_DOUBLE_EQ(default_options.get_double("LS_min_step_length_safety_factor"), 0.05);
   EXPECT_DOUBLE_EQ(default_options.get_double("least_squares_multipliers_max_norm"), 1e3);
   EXPECT_DOUBLE_EQ(default_options.get_double("primal_regularization_lower_bound"), 1e-20);
   EXPECT_EQ(default_options.get_unsigned_int("primal_regularization_fast_increase_trigger"), 8u);

   for (const auto& [old_name, new_name]: renamed_options) {
      EXPECT_EQ(Options::option_types.count(old_name), 0u) << old_name;
      EXPECT_EQ(Options::option_types.count(new_name), 1u) << new_name;
      Options options;
      try {
         options.set(old_name, "1");
         ADD_FAILURE() << old_name << " was accepted";
      }
      catch (const OptionNotFound& exception) {
         EXPECT_NE(std::string(exception.what()).find("renamed to " + new_name), std::string::npos) << exception.what();
      }
      EXPECT_THROW(static_cast<void>(Options::get_option_type(old_name)), OptionNotFound);
      EXPECT_EQ(Options::renamed_option_hint(new_name), "");
   }
}
