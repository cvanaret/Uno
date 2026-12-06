// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include "Options.hpp"
#include "DefaultOptions.hpp"
#include "linear_algebra/Vector.hpp"
#include "tools/Infinity.hpp"
#include "tools/Logger.hpp"
#include "tools/Strings.hpp"

namespace uno {
   const std::unordered_map<std::string, OptionType> Options::option_types = {
      {"primal_tolerance", OptionType::DOUBLE},
      {"dual_tolerance", OptionType::DOUBLE},
      {"tight_unscaled_stationarity_tolerance", OptionType::DOUBLE},
      {"tight_unscaled_primal_infeasibility_tolerance", OptionType::DOUBLE},
      {"tight_unscaled_complementarity_tolerance", OptionType::DOUBLE},
      {"acceptable_tolerance", OptionType::DOUBLE},
      {"acceptable_unscaled_stationarity_tolerance", OptionType::DOUBLE},
      {"acceptable_unscaled_primal_infeasibility_tolerance", OptionType::DOUBLE},
      {"acceptable_unscaled_complementarity_tolerance", OptionType::DOUBLE},
      {"acceptable_objective_change_tolerance", OptionType::DOUBLE},
      {"acceptable_iteration_threshold", OptionType::INTEGER},
      {"roundoff_feasibility_factor", OptionType::DOUBLE},
      {"initial_point_perturbation_attempts", OptionType::INTEGER},
      {"max_iterations", OptionType::INTEGER},
      {"time_limit", OptionType::DOUBLE},
      {"print_solution", OptionType::BOOL},
      {"handle_interrupts", OptionType::BOOL},
      {"diverging_iterate_threshold", OptionType::DOUBLE},
      {"unbounded_objective_threshold", OptionType::DOUBLE},
      {"unbounded_objective_relative_decrease", OptionType::DOUBLE},
      {"unbounded_objective_iteration_threshold", OptionType::INTEGER},
      {"logger", OptionType::STRING},
      {"constraint_relaxation_strategy", OptionType::STRING},
      {"inequality_handling_method", OptionType::STRING},
      {"globalization_mechanism",OptionType::STRING},
      {"globalization_strategy", OptionType::STRING},
      {"hessian_model", OptionType::STRING},
      {"inertia_correction_strategy", OptionType::STRING},
      {"progress_norm", OptionType::STRING},
      {"residual_norm", OptionType::STRING},
      {"residual_scaling_threshold", OptionType::DOUBLE},
      {"protect_actual_reduction_against_roundoff", OptionType::BOOL},
      {"protected_actual_reduction_macheps_coefficient", OptionType::DOUBLE},
      {"print_subproblem", OptionType::BOOL},
      {"use_function_scaling", OptionType::BOOL},
      {"function_scaling_threshold", OptionType::DOUBLE},
      {"function_scaling_lower_bound", OptionType::DOUBLE},
      {"print_minor_iterations", OptionType::BOOL},
      {"print_extended_statistics", OptionType::BOOL},
      {"armijo_decrease_fraction", OptionType::DOUBLE},
      {"armijo_tolerance", OptionType::DOUBLE},
      {"switching_delta", OptionType::DOUBLE},
      {"switching_merit_exponent", OptionType::DOUBLE},
      {"switching_infeasibility_exponent", OptionType::DOUBLE},
      {"sufficient_infeasibility_decrease_ratio", OptionType::DOUBLE},
      {"merit_infeasibility_reduction_fraction", OptionType::DOUBLE},
      {"filter_beta", OptionType::DOUBLE},
      {"filter_gamma", OptionType::DOUBLE},
      {"filter_ubd", OptionType::DOUBLE},
      {"filter_fact", OptionType::DOUBLE},
      {"filter_capacity", OptionType::INTEGER},
      {"filter_sufficient_infeasibility_decrease_factor", OptionType::DOUBLE},
      {"filter_switch_back_infeasibility_threshold", OptionType::DOUBLE},
      {"filter_reset_iteration_threshold", OptionType::INTEGER},
      {"max_number_filter_resets", OptionType::INTEGER},
      {"fletcher_filter_max_number_resets", OptionType::INTEGER},
      {"filter_ubd_raise_trigger", OptionType::INTEGER},
      {"filter_ubd_raise_factor", OptionType::DOUBLE},
      {"filter_ubd_max_raises", OptionType::INTEGER},
      {"filter_merit_max_increase", OptionType::DOUBLE},
      {"filter_margin_uses_entry_infeasibility", OptionType::BOOL},
      {"funnel_kappa", OptionType::DOUBLE},
      {"funnel_beta", OptionType::DOUBLE},
      {"funnel_gamma", OptionType::DOUBLE},
      {"funnel_ubd", OptionType::DOUBLE},
      {"funnel_fact", OptionType::DOUBLE},
      {"funnel_update_strategy", OptionType::STRING},
      {"funnel_require_acceptance_wrt_current_iterate", OptionType::BOOL},
      {"LS_backtracking_ratio", OptionType::DOUBLE},
      {"LS_scale_duals_with_step_length", OptionType::BOOL},
      {"LS_min_step_length_safety_factor", OptionType::DOUBLE},
      {"LS_watchdog_shortened_iterations_trigger", OptionType::INTEGER},
      {"LS_watchdog_max_trial_iterations", OptionType::INTEGER},
      {"LS_soft_restoration", OptionType::BOOL},
      {"LS_soft_restoration_error_reduction_factor", OptionType::DOUBLE},
      {"LS_soft_restoration_max_iterations", OptionType::INTEGER},
      {"quasi_newton_memory_size", OptionType::INTEGER},
      {"quasi_newton_delta_lower_bound", OptionType::DOUBLE},
      {"quasi_newton_delta_upper_bound", OptionType::DOUBLE},
      {"LBFGS_max_skips_before_reset", OptionType::INTEGER},
      {"LBFGS_damping_threshold", OptionType::DOUBLE},
      {"LSR1_pivot_max_magnitude", OptionType::DOUBLE},
      {"regularization_failure_threshold", OptionType::DOUBLE},
      {"regularization_increase_factor", OptionType::DOUBLE},
      {"primal_regularization_initial_factor", OptionType::DOUBLE},
      {"dual_regularization_fraction", OptionType::DOUBLE},
      {"primal_regularization_lower_bound", OptionType::DOUBLE},
      {"primal_regularization_decrease_factor", OptionType::DOUBLE},
      {"primal_regularization_fast_increase_factor", OptionType::DOUBLE},
      {"primal_regularization_slow_increase_factor", OptionType::DOUBLE},
      {"primal_regularization_fast_increase_trigger", OptionType::INTEGER},
      {"regularize_all_variables", OptionType::BOOL},
      {"iterative_refinement_min_steps", OptionType::INTEGER},
      {"iterative_refinement_max_steps", OptionType::INTEGER},
      {"iterative_refinement_residual_ratio_max", OptionType::DOUBLE},
      {"iterative_refinement_residual_ratio_singular", OptionType::DOUBLE},
      {"iterative_refinement_improvement_factor", OptionType::DOUBLE},
      {"TR_radius", OptionType::DOUBLE},
      {"TR_increase_factor", OptionType::DOUBLE},
      {"TR_max_radius_oscillations", OptionType::INTEGER},
      {"TR_second_order_corrections", OptionType::BOOL},
      {"TR_radius_freeze_iterations", OptionType::INTEGER},
      {"TR_decrease_factor", OptionType::DOUBLE},
      {"TR_aggressive_decrease_factor", OptionType::DOUBLE},
      {"TR_activity_tolerance", OptionType::DOUBLE},
      {"TR_min_radius", OptionType::DOUBLE},
      {"TR_radius_reset_threshold", OptionType::DOUBLE},
      {"TR_h_type_step_factor", OptionType::DOUBLE},
      {"TR_h_type_step_exponent", OptionType::DOUBLE},
      {"switch_to_optimality_requires_linearized_feasibility", OptionType::BOOL},
      {"l1_constraint_violation_coefficient", OptionType::DOUBLE},
      {"use_proximal_term", OptionType::BOOL},
      {"barrier_function", OptionType::STRING},
      {"barrier_initial_parameter", OptionType::DOUBLE},
      {"barrier_default_multiplier", OptionType::DOUBLE},
      {"barrier_tau_min", OptionType::DOUBLE},
      {"barrier_k_sigma", OptionType::DOUBLE},
      {"barrier_k_mu", OptionType::DOUBLE},
      {"barrier_theta_mu", OptionType::DOUBLE},
      {"barrier_k_epsilon", OptionType::DOUBLE},
      {"barrier_update_fraction", OptionType::DOUBLE},
      {"barrier_regularization_exponent", OptionType::DOUBLE},
      {"barrier_small_direction_factor", OptionType::DOUBLE},
      {"barrier_push_variable_to_interior_k1", OptionType::DOUBLE},
      {"barrier_push_variable_to_interior_k2", OptionType::DOUBLE},
      {"barrier_damping_factor", OptionType::DOUBLE},
      {"barrier_small_infeasibility_factor", OptionType::DOUBLE},
      {"least_squares_multipliers_max_norm", OptionType::DOUBLE},
      {"bound_multiplier_max_norm", OptionType::DOUBLE},
      {"constraint_violation_tolerance", OptionType::DOUBLE},
      {"bound_relaxation_factor", OptionType::DOUBLE},
      {"BQPD_kmax_heuristic", OptionType::STRING},
      {"BQPD_tolerance", OptionType::DOUBLE},
      {"BQPD_scale_constraints", OptionType::BOOL},
      {"HiGHS_feasibility_tolerance", OptionType::DOUBLE},
      {"HiGHS_warm_start", OptionType::BOOL},
      {"QP_solver", OptionType::STRING},
      {"LP_solver", OptionType::STRING},
      {"linear_solver", OptionType::STRING},
      {"preset", OptionType::STRING},
      {"option_file", OptionType::STRING},
      {"write_solution_to_file", OptionType::BOOL},
      {"SOC_max_iterations", OptionType::INTEGER},
      {"SOC_infeasibility_fraction", OptionType::DOUBLE},
      {"libhsl_path", OptionType::STRING},
      {"MA57_use_scaling", OptionType::BOOL},
      {"MUMPS_use_scaling", OptionType::BOOL},
      {"dump_kkt_path", OptionType::STRING},
      {"dump_kkt_frequency", OptionType::INTEGER},
      {"linear_system_scaling", OptionType::STRING},
      {"linear_system_scaling_on_demand", OptionType::BOOL},
      {"linear_system_scaling_delayed_pivots_threshold", OptionType::DOUBLE},
      {"linear_system_scaling_fill_growth_threshold", OptionType::DOUBLE},
      {"linear_system_scaling_fill_growth_minimum_entries", OptionType::INTEGER},
   };

   namespace {
      // possible values of the string options whose values are enumerated. The other string options (option_file,
      // libhsl_path, dump_kkt_path) accept any string. The values are the ones known to Uno, regardless of whether they
      // are available in this build (e.g. a solver that was not compiled in, or an HSL library loaded at runtime from
      // libhsl_path): availability is checked when the solver is created.
      const std::unordered_map<std::string, std::vector<std::string>> possible_string_values = {
         {"logger", {"SILENT", "DISCRETE", "WARNING", "INFO", "DEBUG", "DEBUG2", "DEBUG3"}},
         {"constraint_relaxation_strategy", {"feasibility_restoration"}},
         {"inequality_handling_method", {"inequality_constrained", "interior_point"}},
         {"globalization_mechanism", {"TR", "LS"}},
         {"globalization_strategy", {"merit_function", "fletcher_filter_method", "waechter_filter_method",
            "funnel_method"}},
         {"hessian_model", {"exact", "LBFGS", "LSR1", "identity", "zero"}},
         {"inertia_correction_strategy", {"primal", "primal_dual", "none"}},
         {"progress_norm", {"L1", "L2", "L2_squared", "INF"}},
         // the residuals are compared with tolerances expressed in a norm (not in a squared norm)
         {"residual_norm", {"L1", "L2", "INF"}},
         {"barrier_function", {"log"}},
         {"funnel_update_strategy", {"standard", "relaxed", "margin"}},
         {"BQPD_kmax_heuristic", {"filtersqp", "minotaur"}},
         {"QP_solver", {"BQPD", "HIGHS", "HiGHS"}},
         {"LP_solver", {"BQPD", "HIGHS", "HiGHS"}},
         {"linear_solver", {"MA57", "MA27", "MA86", "MUMPS", "SSIDS", "HIPO", "HiPO"}},
         {"preset", {"auto", "filtersqp", "ipopt", "funnelsqp", "filterslp"}},
         {"linear_system_scaling", {"none", "ruiz", "matching"}},
      };
   }

   std::vector<std::string> Options::get_possible_values(const std::string& option_name) {
      std::vector<std::string> values{};
      const auto possible_values = possible_string_values.find(option_name);
      if (possible_values != possible_string_values.end()) {
         for (const std::string& possible_value: possible_values->second) {
            values.push_back(possible_value);
         }
      }
      return values;
   }

   void Options::check_string_option_value(const std::string& option_name, const std::string& option_value) {
      const auto possible_values = possible_string_values.find(option_name);
      if (possible_values == possible_string_values.end()) {
         return; // any string is accepted
      }
      for (const std::string& possible_value: possible_values->second) {
         if (option_value == possible_value) {
            return;
         }
      }
      throw InvalidOptionValue("The value " + option_value + " of option " + option_name + " is not valid. Possible values: " +
         join(get_possible_values(option_name), ", "));
   }

   // setters
   namespace {
      // range of a numerical option: (lower, upper), with inclusive or exclusive bounds
      struct Range {
         double lower;
         bool lower_inclusive;
         double upper;
         bool upper_inclusive;

         [[nodiscard]] bool contains(double value) const {
            return (this->lower_inclusive ? this->lower <= value : this->lower < value) &&
               (this->upper_inclusive ? value <= this->upper : value < this->upper);
         }

         [[nodiscard]] std::string to_string() const {
            const auto bound = [](double value) {
               std::ostringstream stream;
               stream << value;
               return stream.str();
            };
            return std::string(this->lower_inclusive ? "[" : "(") + bound(this->lower) + ", " + bound(this->upper) +
               (this->upper_inclusive ? "]" : ")");
         }
      };

      constexpr Range open_unit_interval{0., false, 1., false};
      constexpr Range positive{0., false, Inf, true};
      constexpr Range positive_finite{0., false, Inf, false};
      constexpr Range unit_interval_without_zero{0., false, 1., true};
      constexpr Range nonnegative{0., true, Inf, true};
      constexpr Range greater_than_one{1., false, Inf, true};

      // the ranges of the numerical options whose invalid values would break the algorithms (e.g. an infinite loop or a
      // division by zero). The integer options are counts, sizes or enumerations: they are nonnegative. A NaN is never
      // a valid value
      const std::unordered_map<std::string, Range>& numerical_option_ranges() {
         static const std::unordered_map<std::string, Range> ranges{
            // fractions
            {"LS_backtracking_ratio", open_unit_interval},
            {"armijo_decrease_fraction", open_unit_interval},
            {"filter_beta", open_unit_interval},
            {"filter_gamma", open_unit_interval},
            {"funnel_beta", open_unit_interval},
            {"funnel_gamma", open_unit_interval},
            {"barrier_k_mu", open_unit_interval},
            {"barrier_tau_min", open_unit_interval},
            // the scaling factors lie in (0, 1]: the function scaling only shrinks the functions
            {"function_scaling_lower_bound", unit_interval_without_zero},
            // increase/decrease factors
            {"TR_increase_factor", greater_than_one},
            {"TR_decrease_factor", greater_than_one},
            {"TR_aggressive_decrease_factor", greater_than_one},
            {"regularization_increase_factor", greater_than_one},
            {"primal_regularization_fast_increase_factor", greater_than_one},
            {"primal_regularization_slow_increase_factor", greater_than_one},
            {"primal_regularization_decrease_factor", greater_than_one},
            // sizes and initial values (finite: an infinite value is never updated to a finite one)
            {"TR_radius", positive_finite},
            {"barrier_initial_parameter", positive_finite},
            // the initial point is pushed into the interior of the bounds: at most to the middle of two bounds
            {"barrier_push_variable_to_interior_k1", positive_finite},
            {"barrier_push_variable_to_interior_k2", Range{0., false, 0.5, true}},
            // the bound multipliers are reset into [mu/(k_sigma slack), k_sigma mu/slack]
            {"barrier_k_sigma", Range{1., true, Inf, false}},
            {"primal_regularization_initial_factor", positive_finite},
            {"function_scaling_threshold", positive_finite},
            {"quasi_newton_memory_size", Range{1., true, Inf, true}},
            // tolerances and limits
            {"primal_tolerance", nonnegative},
            {"dual_tolerance", nonnegative},
            {"acceptable_tolerance", nonnegative},
            {"TR_min_radius", nonnegative},
            {"TR_activity_tolerance", nonnegative},
            {"dual_regularization_fraction", nonnegative},
            {"time_limit", nonnegative},
            // thresholds and safeguards
            {"quasi_newton_delta_lower_bound", positive},
            {"quasi_newton_delta_upper_bound", positive},
            {"regularization_failure_threshold", positive},
            {"LS_min_step_length_safety_factor", positive},
            {"least_squares_multipliers_max_norm", positive},
            {"bound_multiplier_max_norm", positive},
         };
         return ranges;
      }

      void check_numerical_value(const std::string& option_name, double option_value, bool is_integer) {
         if (std::isnan(option_value)) {
            throw InvalidOptionValue("The value of option " + option_name + " is NaN");
         }
         const auto& ranges = numerical_option_ranges();
         const auto range = ranges.find(option_name);
         if (range != ranges.end()) {
            if (!range->second.contains(option_value)) {
               std::ostringstream stream;
               stream << option_value;
               throw InvalidOptionValue("The value " + stream.str() + " of option " + option_name + " is not in " +
                  range->second.to_string());
            }
         }
         else if (is_integer && option_value < 0.) {
            throw InvalidOptionValue("The value " + std::to_string(static_cast<long long>(option_value)) + " of option " +
               option_name + " is negative");
         }
      }
   } // namespace

   void Options::set_integer(const std::string& option_name, uno_int option_value) {
      check_option_type(option_name, OptionType::INTEGER);
      check_numerical_value(option_name, static_cast<double>(option_value), true);
      this->values[option_name] = option_value;
   }

   void Options::set_double(const std::string& option_name, double option_value) {
      check_option_type(option_name, OptionType::DOUBLE);
      check_numerical_value(option_name, option_value, false);
      this->values[option_name] = option_value;
   }

   void Options::set_bool(const std::string& option_name, bool option_value) {
      check_option_type(option_name, OptionType::BOOL);
      this->values[option_name] = option_value;
   }

   void Options::set_string(const std::string& option_name, std::string option_value) {
      check_option_type(option_name, OptionType::STRING);
      check_string_value(option_name, option_value);
      check_string_option_value(option_name, option_value);
      this->values[option_name] = std::move(option_value);
   }

   namespace {
      uno_int parse_integer(const std::string& option_name, const std::string& option_value) {
         std::istringstream stream(option_value);
         stream.imbue(std::locale::classic());
         long long value{};
         if (!(stream >> value) || !(stream >> std::ws).eof()) {
            throw InvalidOptionValue("The value " + option_value + " of option " + option_name + " is not an integer");
         }
         if (value < std::numeric_limits<uno_int>::min() || std::numeric_limits<uno_int>::max() < value) {
            throw InvalidOptionValue("The value " + option_value + " of option " + option_name + " is out of range");
         }
         return static_cast<uno_int>(value);
      }

      double parse_double(const std::string& option_name, const std::string& option_value) {
         if (option_value == "inf" || option_value == "infinity" || option_value == "+inf" || option_value == "+infinity") {
            return Inf;
         }
         if (option_value == "-inf" || option_value == "-infinity") {
            return -Inf;
         }
         std::istringstream stream(option_value);
         stream.imbue(std::locale::classic());
         double value{};
         if (!(stream >> value) || !(stream >> std::ws).eof()) {
            throw InvalidOptionValue("The value " + option_value + " of option " + option_name + " is not a number");
         }
         return value;
      }

      bool parse_bool(const std::string& option_name, const std::string& option_value) {
         if (option_value == "yes" || option_value == "true") {
            return true;
         }
         if (option_value == "no" || option_value == "false") {
            return false;
         }
         throw InvalidOptionValue("The value " + option_value + " of option " + option_name +
            " is not a boolean (expected yes/no/true/false)");
      }
   }

   std::string Options::renamed_option_hint(const std::string& option_name) {
      // old name -> new name
      static const std::unordered_map<std::string, std::string> renamed_options{
         {"gamma_alpha", "LS_min_step_length_safety_factor"},
         {"least_square_multiplier_max_norm", "least_squares_multipliers_max_norm"},
         {"primal_regularization_lb", "primal_regularization_lower_bound"},
         {"threshold_unsuccessful_attempts", "primal_regularization_fast_increase_trigger"},
      };
      const auto renamed_option = renamed_options.find(option_name);
      if (renamed_option == renamed_options.end()) {
         return "";
      }
      return " (renamed to " + renamed_option->second + " in Uno 3.0)";
   }

   // setter for option with unknown type
   void Options::set(const std::string& option_name, std::string option_value) {
      const auto type = option_types.find(option_name);
      if (type == option_types.end()) {
         throw OptionNotFound("The option with name " + abbreviate(option_name) + " does not exist" +
            renamed_option_hint(option_name));
      }
      // before parsing, so that the error messages of the parsers echo a value of bounded length
      check_string_value(option_name, option_value);
      switch (type->second) {
         case OptionType::INTEGER:
            this->set_integer(option_name, parse_integer(option_name, option_value));
            break;
         case OptionType::DOUBLE:
            this->set_double(option_name, parse_double(option_name, option_value));
            break;
         case OptionType::BOOL:
            this->set_bool(option_name, parse_bool(option_name, option_value));
            break;
         case OptionType::STRING:
            this->set_string(option_name, std::move(option_value));
            break;
      }
   }

   void Options::overwrite(const Options& other) {
      for (const auto& [key, value]: other.values) {
         this->values[key] = value;
      }
   }

   // getters

   uno_int Options::get_int(const std::string& option_name) const {
      return this->get<uno_int>(option_name);
   }

   size_t Options::get_unsigned_int(const std::string& option_name) const {
      const uno_int int_value = this->get<uno_int>(option_name);
      if (int_value < 0) {
         throw std::runtime_error("The unsigned int option with name " + option_name + " is negative");
      }
      return static_cast<size_t>(int_value);
   }

   double Options::get_double(const std::string& option_name) const {
      return this->get<double>(option_name);
   }

   bool Options::get_bool(const std::string& option_name) const {
      return this->get<bool>(option_name);
   }

   const std::string& Options::get_string(const std::string& option_name) const {
      return this->get<std::string>(option_name);
   }

   std::optional<uno_int> Options::get_int_optional(const std::string& option_name) const {
      return this->get_optional<uno_int>(option_name);
   }

   std::optional<size_t> Options::get_unsigned_int_optional(const std::string& option_name) const {
      const std::optional<uno_int> int_value = this->get_int_optional(option_name);
      if (!int_value.has_value()) {
         return std::nullopt;
      }
      if (*int_value < 0) {
         throw std::runtime_error("The unsigned int option with name " + option_name + " is negative");
      }
      return static_cast<size_t>(*int_value);
   }

   std::optional<double> Options::get_double_optional(const std::string& option_name) const {
      return this->get_optional<double>(option_name);
   }

   std::optional<bool> Options::get_bool_optional(const std::string& option_name) const {
      return this->get_optional<bool>(option_name);
   }

   std::optional<std::string> Options::get_string_optional(const std::string& option_name) const {
      return this->get_optional<std::string>(option_name);
   }

   bool Options::contains(const std::string& option_name) const {
      return this->values.find(option_name) != this->values.end();
   }

   OptionType Options::get_option_type(const std::string& option_name) {
      try {
         return option_types.at(option_name);
      }
      catch (const std::out_of_range&) {
         throw OptionNotFound("The type of the option with name " + abbreviate(option_name) +
            " could not be found" + renamed_option_hint(option_name));
      }
   }

   // argv[i] for i = offset..argc-1 are overwriting options
   std::vector<std::pair<std::string, std::string>> Options::get_command_line_options(int argc, char* argv[], size_t offset) {
      static const std::string delimiter = "=";
      std::vector<std::pair<std::string, std::string>> command_line_options;

      // build the (name, value) map
      for (size_t i = offset; i < static_cast<size_t>(argc); ++i) {
         const std::string argument = std::string(argv[i]);
         size_t position = argument.find_first_of(delimiter);
         if (position == std::string::npos) {
            throw std::runtime_error("The option " + argument + " does not contain the delimiter " + delimiter);
         }
         std::string option_name = argument.substr(0, position);
         std::string option_value = argument.substr(position + 1);
         command_line_options.emplace_back(std::move(option_name), std::move(option_value));
      }
      return command_line_options;
   }

   // splits a line of an option file into tokens separated by whitespace. A token that starts with # starts a comment (a
   // # inside a token, e.g. in a path, does not). A token may be double-quoted to contain whitespace or start with #; in
   // a quoted token, \" is a quote and \\ a backslash. Returns nullopt for an unterminated quoted token
   std::optional<std::vector<std::string>> Options::tokenize_option_line(const std::string& line) {
      std::vector<std::string> tokens;
      size_t position = 0;
      const auto is_space = [](char character) { return std::isspace(static_cast<unsigned char>(character)) != 0; };
      while (true) {
         while (position < line.size() && is_space(line[position])) {
            ++position;
         }
         if (position == line.size() || line[position] == '#') {
            return tokens;
         }
         std::string token;
         if (line[position] == '"') {
            ++position;
            bool terminated = false;
            while (position < line.size()) {
               const char character = line[position++];
               if (character == '"') {
                  terminated = true;
                  break;
               }
               if (character == '\\' && position < line.size() && (line[position] == '"' || line[position] == '\\')) {
                  token.push_back(line[position++]);
               }
               else {
                  token.push_back(character);
               }
            }
            // the closing quote must end the token
            if (!terminated || (position < line.size() && !is_space(line[position]))) {
               return std::nullopt;
            }
         }
         else {
            while (position < line.size() && !is_space(line[position])) {
               token.push_back(line[position++]);
            }
         }
         tokens.push_back(std::move(token));
      }
   }

   void Options::load_option_file(Options& options, const std::string& file_name) {
      std::ifstream file(file_name);
      if (!file) {
         throw InvalidOptionFile("The option file " + file_name + " was not found");
      }
      std::string line;
      size_t line_number = 0;
      while (std::getline(file, line)) {
         ++line_number;
         const std::optional<std::vector<std::string>> tokens = tokenize_option_line(line);
         if (!tokens.has_value() || (!tokens->empty() && tokens->size() != 2)) {
            throw InvalidOptionFile("Malformed line " + std::to_string(line_number) + " in option file " + file_name + ": " +
               abbreviate(line));
         }
         if (tokens->empty()) {
            continue;
         }
         options.set((*tokens)[0], (*tokens)[1]);
      }
      file.close();
   }

   std::string Options::to_string(const OptionValue& option_value) {
      if (const uno_int* value = std::get_if<uno_int>(&option_value)) {
         return std::to_string(*value);
      }
      if (const double* value = std::get_if<double>(&option_value)) {
         std::ostringstream stream;
         stream << std::setprecision(12) << *value;
         return stream.str();
      }
      if (const bool* value = std::get_if<bool>(&option_value)) {
         return *value ? "true" : "false";
      }
      if (const std::string* value = std::get_if<std::string>(&option_value)) {
         return *value;
      }
      return "<invalid>"; // valueless_by_exception
   }

   void Options::check_option_type(const std::string& option_name, OptionType expected_type) {
      const auto type = option_types.find(option_name);
      if (type == option_types.end()) {
         throw OptionNotFound("The option with name " + abbreviate(option_name) + " does not exist" +
            renamed_option_hint(option_name));
      }
      if (type->second != expected_type) {
         throw OptionWrongType("The option with name " + abbreviate(option_name) + " has a different type");
      }
   }

   // rejects values longer than max_string_length or that contain a null character (which would silently truncate them
   // when passed to C functions, e.g. a path passed to dlopen). Checked before the value is echoed in any error message
   void Options::check_string_value(const std::string& option_name, const std::string& option_value) {
      if (Options::max_string_length < option_value.size()) {
         throw InvalidOptionValue("The value of option " + option_name + " has " + std::to_string(option_value.size()) +
            " characters, more than the maximum " + std::to_string(Options::max_string_length));
      }
      if (option_value.find('\0') != std::string::npos) {
         throw InvalidOptionValue("The value of option " + option_name + " contains a null character");
      }
   }

   const std::vector<std::pair<std::string, OptionType>>& Options::sorted_option_types() {
      static const std::vector<std::pair<std::string, OptionType>> sorted_types = [] {
         std::vector<std::pair<std::string, OptionType>> types(Options::option_types.begin(), Options::option_types.end());
         std::sort(types.begin(), types.end(), [](const auto& option1, const auto& option2) {
            return option1.first < option2.first;
         });
         return types;
      }();
      return sorted_types;
   }

   std::string Options::to_string(OptionType type) {
      switch (type) {
         case OptionType::INTEGER:
            return "integer";
         case OptionType::DOUBLE:
            return "double";
         case OptionType::BOOL:
            return "bool";
         case OptionType::STRING:
            return "string";
      }
      return "unknown";
   }

   void Options::list_options() {
      for (const auto& [option_name, option_type]: Options::sorted_option_types()) {
         std::cout << option_name << '\t' << Options::to_string(option_type) << '\n';
      }
   }

   void Options::dump_default_options() {
      Options default_options;
      DefaultOptions::load(default_options);

      // sort the names for deterministic output
      std::vector<std::string> option_names;
      option_names.reserve(default_options.values.size());
      for (const auto& [option_name, option_value]: default_options.values) {
         option_names.push_back(option_name);
      }
      std::sort(option_names.begin(), option_names.end());

      for (const std::string& option_name: option_names) {
         std::cout << option_name << '\t' << to_string(default_options.values.at(option_name)) << '\n';
      }
   }

   void Options::print(const std::string& header) const {
      if (!this->values.empty()) {
         // sort the names for deterministic output
         std::vector<std::string> option_names;
         option_names.reserve(this->values.size());
         for (const auto& [option_name, option_value]: this->values) {
            option_names.push_back(option_name);
         }
         std::sort(option_names.begin(), option_names.end());

         std::string option_list{};
         for (const std::string& option_name: option_names) {
            option_list.append(option_name).append(" = ").append(to_string(this->values.at(option_name))).append("\n");
         }
         DISCRETE << header << ":\n" << option_list << '\n';
      }
   }

   OptionOverride::OptionOverride(std::string option_name, std::optional<std::string> old_value, std::string new_value,
      std::string reason): option_name(std::move(option_name)), old_value(std::move(old_value)), new_value(std::move(new_value)),
      reason(std::move(reason)) {
   }
} // namespace