// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_H
#define UNO_H

#include <memory>
#include <optional>
#include "ingredients/globalization_mechanisms/GlobalizationMechanism.hpp"
#include "ingredients/globalization_strategies/GlobalizationStrategy.hpp"
#include "linear_algebra/Vector.hpp"
#include "optimization/Result.hpp"
#include "options/Options.hpp"

namespace uno {
   // forward declarations
   class Model;
   class Statistics;
   class Timer;
   class UserCallbacks;

   class Uno {
   public:
      Uno() = default;

      // solve with or without user callbacks
      Result solve(const Model& model, const Options& options);
      Result solve(const Model& model, const Options& options, UserCallbacks& user_callbacks);

      static std::string current_version();
      // prints the available strategies and subproblem solvers. The available linear solvers (and the inequality handling
      // methods that need them) depend on the user options, e.g. the HSL solvers of libhsl_path. Throws (and prints
      // nothing) if libhsl_path cannot be loaded
      static void print_available_strategies(const Options& user_options);
      [[nodiscard]] const std::string& get_method_description() const;

   private:
      std::unique_ptr<GlobalizationMechanism> globalization_mechanism{};
      std::string method_description{"strategy combination not initialized"};

      // returns std::nullopt upon success, the termination status otherwise
      [[nodiscard]] std::optional<OptimizationStatus> initialize(Statistics& statistics, const Model& model,
         Iterate& current_iterate, EvaluationCache& evaluation_cache, const Options& options,
         std::vector<OptionOverride>& option_overrides);
      [[nodiscard]] std::optional<OptimizationStatus> initialize_once(Statistics& statistics, const Model& model,
         Iterate& current_iterate, EvaluationCache& evaluation_cache, const Options& options,
         std::vector<OptionOverride>& option_overrides);
      void discard_ingredients(const Model& model, Iterate& current_iterate, EvaluationCache& evaluation_cache);
      [[nodiscard]] static Statistics create_statistics(const Model& model, bool print_extended_statistics);
      [[nodiscard]] static bool check_termination(const Iterate& trial_iterate, size_t iteration, size_t max_iterations,
         double current_time, double time_limit, bool user_interruption, OptimizationStatus& optimization_status,
         UserCallbacks& user_callbacks);
      [[nodiscard]] static Vector<double> compute_projected_initial_point(const Model& model);
      [[nodiscard]] static Vector<double> compute_interior_initial_point(const Model& model, const Options& options);
      [[nodiscard]] Result reformulate_and_solve(const Model& user_model, const Model& model, const Options& options,
         UserCallbacks& user_callbacks);
      [[nodiscard]] Result evaluate_single_point(const Model& user_model, const Model& model, const Options& options);
      [[nodiscard]] Result uno_solve(const Model& user_model, const Model& model, const Options& options,
         UserCallbacks& user_callbacks);
      [[nodiscard]] bool postprocess_solution(const Model& user_model, const Model& model, Iterate& iterate,
         Evaluations& evaluations, bool call_user_functions = true) const;
      [[nodiscard]] Result create_result(const Model& model, OptimizationStatus optimization_status, Iterate&& solution,
         Evaluations&& evaluations, size_t major_iterations, const Timers& timers, std::vector<OptionOverride>&& option_overrides) const;
      [[nodiscard]] Result create_failure_result(const Model& model, OptimizationStatus optimization_status, bool print_solution);
      static void postprocess_multipliers_signs(const Model& model, Result& result);
      void print_optimization_summary(const Result& result, bool print_solution) const;
   };
} // namespace

#endif // UNO_H