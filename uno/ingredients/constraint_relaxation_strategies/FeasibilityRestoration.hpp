// Copyright (c) 2018-2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_FEASIBILITYRESTORATION_H
#define UNO_FEASIBILITYRESTORATION_H

#include <optional>
#include <memory>
#include <vector>
#include "ConstraintRelaxationStrategy.hpp"
#include "PhaseIngredients.hpp"
#include "relaxed_problems/l1RelaxedProblem.hpp"
#include "ingredients/globalization_strategies/MeritFunction.hpp"
#include "ingredients/globalization_strategies/ProgressMeasures.hpp"
#include "linear_algebra/Vector.hpp"
#include "options/Options.hpp"

namespace uno {
   // forward declaration
   class InequalityHandlingMethod;

   enum class Phase {FEASIBILITY_RESTORATION = 1, OPTIMALITY = 2};

   class FeasibilityRestoration : public ConstraintRelaxationStrategy {
   public:
      bool reset_hessian_approximation() override;
      FeasibilityRestoration(const Model& model, bool use_trust_region, const Options& options,
         std::vector<OptionOverride>& option_overrides);
      ~FeasibilityRestoration() override;

      // options of the globalization strategy of the restoration phase: the infeasibility upper bound of the filter is
      // never raised
      [[nodiscard]] static Options restoration_globalization_options(const Options& options);

      void initialize(Statistics& statistics, Iterate& initial_iterate, bool uses_trust_region,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) override;
      void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const override;

      // direction computation
      const Direction& compute_direction(Statistics& statistics, Iterate& current_iterate, double trust_region_radius,
         Evaluations& current_evaluations, WarmstartInformation& warmstart_information) override;
      [[nodiscard]] bool solving_feasibility_problem() const override;
      void switch_to_feasibility_problem(Statistics& statistics, Iterate& current_iterate, Evaluations& current_evaluations,
         WarmstartInformation& warmstart_information) override;

      // second-order corrections
      [[nodiscard]] bool has_second_order_corrections() const override;
      void initialize_second_order_corrections(const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) override;
      const Direction& compute_second_order_correction(Statistics& statistics, Iterate& current_iterate) override;
      void update_second_order_corrections(const Iterate& trial_iterate, Evaluations& trial_evaluations) override;
      void notify_hessian_model(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) override;

      // trial iterate acceptance
      [[nodiscard]] PredictedReductionModels build_predicted_reduction_models(const Iterate& current_iterate,
         const Direction& direction, Evaluations& current_evaluations) const override;
      [[nodiscard]] Decision is_iterate_acceptable(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, double step_length, bool uses_trust_region, Evaluations& current_evaluations,
         Evaluations& trial_evaluations, const ProgressMeasures& predicted_reductions, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) override;
      void notify_step_limited_by(RejectionReason sole_rejection_reason) override;
      void set_h_type_iterates_allowed(bool allowed) override;
      [[nodiscard]] bool accept_iterate_unconditionally(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, double step_length, bool force_parameterization_update,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) override;
      [[nodiscard]] bool terminate_at_line_search_failure(const Iterate& current_iterate, Iterate& trial_iterate,
         const Evaluations& current_evaluations, Evaluations& trial_evaluations) override;
      [[nodiscard]] bool reset_elastic_variables(Statistics& statistics, Iterate& current_iterate, Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) override;
      [[nodiscard]] bool supports_soft_restoration() const override;
      void start_soft_restoration(const Iterate& current_iterate) override;
      void end_soft_restoration() override;
      [[nodiscard]] SoftRestorationStep take_soft_restoration_step(Statistics& statistics, const Model& model,
         Iterate& current_iterate, Iterate& trial_iterate, const Direction& direction, double step_length,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) override;

      [[nodiscard]] double small_infeasibility_threshold() const override;
      [[nodiscard]] double optimality_small_infeasibility_threshold() const override;
      [[nodiscard]] double optimality_h_type_reference_infeasibility() const override;
      [[nodiscard]] std::string get_name() const override;

   private:
      Phase current_phase{Phase::OPTIMALITY};
      PhaseIngredients<const OptimizationProblem> optimality;
      PhaseIngredients<l1RelaxedProblem> feasibility;
      // strategy that tested the last trial iterate. Upon acceptance, the phase may change: the trial iterates of a step
      // are nonetheless all tested by the same strategy
      GlobalizationStrategy* trial_globalization_strategy{nullptr};
      Vector<double> initial_point;

      Iterate iterate_buffer{};
      // the class maintains multipliers for the other phase (feasibility multipliers if we are in the optimality phase,
      // and vice versa). These multipliers and those of the iterate are swapped whenever we switch phases.
      Multipliers other_phase_multipliers;
      const double linear_feasibility_tolerance;
      const bool switch_to_optimality_requires_linearized_feasibility;
      double reference_infeasibility{};
      Vector<double> pre_restoration_primals{};
      bool first_switch_to_feasibility{true};
      bool first_test_of_switch_back{true};
      const double least_squares_multipliers_max_norm;
      const double bound_multiplier_max_norm;
      const double soft_restoration_error_reduction_factor;
      // the iterate at which the soft restoration phase started was added to the optimality filter
      bool soft_restoration_iterate_in_filter{false};
      // iterate at which the restoration phase started, if it is not in the optimality filter (restoration phase entered
      // from the soft restoration phase): the exit test checks acceptability wrt this iterate (IPOPT)
      std::optional<ProgressMeasures> restoration_reference_progress{};

      mutable Vector<double> constraints_buffer;

      [[nodiscard]] PhaseIngredientsView current() const;
      using ConstraintRelaxationStrategy::is_iterate_acceptable;
      using ConstraintRelaxationStrategy::accept_iterate_unconditionally;
      const Direction& solve_subproblem(Statistics& statistics, InequalityHandlingMethod& inequality_handling_method,
         GlobalizationStrategy& globalization_strategy, Iterate& current_iterate, double trust_region_radius,
         Evaluations& current_evaluations, const WarmstartInformation& warmstart_information);
      [[nodiscard]] bool can_switch_to_optimality_phase(const Model& model, Iterate& trial_iterate,
         const Direction& direction, double step_length, Evaluations& current_evaluations, Evaluations& trial_evaluations);
      void switch_back_to_optimality_phase(Iterate& trial_iterate, Evaluations& trial_evaluations);
      void refresh_after_parameterization_update(const InequalityHandlingMethod& inequality_handling_method,
         GlobalizationStrategy& globalization_strategy, Iterate& current_iterate);
      [[nodiscard]] bool switches_to_optimality_phase(const Model& model, Iterate& trial_iterate, const Direction& direction,
         double step_length, Evaluations& current_evaluations, Evaluations& trial_evaluations);
      void finalize_accepted_iterate(Iterate& trial_iterate, bool switch_to_optimality_phase, Evaluations& trial_evaluations,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks);
   };
} // namespace

#endif //UNO_FEASIBILITYRESTORATION_H