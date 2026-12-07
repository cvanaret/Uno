// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_NORELAXATION_H
#define UNO_NORELAXATION_H

#include <memory>
#include "ConstraintRelaxationStrategy.hpp"
#include "ingredients/globalization_strategies/MeritFunction.hpp"
#include "optimization/OptimizationProblem.hpp"

namespace uno {
   // forward declaration
   class InequalityHandlingMethod;

   class NoRelaxation : public ConstraintRelaxationStrategy {
   public:
      bool reset_hessian_approximation() override;
      NoRelaxation(const Model& model, const Options& options);
      ~NoRelaxation() override;

      void initialize(Statistics& statistics, Iterate& initial_iterate, bool uses_trust_region,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) override;
      void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const override;

      // direction computation
      const Direction& compute_direction(Statistics& statistics, Iterate& current_iterate,
         double trust_region_radius, Evaluations& current_evaluations, WarmstartInformation& warmstart_information) override;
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

      [[nodiscard]] double small_infeasibility_threshold() const override;
      [[nodiscard]] double optimality_small_infeasibility_threshold() const override;
      [[nodiscard]] double optimality_h_type_reference_infeasibility() const override;
      [[nodiscard]] std::string get_name() const override;

   private:
      const OptimizationProblem original_problem;
      std::unique_ptr<InequalityHandlingMethod> inequality_handling_method;
      MeritFunction globalization_strategy;
      const double least_squares_multipliers_max_norm;
      Vector<double> initial_point;

      using ConstraintRelaxationStrategy::is_iterate_acceptable;
      using ConstraintRelaxationStrategy::accept_iterate_unconditionally;
   };
} // namespace

#endif //UNO_NORELAXATION_H