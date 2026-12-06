// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_TRUSTREGIONSTRATEGY_H
#define UNO_TRUSTREGIONSTRATEGY_H

#include "ingredients/globalization_strategies/Decision.hpp"

#include "GlobalizationMechanism.hpp"

namespace uno {
   class TrustRegionStrategy : public GlobalizationMechanism {
   public:
      TrustRegionStrategy(const Model& model, const Options& options, std::vector<OptionOverride>& option_overrides);
      ~TrustRegionStrategy() override = default;

      void initialize(Statistics& statistics, const Model& model, Iterate& current_iterate, EvaluationCache& evaluation_cache,
         const Options& options, std::vector<OptionOverride>& option_overrides) override;
      void compute_next_iterate(Statistics& statistics, const Model& model, Iterate& current_iterate, Iterate& trial_iterate,
         EvaluationCache& evaluation_cache, WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks) override;
      void postprocess_solution(Iterate& iterate, Evaluations& evaluations) const override;

      [[nodiscard]] std::string get_name() const override;

   private:
      // number of consecutive subproblem solver failures (with decreasing radii) before switching to the feasibility problem
      static constexpr size_t max_consecutive_solver_errors{3};
      double radius; /*!< Current trust region radius */
      const double increase_factor;
      const double decrease_factor;
      const double aggressive_decrease_factor;
      const double activity_tolerance;
      const double minimum_radius;
      const double radius_reset_threshold;
      const double h_type_step_factor;
      const double h_type_step_exponent;
      const bool print_minor_iterations;
      // radius oscillations (an increase of the radius after an accepted step, then the rejection of the first trial step
      // at the increased radius): after max_radius_oscillations consecutive oscillations, the radius is no longer
      // increased (0: never frozen). The convergence theory never requires an increase of the radius
      const size_t max_radius_oscillations;
      size_t number_consecutive_radius_oscillations{0};
      bool radius_increased_at_last_iteration{false};
      bool radius_increase_frozen{false};
      const bool use_second_order_corrections;
      // number of accepted iterations during which the radius is not increased after oscillations (0: until the end)
      const size_t radius_freeze_iterations;
      size_t number_remaining_frozen_iterations{0};

      [[nodiscard]] double h_type_step_bound(double reference_infeasibility) const;
      [[nodiscard]] Decision is_iterate_acceptable(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks);
      void possibly_increase_radius(double step_norm);
      void decrease_radius(double step_norm);
      void decrease_radius();
      void decrease_radius_aggressively();
      void reset_radius();
      bool try_second_order_correction(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks);
      void reset_active_trust_region_multipliers(const Model& model, const Direction& direction, Iterate& trial_iterate) const;
      [[nodiscard]] bool check_termination_with_small_step(Iterate& iterate) const;
      void set_TR_statistics(Statistics& statistics, size_t number_iterations) const;
   };
} // namespace

#endif // UNO_TRUSTREGIONSTRATEGY_H