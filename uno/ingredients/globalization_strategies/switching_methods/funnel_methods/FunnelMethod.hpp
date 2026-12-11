// Copyright (c) 2024 David Kiessling, Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_FUNNELSTRATEGY_H
#define UNO_FUNNELSTRATEGY_H

#include "../SwitchingMethod.hpp"
#include "Funnel.hpp"

namespace uno {
   struct FunnelMethodParameters {
      double initial_upper_bound;
      double infeasibility_factor;
      double beta; /*!< Margin around funnel */
      double gamma; /*!< For acceptability wrt current point. Margin around objective value */
   };

   /*! \class FunnelMethod
    * \brief Step acceptance strategy based on a funnel
    *
    *  Strategy that accepts or declines a trial step
    */
   class FunnelMethod: public SwitchingMethod {
   public:
      explicit FunnelMethod(const Options& options);
      ~FunnelMethod() override = default;

      void initialize(Statistics& statistics, const Iterate& initial_iterate) override;
      [[nodiscard]] Decision is_iterate_acceptable(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reduction, double objective_multiplier) override;
      void register_accepted_iterate(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reductions, double objective_multiplier,
         const Decision& decision) override;
      [[nodiscard]] bool is_infeasibility_sufficiently_reduced(const Iterate& trial_iterate, double reference_infeasibility) const override;
      void reset() override;
      void avoid_cycling_back_to(const ProgressMeasures& current_progress_measures) override;
      [[nodiscard]] double h_type_reference_infeasibility() const override;

      [[nodiscard]] bool acceptable_wrt_current_iterate(double current_infeasibility, double current_objective, double trial_infeasibility,
         double trial_objective) const;
      [[nodiscard]] bool infeasibility_sufficient_reduction(double current_infeasibility, double trial_infeasibility) const;
      [[nodiscard]] bool objective_sufficient_reduction(double current_objective, double trial_objective, double trial_infeasibility) const;

      [[nodiscard]] std::string get_name() const override;

   protected:
      Funnel funnel;
      const FunnelMethodParameters parameters; /*!< Set of constants */
      const bool require_acceptance_wrt_current_iterate;
   };
} // namespace

#endif // UNO_FUNNELSTRATEGY_H
