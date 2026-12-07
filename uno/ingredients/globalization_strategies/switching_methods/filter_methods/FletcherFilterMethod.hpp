// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_FLETCHERFILTERMETHOD_H
#define UNO_FLETCHERFILTERMETHOD_H

#include "FilterMethod.hpp"

namespace uno {
   class FletcherFilterMethod : public FilterMethod {
   public:
      explicit FletcherFilterMethod(const Options& options);
      ~FletcherFilterMethod() override = default;

      [[nodiscard]] Decision is_iterate_acceptable(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reductions, double objective_multiplier) override;
      void register_accepted_iterate(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reductions, double objective_multiplier,
         const Decision& decision) override;
      [[nodiscard]] bool is_infeasibility_sufficiently_reduced(const Iterate& trial_iterate,
         double reference_infeasibility) const override;

      [[nodiscard]] std::string get_name() const override;

   protected:
      const double sufficient_infeasibility_decrease_factor;
      const double switch_back_infeasibility_threshold;
   };
} // namespace

#endif // UNO_FLETCHERFILTERMETHOD_H