// Copyright (c) 2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_FUNNEL_H
#define UNO_FUNNEL_H

#include <string>
#include "tools/Infinity.hpp"

namespace uno {
   // forward reference
   class Options;

   // rule for the update of the funnel width after an h-type iteration (option funnel_update_strategy), with the margin
   // beta (funnel_beta) and the coefficient kappa (funnel_kappa):
   // - STANDARD ("standard"): if trial <= current infeasibility, width = max(beta * width, (1 - kappa) * current +
   //   kappa * trial), otherwise width = beta * width
   // - RELAXED ("relaxed"): width = (1 - kappa) * width + kappa * trial
   // - MARGIN ("margin"): width = beta * width
   enum class FunnelUpdateStrategy {STANDARD, RELAXED, MARGIN};

   class Funnel {
   public:
      explicit Funnel(const Options& options);
      ~Funnel() = default;

      void set_infeasibility_upper_bound(double new_upper_bound);
      [[nodiscard]] double current_width() const;
      [[nodiscard]] bool acceptable(double trial_infeasibility) const;
      [[nodiscard]] bool sufficient_decrease_condition(double trial_infeasibility) const;
      void update(double current_infeasibility, double trial_infeasibility);
      void update_restoration(double current_infeasibility);

      void print() const;

   protected:
      double width{Inf};
      const double margin;
      const FunnelUpdateStrategy update_strategy;
      const double kappa;

      [[nodiscard]] static FunnelUpdateStrategy parse_update_strategy(const std::string& update_strategy);
      [[nodiscard]] static double convex_combination(double a, double b, double coefficient);
   };
} // namespace

#endif // UNO_FUNNEL_H