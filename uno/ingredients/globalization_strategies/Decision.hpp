// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_DECISION_H
#define UNO_DECISION_H

namespace uno {
   // why a trial iterate was rejected
   enum class RejectionReason {
      NONE, // accepted
      INFEASIBILITY_UPPER_BOUND,
      SUFFICIENT_DECREASE, // Armijo condition
      CURRENT_ITERATE, // not acceptable wrt the current iterate
      FILTER,
      FUNNEL,
      H_TYPE_STEP_TOO_LONG, // h-type iterate whose step is too long wrt the infeasibility (trust region)
      INVALID_TRIAL_ITERATE // e.g. infinite progress measure
   };

   // how a trial iterate was accepted by the globalization strategy. Determines how the strategy is updated once the
   // trial iterate is definitely accepted (GlobalizationStrategy::register_accepted_iterate)
   enum class AcceptanceType {
      NONE, // rejected, or accepted without the globalization strategy (e.g. zero step): the strategy is not updated
      F_TYPE, // sufficient decrease of the merit (switching methods: switching and Armijo conditions; merit methods: Armijo)
      H_TYPE // the switching condition or the Armijo condition is violated: the filter or the funnel is updated
   };

   // acceptance decision on a trial iterate
   struct Decision {
      bool accepted{false};
      RejectionReason reason{RejectionReason::NONE};
      AcceptanceType type{AcceptanceType::NONE};

      [[nodiscard]] static Decision accept(AcceptanceType type) {
         return {true, RejectionReason::NONE, type};
      }
      [[nodiscard]] static Decision reject(RejectionReason reason) {
         return {false, reason, AcceptanceType::NONE};
      }
   };
} // namespace

#endif // UNO_DECISION_H
