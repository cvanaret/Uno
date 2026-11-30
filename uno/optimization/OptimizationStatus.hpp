// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_OPTIMIZATIONSTATUS_H
#define UNO_OPTIMIZATIONSTATUS_H

#include <string>

namespace uno {
   enum class OptimizationStatus {
      SUCCESS = 0,
      ITERATION_LIMIT,
      TIME_LIMIT,
      EVALUATION_ERROR,
      ALGORITHMIC_ERROR,
      USER_TERMINATION,
      USER_INTERRUPTION,
      // Uno stopped because it cannot make progress (the trial iterate differs from the current iterate by round-off
      // only, or the trust region is too small) before a solution could be certified. The solution status
      // (FEASIBLE_SMALL_STEP or INFEASIBLE_SMALL_STEP) tells whether the final iterate is feasible
      STAGNATION
   };

   std::string optimization_status_to_message(OptimizationStatus status);
} // namespace

#endif // UNO_OPTIMIZATIONSTATUS_H
