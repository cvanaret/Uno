// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_TRIALBOUNDRELAXATIONS_H
#define UNO_TRIALBOUNDRELAXATIONS_H

#include <array>
#include <cstddef>
#include "ingredients/inequality_handling_methods/InequalityHandlingMethod.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"

namespace uno {
   // scope of the test of a trial iterate: the bounds relaxed by the inequality handling methods during the test (e.g. the
   // postprocessing of the trial iterate by interior-point methods) are kept if the trial iterate is definitely accepted
   // (commit()), and undone otherwise: rejection, or exception thrown upon evaluation failure (IPOPT measures the trial
   // iterate with adjusted slacks and relaxes the bounds in AcceptTrialPoint). When bounds are restored, the auxiliary
   // measure of the current iterate (refreshed by the acceptance test with the relaxed bounds) is recomputed
   class TrialBoundRelaxations {
   public:
      // the inequality handling methods whose bounds may be relaxed during the test (the same method may appear twice).
      // The auxiliary measure of the current iterate is that of the reformulated problem
      TrialBoundRelaxations(const InequalityHandlingMethod& method, const InequalityHandlingMethod& other_method,
            const OptimizationProblem& reformulated_problem, Iterate& current_iterate):
            methods{&method, (&other_method == &method) ? nullptr : &other_method},
            reformulated_problem(reformulated_problem), current_iterate(current_iterate) {
         for (const InequalityHandlingMethod* inequality_handling_method: this->methods) {
            if (inequality_handling_method != nullptr) {
               inequality_handling_method->begin_trial_bound_relaxations();
            }
         }
      }

      TrialBoundRelaxations(const InequalityHandlingMethod& method, const OptimizationProblem& reformulated_problem,
            Iterate& current_iterate): TrialBoundRelaxations(method, method, reformulated_problem, current_iterate) { }

      TrialBoundRelaxations(const TrialBoundRelaxations&) = delete;
      TrialBoundRelaxations& operator=(const TrialBoundRelaxations&) = delete;

      ~TrialBoundRelaxations() {
         if (this->committed) {
            return;
         }
         bool bounds_restored = false;
         for (const InequalityHandlingMethod* inequality_handling_method: this->methods) {
            if (inequality_handling_method != nullptr) {
               bounds_restored = inequality_handling_method->discard_trial_bound_relaxations() || bounds_restored;
            }
         }
         if (bounds_restored) {
            // the barrier parameter was used by the test: the recomputation cannot fail. A destructor must not throw
            try {
               this->reformulated_problem.set_auxiliary_measure(this->current_iterate);
            }
            catch (...) {
            }
         }
      }

      // the trial iterate is definitely accepted: keep the relaxed bounds
      void commit() {
         for (const InequalityHandlingMethod* inequality_handling_method: this->methods) {
            if (inequality_handling_method != nullptr) {
               inequality_handling_method->commit_trial_bound_relaxations();
            }
         }
         this->committed = true;
      }

   private:
      const std::array<const InequalityHandlingMethod*, 2> methods;
      const OptimizationProblem& reformulated_problem;
      Iterate& current_iterate;
      bool committed{false};
   };
} // namespace

#endif // UNO_TRIALBOUNDRELAXATIONS_H
