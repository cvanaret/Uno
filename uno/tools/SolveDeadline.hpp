// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_SOLVEDEADLINE_H
#define UNO_SOLVEDEADLINE_H

#include "InterruptHandler.hpp"
#include "Timer.hpp"
#include "optimization/OptimizationStatus.hpp"

namespace uno {
   // thrown by SolveDeadline::check when the solve must stop inside an iteration. Like UserTermination, it is not a
   // std::exception, so that the handlers of the evaluation and solver errors do not swallow it
   struct SolveInterruption {
      OptimizationStatus status; // TIME_LIMIT or USER_INTERRUPTION

      [[nodiscard]] const char* what() const noexcept {
         return (this->status == OptimizationStatus::TIME_LIMIT) ? "The time limit was reached during the iteration" :
            "The optimization was interrupted during the iteration";
      }
   };

   // the time limit and the interruption policy of the solve in progress on the current thread. The outer loop checks
   // them between iterations; the retry loops inside an iteration (trust-region and line-search retries after a rejected
   // trial point, inertia correction) call SolveDeadline::check, so that a long iteration does not overrun the time limit.
   // Installed by the solve for its lifetime; a solve started from a callback of another solve (nested solve) installs
   // its own deadline, and the previous one is restored when it ends
   class SolveDeadline {
   public:
      SolveDeadline(const Timer& timer, double time_limit, bool handle_interrupts):
            timer(timer), time_limit(time_limit), handle_interrupts(handle_interrupts), previous_deadline(current_deadline) {
         current_deadline = this;
      }
      ~SolveDeadline() {
         current_deadline = this->previous_deadline;
      }
      SolveDeadline(const SolveDeadline&) = delete;
      SolveDeadline& operator=(const SolveDeadline&) = delete;

      // throws a SolveInterruption if the time limit of the solve in progress is reached or if an interruption was
      // requested. No-op outside a solve
      static void check() {
         const SolveDeadline* deadline = current_deadline;
         if (deadline == nullptr) {
            return;
         }
         if (deadline->handle_interrupts && InterruptGuard::interrupt_requested()) {
            throw SolveInterruption{OptimizationStatus::USER_INTERRUPTION};
         }
         if (deadline->time_limit <= deadline->timer.get_elapsed_time()) {
            throw SolveInterruption{OptimizationStatus::TIME_LIMIT};
         }
      }

   private:
      const Timer& timer;
      const double time_limit;
      const bool handle_interrupts;
      SolveDeadline* const previous_deadline;
      inline static thread_local SolveDeadline* current_deadline{nullptr};
   };
} // namespace

#endif // UNO_SOLVEDEADLINE_H
