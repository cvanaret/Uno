// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_SOLVEIDENTIFIER_H
#define UNO_SOLVEIDENTIFIER_H

#include <atomic>
#include <cstddef>

namespace uno {
   // identifies the solve in progress on the current thread (0 outside a solve). Each solve has its own identifier,
   // including a solve started from a callback of another solve (nested solve): the subproblem solvers that keep a global
   // state (e.g. BQPD and its Fortran common blocks) can detect that another solve used them in between
   class SolveIdentifier {
   public:
      // sets a new identifier on the current thread for the lifetime of the object, then restores the previous one
      SolveIdentifier(): previous_identifier(current_identifier) {
         current_identifier = next_identifier.fetch_add(1, std::memory_order_relaxed) + 1;
      }
      ~SolveIdentifier() {
         current_identifier = this->previous_identifier;
      }
      SolveIdentifier(const SolveIdentifier&) = delete;
      SolveIdentifier& operator=(const SolveIdentifier&) = delete;

      [[nodiscard]] static size_t current() {
         return current_identifier;
      }

   private:
      const size_t previous_identifier;
      inline static thread_local size_t current_identifier{0};
      inline static std::atomic<size_t> next_identifier{0};
   };
} // namespace

#endif // UNO_SOLVEIDENTIFIER_H
