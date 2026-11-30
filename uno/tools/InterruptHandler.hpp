// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_INTERRUPTHANDLER_H
#define UNO_INTERRUPTHANDLER_H

namespace uno {
   // installs the SIGINT handler of Uno for the lifetime of the guard (a solve). A Ctrl+C interrupts the solves in
   // progress. With concurrent solves, the handler is installed by the first guard and the previous handler is restored
   // by the last one
   class InterruptGuard {
   public:
      InterruptGuard();
      ~InterruptGuard();
      InterruptGuard(const InterruptGuard&) = delete;
      InterruptGuard& operator=(const InterruptGuard&) = delete;

      [[nodiscard]] static bool interrupt_requested();
   };
} // namespace

#endif //UNO_INTERRUPTHANDLER_H