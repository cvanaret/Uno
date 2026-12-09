// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_INTERRUPTHANDLER_H
#define UNO_INTERRUPTHANDLER_H

namespace uno {
   // installs the SIGINT handler of Uno for the lifetime of the guard (a solve). A Ctrl+C interrupts the solves in
   // progress. With concurrent solves, the handler is installed by the first guard and the previous handler is restored
   // by the last one.
   // Contract on the process-wide SIGINT disposition, while at least one guard exists:
   // - after a first Ctrl+C, the default action is in place (SA_RESETHAND on POSIX): a second Ctrl+C kills the process,
   //   and the solves that start before the last guard is destroyed are interrupted at once (Uno's handler is not
   //   reinstalled by overlapping guards);
   // - if the host installs its own SIGINT handler, it takes over (Uno no longer sees the Ctrl+C), and it is kept when
   //   the last guard is destroyed: the previous handler is restored only if the disposition is still Uno's (its
   //   handler, or the default action after a Ctrl+C). Hosts that manage SIGINT themselves should set the option
   //   handle_interrupts to false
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