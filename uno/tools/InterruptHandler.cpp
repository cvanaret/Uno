// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "InterruptHandler.hpp"
#include <atomic>
#include <csignal>
#include <cstddef>
#include <mutex>

namespace {
   std::atomic<bool> interrupted{false};
   static_assert(std::atomic<bool>::is_always_lock_free, "signal-safe flag requires lock-free atomic");

   // the SIGINT handler is global: concurrent solves (whose guards overlap without being nested) share it. The first
   // guard installs it, the last one restores the previous handler
   std::mutex guards_mutex;
   size_t number_guards{0};
   bool previous_handler_saved{false};
#ifndef _WIN32
   // POSIX: the previous handler is saved and restored with sigaction, which (unlike std::signal) restores it exactly:
   // flags (SA_SIGINFO, SA_ONSTACK, without SA_RESTART, ...) and mask. A host (e.g. the Python interpreter) keeps its
   // handler unchanged after the solves
   struct sigaction previous_action{};
#else
   using Handler = void (*)(int);
   Handler previous_handler{SIG_ERR};
#endif
}

// C linkage: strictly required for a signal handler
extern "C" void uno_sigint_handler(int /*signal*/) {
   interrupted.store(true, std::memory_order_relaxed);
#ifdef _WIN32
   // restore default: a second Ctrl+C kills the process (Windows does this implicitly anyway)
   std::signal(SIGINT, SIG_DFL);
#endif
   // POSIX: SA_RESETHAND restores the default action, so that a second Ctrl+C kills the process
}

namespace uno {
   InterruptGuard::InterruptGuard() {
      const std::lock_guard<std::mutex> lock(guards_mutex);
      if (number_guards == 0) {
         // cleared only when no solve is running: with overlapping solves (e.g. a pool of threads that keeps starting
         // solves), a Ctrl+C also stops the solves that start afterwards, until all the solves have returned
         interrupted.store(false, std::memory_order_relaxed);
#ifndef _WIN32
         struct sigaction action{};
         action.sa_handler = uno_sigint_handler;
         sigemptyset(&action.sa_mask);
         // SA_RESTART: the system calls of Uno (e.g. writing the log) are not interrupted
         action.sa_flags = SA_RESETHAND | SA_RESTART;
         previous_handler_saved = (sigaction(SIGINT, &action, &previous_action) == 0);
#else
         previous_handler = std::signal(SIGINT, uno_sigint_handler);
         previous_handler_saved = (previous_handler != SIG_ERR);
#endif
      }
      ++number_guards;
   }

   // the previous handler is restored only if the SIGINT disposition is still Uno's: Uno's handler, or the default action
   // to which SA_RESETHAND reset it after a Ctrl+C. A handler installed by the host during the solves is left in place
   InterruptGuard::~InterruptGuard() {
      const std::lock_guard<std::mutex> lock(guards_mutex);
      --number_guards;
      if (number_guards == 0 && previous_handler_saved) {
#ifndef _WIN32
         struct sigaction current_action{};
         if (sigaction(SIGINT, nullptr, &current_action) == 0) {
            const bool owned_by_uno = !(current_action.sa_flags & SA_SIGINFO) &&
               (current_action.sa_handler == uno_sigint_handler ||
               (current_action.sa_handler == SIG_DFL && interrupted.load(std::memory_order_relaxed)));
            if (owned_by_uno) {
               sigaction(SIGINT, &previous_action, nullptr);
            }
         }
#else
         // std::signal cannot query the disposition without changing it: the current handler is put back if it is not Uno's
         const Handler current_handler = std::signal(SIGINT, previous_handler);
         const bool owned_by_uno = (current_handler == uno_sigint_handler) ||
            (current_handler == SIG_DFL && interrupted.load(std::memory_order_relaxed));
         if (!owned_by_uno && current_handler != SIG_ERR) {
            std::signal(SIGINT, current_handler);
         }
#endif
         previous_handler_saved = false;
      }
   }

   bool InterruptGuard::interrupt_requested() {
      return interrupted.load(std::memory_order_relaxed);
   }
}
