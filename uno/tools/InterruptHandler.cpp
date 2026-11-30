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
   using Handler = void (*)(int);
   std::mutex guards_mutex;
   size_t number_guards{0};
   Handler previous_handler{SIG_ERR};
}

// C linkage: strictly required for a signal handler
extern "C" void uno_sigint_handler(int /*signal*/) {
   interrupted.store(true, std::memory_order_relaxed);
   // restore default: a second Ctrl+C kills the process (Windows does this implicitly anyway)
   std::signal(SIGINT, SIG_DFL);
}

namespace uno {
   InterruptGuard::InterruptGuard() {
      const std::lock_guard<std::mutex> lock(guards_mutex);
      if (number_guards == 0) {
         // cleared only when no solve is running: with overlapping solves (e.g. a pool of threads that keeps starting
         // solves), a Ctrl+C also stops the solves that start afterwards, until all the solves have returned
         interrupted.store(false, std::memory_order_relaxed);
         previous_handler = std::signal(SIGINT, uno_sigint_handler);
      }
      ++number_guards;
   }

   InterruptGuard::~InterruptGuard() {
      const std::lock_guard<std::mutex> lock(guards_mutex);
      --number_guards;
      if (number_guards == 0 && previous_handler != SIG_ERR) {
         std::signal(SIGINT, previous_handler);
      }
   }

   bool InterruptGuard::interrupt_requested() {
      return interrupted.load(std::memory_order_relaxed);
   }
}