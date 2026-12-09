#include <gtest/gtest.h>
#include <csignal>
#include <memory>
#include "tools/InterruptHandler.hpp"

namespace {
   volatile std::sig_atomic_t sentinel_called = 0;
   extern "C" void sentinel_handler(int) { sentinel_called = 1; }
}

TEST(InterruptGuard, RaiseSetsFlag) {
   uno::InterruptGuard guard;
   EXPECT_FALSE(uno::InterruptGuard::interrupt_requested());
   std::raise(SIGINT);
   EXPECT_TRUE(uno::InterruptGuard::interrupt_requested());
   // do NOT raise again here: the handler has reset SIGINT to SIG_DFL
}

TEST(InterruptGuard, NewGuardResetsFlag) {
   { uno::InterruptGuard guard; std::raise(SIGINT); }
   uno::InterruptGuard guard;
   EXPECT_FALSE(uno::InterruptGuard::interrupt_requested());
}

TEST(InterruptGuard, RestoresPreviousHandler) {
   auto old = std::signal(SIGINT, sentinel_handler);
   { uno::InterruptGuard guard; }
   std::raise(SIGINT);
   EXPECT_EQ(sentinel_called, 1);
   std::signal(SIGINT, old);
}
// concurrent solves: the guards overlap without being nested. The handler of Uno is installed while a guard exists, and
// the previous handler is restored once all the guards are destroyed
TEST(InterruptGuard, OverlappingGuardsRestoreThePreviousHandler) {
   const auto old = std::signal(SIGINT, sentinel_handler);
   auto first = std::make_unique<uno::InterruptGuard>();
   auto second = std::make_unique<uno::InterruptGuard>();
   first.reset();
   // the second guard is still active: a Ctrl+C interrupts its solve
   std::raise(SIGINT);
   EXPECT_TRUE(uno::InterruptGuard::interrupt_requested());
   second.reset();
   EXPECT_EQ(std::signal(SIGINT, old), sentinel_handler);
}

#ifndef _WIN32
namespace {
   volatile std::sig_atomic_t siginfo_handler_called = 0;
   extern "C" void siginfo_handler(int, siginfo_t*, void*) { siginfo_handler_called = 1; }
}

// the previous handler is restored exactly (sigaction): handler with the SA_SIGINFO calling convention, flags (no
// SA_RESTART added, SA_ONSTACK kept) and mask. std::signal could not restore them
TEST(InterruptGuard, RestoresThePreviousSigaction) {
   struct sigaction host_action{};
   host_action.sa_sigaction = siginfo_handler;
   host_action.sa_flags = SA_SIGINFO | SA_ONSTACK;
   sigemptyset(&host_action.sa_mask);
   sigaddset(&host_action.sa_mask, SIGUSR1);
   struct sigaction old_action{};
   ASSERT_EQ(sigaction(SIGINT, &host_action, &old_action), 0);

   { uno::InterruptGuard guard; }

   struct sigaction restored_action{};
   ASSERT_EQ(sigaction(SIGINT, nullptr, &restored_action), 0);
   EXPECT_EQ(restored_action.sa_sigaction, siginfo_handler);
   EXPECT_TRUE(restored_action.sa_flags & SA_SIGINFO);
   EXPECT_TRUE(restored_action.sa_flags & SA_ONSTACK);
   EXPECT_FALSE(restored_action.sa_flags & SA_RESTART);
   EXPECT_TRUE(sigismember(&restored_action.sa_mask, SIGUSR1));
   std::raise(SIGINT);
   EXPECT_EQ(siginfo_handler_called, 1);
   sigaction(SIGINT, &old_action, nullptr);
}

namespace {
   extern "C" void host_handler(int) {}
   extern "C" void newer_host_handler(int) {}
}

// a handler installed by the host during a solve is not overwritten by the restoration of the handler that was in place
// before the solve
TEST(InterruptGuard, HandlerInstalledDuringTheSolveIsKept) {
   struct sigaction host_action{};
   host_action.sa_handler = host_handler;
   sigemptyset(&host_action.sa_mask);
   struct sigaction old_action{};
   ASSERT_EQ(sigaction(SIGINT, &host_action, &old_action), 0);
   {
      uno::InterruptGuard guard;
      struct sigaction newer_action{};
      newer_action.sa_handler = newer_host_handler;
      sigemptyset(&newer_action.sa_mask);
      ASSERT_EQ(sigaction(SIGINT, &newer_action, nullptr), 0);
   }
   struct sigaction current_action{};
   ASSERT_EQ(sigaction(SIGINT, nullptr, &current_action), 0);
   EXPECT_EQ(current_action.sa_handler, newer_host_handler);
   sigaction(SIGINT, &old_action, nullptr);
}

// after a Ctrl+C (default action in place), the handler that was in place before the solve is restored
TEST(InterruptGuard, PreviousHandlerIsRestoredAfterAnInterrupt) {
   struct sigaction host_action{};
   host_action.sa_handler = host_handler;
   sigemptyset(&host_action.sa_mask);
   struct sigaction old_action{};
   ASSERT_EQ(sigaction(SIGINT, &host_action, &old_action), 0);
   {
      uno::InterruptGuard guard;
      std::raise(SIGINT);
      ASSERT_TRUE(uno::InterruptGuard::interrupt_requested());
   }
   struct sigaction current_action{};
   ASSERT_EQ(sigaction(SIGINT, nullptr, &current_action), 0);
   EXPECT_EQ(current_action.sa_handler, host_handler);
   sigaction(SIGINT, &old_action, nullptr);
}

// while a guard exists, a first Ctrl+C sets the flag, and the default action is restored for a second one
TEST(InterruptGuard, FirstInterruptRestoresTheDefaultAction) {
   uno::InterruptGuard guard;
   std::raise(SIGINT);
   EXPECT_TRUE(uno::InterruptGuard::interrupt_requested());
   struct sigaction current_action{};
   ASSERT_EQ(sigaction(SIGINT, nullptr, &current_action), 0);
   EXPECT_EQ(current_action.sa_handler, SIG_DFL);
}
#endif
