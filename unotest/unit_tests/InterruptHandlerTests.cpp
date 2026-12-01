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
