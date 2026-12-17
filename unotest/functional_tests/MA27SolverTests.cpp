// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <limits>
#include <stdexcept>
#include "ingredients/subproblem_solvers/MA27/MA27Solver.hpp"
#include "LinearSolverTests.hpp"

namespace uno {
   template <>
   constexpr size_t number_pivoting_tolerance_increases<MA27Solver> = 3;

   INSTANTIATE_TYPED_TEST_SUITE_P(MA27, LinearSolverTest, MA27Solver);

   // the sizes are 32-bit integers: the safety factors overflowed when the factors had more than 2^31/5 entries
   TEST(MA27Solver, InitialWorkspaceSizeDoesNotOverflow) {
      constexpr int max_size = std::numeric_limits<int>::max();
      EXPECT_EQ(MA27Settings::initial_workspace_size(0, 5), 0);
      EXPECT_EQ(MA27Settings::initial_workspace_size(100, 5), 500);
      EXPECT_EQ(MA27Settings::initial_workspace_size(717772764, 5), max_size);
      EXPECT_EQ(MA27Settings::initial_workspace_size(max_size, 5), max_size);
      // overflow within MA27 itself
      EXPECT_THROW(static_cast<void>(MA27Settings::initial_workspace_size(-1, 5)), std::runtime_error);
   }

   TEST(MA27Solver, LargerWorkspaceSizeDoesNotOverflow) {
      constexpr int max_size = std::numeric_limits<int>::max();
      EXPECT_EQ(MA27Settings::larger_workspace_size(100, 200), 300);
      // the workspace grows in any case
      EXPECT_EQ(MA27Settings::larger_workspace_size(100, 10), 101);
      EXPECT_EQ(MA27Settings::larger_workspace_size(100, 1500000000), max_size);
      EXPECT_THROW(static_cast<void>(MA27Settings::larger_workspace_size(static_cast<size_t>(max_size), 200)), std::runtime_error);
   }
}