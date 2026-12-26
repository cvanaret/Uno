// Copyright (c) 2026 Daniel Lilintal
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "ingredients/subproblem_solvers/SMF/SMFSolver.hpp"
#include "LinearSolverTests.hpp"

namespace uno {
   template <>
   constexpr size_t number_pivoting_tolerance_increases<SMFSolver> = 3;

   INSTANTIATE_TYPED_TEST_SUITE_P(SMF, LinearSolverTest, SMFSolver);
}
