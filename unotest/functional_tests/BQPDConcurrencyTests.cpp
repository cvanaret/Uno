// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// BQPD keeps its state in Fortran common blocks: the BQPD runs of concurrent solves (on different threads) are serialized,
// and BQPD cold-starts when another thread ran it in between. Concurrent solves give the results of sequential solves

#include <gtest/gtest.h>
#include <thread>
#include <vector>
#include "CAPITestProblem.hpp"

using namespace uno::capi_test;

namespace {
   struct Outcome {
      uno_int optimization_status{-1};
      uno_int number_iterations{-1};
      double objective{0.};
   };

   Outcome solve_hs015_with_bqpd() {
      Outcome outcome{};
      uno_model* model = create_hs015_model();
      uno_solver* solver = new_solver();
      uno_set_solver_string_option(solver, "logger", "SILENT");
      uno_set_solver_preset(solver, "filtersqp");
      uno_set_solver_string_option(solver, "QP_solver", "BQPD");
      if (uno_optimize(solver, model) == UNO_STATUS_SUCCESS) {
         uno_get_optimization_status(solver, &outcome.optimization_status);
         uno_get_number_iterations(solver, &outcome.number_iterations);
         uno_get_solution_objective(solver, &outcome.objective);
      }
      uno_destroy_solver(solver);
      uno_destroy_model(model);
      return outcome;
   }
} // namespace

TEST(BQPDConcurrency, ConcurrentSolvesGiveTheSequentialResults) {
   const Outcome reference = solve_hs015_with_bqpd();
   ASSERT_EQ(reference.optimization_status, UNO_OPTIMIZATION_SUCCESS);

   constexpr size_t number_threads = 4;
   constexpr size_t number_solves = 25;
   std::vector<std::vector<Outcome>> outcomes(number_threads);
   std::vector<std::thread> threads;
   for (size_t thread_index = 0; thread_index < number_threads; ++thread_index) {
      threads.emplace_back([&outcomes, thread_index]() {
         for (size_t solve_index = 0; solve_index < number_solves; ++solve_index) {
            outcomes[thread_index].push_back(solve_hs015_with_bqpd());
         }
      });
   }
   for (std::thread& thread: threads) {
      thread.join();
   }
   for (const std::vector<Outcome>& thread_outcomes: outcomes) {
      ASSERT_EQ(thread_outcomes.size(), number_solves);
      for (const Outcome& outcome: thread_outcomes) {
         // a BQPD run after a run on another thread cold-starts: the iterates may differ slightly
         EXPECT_EQ(outcome.optimization_status, reference.optimization_status);
         EXPECT_NEAR(outcome.objective, reference.objective, 1e-6);
      }
   }
}
