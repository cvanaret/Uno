// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// BQPD keeps its state in Fortran common blocks: the BQPD runs of concurrent solves (on different threads) are serialized,
// and BQPD cold-starts when another thread or another solve ran it in between. Concurrent solves give the results of
// sequential solves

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

   Outcome solve_with_bqpd(uno_model* model) {
      Outcome outcome{};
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

   Outcome solve_hs015_with_bqpd() {
      return solve_with_bqpd(create_hs015_model());
   }

   // objective of hs015 that solves another model with BQPD (a nested solve, on the same thread) at its 5th evaluation
   size_t nested_objective_evaluations{0};
   Outcome nested_outcome{};

   uno_int objective_with_nested_solve(uno_int number_variables, const double* x, double* objective_value,
         uno_evaluation_context* context, void* user_data) {
      if (++nested_objective_evaluations == 5) {
         nested_outcome = solve_hs015_with_bqpd();
      }
      return objective_function(number_variables, x, objective_value, context, user_data);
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

// a solve nested in an objective callback runs BQPD between two BQPD runs of the outer solve (on the same thread): the
// outer solve does not reuse the state that the nested solve left in the common blocks
TEST(BQPDConcurrency, NestedSolveInAnObjectiveCallback) {
   const Outcome reference = solve_hs015_with_bqpd();
   ASSERT_EQ(reference.optimization_status, UNO_OPTIMIZATION_SUCCESS);

   nested_objective_evaluations = 0;
   nested_outcome = Outcome{};
   uno_model* model = create_hs015_model();
   ASSERT_EQ(uno_set_objective(model, UNO_MINIMIZE, objective_with_nested_solve, objective_gradient), UNO_STATUS_SUCCESS);
   const Outcome outcome = solve_with_bqpd(model);
   ASSERT_GE(nested_objective_evaluations, 5u);
   EXPECT_EQ(nested_outcome.optimization_status, reference.optimization_status);
   EXPECT_NEAR(nested_outcome.objective, reference.objective, 1e-6);
   EXPECT_EQ(outcome.optimization_status, reference.optimization_status);
   EXPECT_NEAR(outcome.objective, reference.objective, 1e-6);
}
