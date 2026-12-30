// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <deque>
#include <memory>
#include <stdexcept>
#include <vector>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/hessian_models/ZeroHessian.hpp"
#include "ingredients/inertia_correction_strategies/NoInertiaCorrection.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "ingredients/subproblem_solvers/IQPSolver.hpp"
#include "ingredients/subproblem_solvers/LPSolver.hpp"
#include "ingredients/subproblem_solvers/QuadraticProgram.hpp"
#include "ingredients/subproblem_solvers/SolverWorkspace.hpp"
#include "optimization/Direction.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"

using namespace uno;

namespace {
   // QuadraticProgram that records the shifts of the constraint bounds requested by the SOCs
   class RecordingQuadraticProgram: public QuadraticProgram {
   public:
      std::vector<std::vector<double>> shifts{};
      size_t number_restorations{0};

      void initialize_memory(const Subproblem& subproblem) override {
         this->number_variables = subproblem.number_variables;
         this->number_constraints = subproblem.number_constraints;
      }
      void fill(Statistics&, const Subproblem&, const Iterate&, double, Evaluations&, const WarmstartInformation&) override { }
      void fill(const Vector<double>&, const Vector<uno_int>&, const Vector<uno_int>&, const Vector<double>&,
            const Vector<uno_int>&, const Vector<uno_int>&, const Vector<double>&, const std::vector<double>&,
            const std::vector<double>&, const std::vector<double>&, const std::vector<double>&) override {
         throw std::runtime_error("not used");
      }
      [[nodiscard]] bool supports_constraint_bound_shifts() const override { return true; }
      void shift_constraint_bounds(const Vector<double>& shift) override {
         this->shifts.emplace_back(shift.begin(), shift.end());
      }
      void restore_constraint_bounds() override { ++this->number_restorations; }
   };

   class NoWorkspace: public SolverWorkspace {
   public:
      [[nodiscard]] double compute_hessian_quadratic_form(const Subproblem&, const Iterate&, const Vector<double>&,
            Evaluations&) const override {
         return 0.;
      }
   };

   // QP backend that returns prescribed primal steps (the original step, then the successive corrections)
   class ScriptedQPSolver: public LPSolver {
   public:
      RecordingQuadraticProgram quadratic_program{};
      std::deque<std::vector<double>> steps{};

      void initialize_memory(const Subproblem& subproblem) override { this->quadratic_program.initialize_memory(subproblem); }
      [[nodiscard]] QuadraticProgram& get_quadratic_program() override { return this->quadratic_program; }
      [[nodiscard]] bool supports_second_order_corrections() const override { return true; }
      void solve(Statistics&, const Vector<double>&, Direction& direction, const WarmstartInformation&) override {
         if (this->steps.empty()) {
            throw std::runtime_error("ScriptedQPSolver: no step left");
         }
         const std::vector<double> step = this->steps.front();
         this->steps.pop_front();
         for (size_t variable_index = 0; variable_index < step.size(); ++variable_index) {
            direction.primals[variable_index] = step[variable_index];
         }
         direction.multipliers.reset();
         direction.status = SubproblemStatus::OPTIMAL;
      }
      [[nodiscard]] SolverWorkspace& get_workspace() override { return this->workspace; }

   private:
      NoWorkspace workspace{};
   };

   // c0(x) = x0^2 + x1 in [1, 2] (nonlinear, nonzero bounds), c1(x) = x0 + x1 <= 5 (linear, inactive)
   void constraints(const Vector<double>& x, Vector<double>& c) {
      c[0] = x[0]*x[0] + x[1];
      c[1] = x[0] + x[1];
   }

   void set_primals(Iterate& iterate, const std::vector<double>& primals) {
      for (size_t variable_index = 0; variable_index < primals.size(); ++variable_index) {
         iterate.primals[variable_index] = primals[variable_index];
      }
   }
}

// Bug: IQPSolver::update_second_order_corrections used IPOPT's recursion s <- s + c(x + d_soc), which relies on
// J(x) d = -c(x) (equality constraints with zero right-hand side). For the linearized constraints l <= c(x) + J(x) d <= u,
// this adds the constraint values (not their curvature) to the shift. The shift of each correction must be the curvature
// s = c(x + d_soc) - c(x) - J(x) d_soc along the last rejected correction d_soc.
TEST(IQPSolver, SuccessiveSecondOrderCorrectionsShiftByTheCurvatureOfTheLastCorrection) {
   Logger::set_level(SILENT);
   DenseTestModel model("soc", 2, 2, ProblemType::NONLINEAR,
      [](const Vector<double>& x) { return x[0] + x[1]; },
      [](const Vector<double>&, Vector<double>& g) { g[0] = 1.; g[1] = 1.; },
      constraints,
      [](const Vector<double>& x, double* J) { J[0] = 2.*x[0]; J[1] = 1.; J[2] = 1.; J[3] = 1.; },
      [](const Vector<double>&, double, const Vector<double>&, double* H) { H[0] = 0.; H[1] = 0.; H[2] = 0.; },
      {-10., -10.}, {10., 10.}, {1., -Inf}, {2., 5.}, {1., 0.}, {1});
   const OptimizationProblem problem(model, 100.);
   ZeroHessian hessian_model(problem.number_variables);
   NoInertiaCorrection inertia_correction_strategy;
   const Subproblem subproblem(problem, hessian_model, inertia_correction_strategy);

   auto qp_solver = std::make_unique<ScriptedQPSolver>();
   ScriptedQPSolver& backend = *qp_solver;
   // original step d, then the corrections d1, d2 and d3 (the shift along d3 is not needed)
   const std::vector<double> d{0.5, 0.}, d1{0.4, -0.1}, d2{0.3, 0.2}, d3{0.2, 0.3};
   backend.steps = {d, d1, d2, d3};
   IQPSolver solver(std::move(qp_solver));
   solver.initialize_memory(subproblem);

   Statistics statistics;
   Iterate current_iterate(subproblem.number_variables, subproblem.number_constraints);
   set_primals(current_iterate, {1., 0.});
   Evaluations current_evaluations(model);
   current_evaluations.evaluate_constraints(model, current_iterate.primals);
   current_evaluations.evaluate_jacobian(model, current_iterate.primals);
   WarmstartInformation warmstart_information{};
   const Vector<double> initial_point(subproblem.number_variables);
   (void) solver.solve(statistics, subproblem, current_iterate, 10., initial_point, current_evaluations, warmstart_information);

   // rejected trial iterate x + d
   Iterate trial_iterate(subproblem.number_variables, subproblem.number_constraints);
   set_primals(trial_iterate, {1.5, 0.});
   Evaluations trial_evaluations(model);
   ASSERT_TRUE(solver.has_second_order_corrections());
   solver.initialize_second_order_corrections(subproblem, current_iterate, trial_iterate, current_evaluations, trial_evaluations);
   (void) solver.compute_second_order_correction(statistics, subproblem, current_iterate);

   // rejected trial iterate x + d1 (as in the line search: the trial evaluations are reset)
   set_primals(trial_iterate, {1.4, -0.1});
   trial_evaluations.reset();
   solver.update_second_order_corrections(subproblem, trial_iterate, trial_evaluations);
   (void) solver.compute_second_order_correction(statistics, subproblem, current_iterate);

   // rejected trial iterate x + d2
   set_primals(trial_iterate, {1.3, 0.2});
   trial_evaluations.reset();
   solver.update_second_order_corrections(subproblem, trial_iterate, trial_evaluations);
   (void) solver.compute_second_order_correction(statistics, subproblem, current_iterate);

   const std::vector<std::vector<double>>& shifts = backend.quadratic_program.shifts;
   ASSERT_EQ(shifts.size(), 3);
   EXPECT_EQ(backend.quadratic_program.number_restorations, 3);
   // c0: s = (x0 + d0)^2 - x0^2 - 2 x0 d0 = d0^2 along each step; c1 is linear: no curvature, hence no shift
   EXPECT_NEAR(shifts[0][0], 0.25, 1e-14); // along d
   EXPECT_NEAR(shifts[1][0], 0.16, 1e-14); // along d1 (the bug gave 0.25 + c0(x + d1) = 2.11)
   EXPECT_NEAR(shifts[2][0], 0.09, 1e-14); // along d2
   for (const std::vector<double>& shift: shifts) {
      EXPECT_NEAR(shift[1], 0., 1e-14);
   }
}

TEST(IQPSolver, SecondOrderCorrectionUpdateRequiresInitialization) {
   Logger::set_level(SILENT);
   DenseTestModel model("soc", 2, 2, ProblemType::NONLINEAR,
      [](const Vector<double>& x) { return x[0] + x[1]; },
      [](const Vector<double>&, Vector<double>& g) { g[0] = 1.; g[1] = 1.; },
      constraints,
      [](const Vector<double>& x, double* J) { J[0] = 2.*x[0]; J[1] = 1.; J[2] = 1.; J[3] = 1.; },
      [](const Vector<double>&, double, const Vector<double>&, double* H) { H[0] = 0.; H[1] = 0.; H[2] = 0.; },
      {-10., -10.}, {10., 10.}, {1., -Inf}, {2., 5.}, {1., 0.}, {1});
   const OptimizationProblem problem(model, 100.);
   ZeroHessian hessian_model(problem.number_variables);
   NoInertiaCorrection inertia_correction_strategy;
   const Subproblem subproblem(problem, hessian_model, inertia_correction_strategy);
   IQPSolver solver(std::make_unique<ScriptedQPSolver>());
   solver.initialize_memory(subproblem);

   Iterate trial_iterate(subproblem.number_variables, subproblem.number_constraints);
   Evaluations trial_evaluations(model);
   EXPECT_THROW(solver.update_second_order_corrections(subproblem, trial_iterate, trial_evaluations), std::runtime_error);
}
