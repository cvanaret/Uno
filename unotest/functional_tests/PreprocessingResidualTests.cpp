// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The constraints of fixed variables only that are removed by the preprocessing must not hide a violation that the
// configured feasibility test would reject: many removed rows, each violated below the tolerance, can add up (in the
// L1 or L2 norm) to a violation above the tolerance. The reported status and primal feasibility are checked against a
// residual computed independently from the returned constraint values

#include <algorithm>
#include <cmath>
#include <string>
#include <tuple>
#include <vector>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   constexpr size_t number_rows = 256;
   constexpr double fixed_value = 1e6;

   // x0 = 1e6 (fixed); with a free variable: min (x1 - 1)^2. Constraints: x0 + offset = 1e6 (256 rows of x0 only)
   SparseTestProblem many_fixed_rows_problem(double offset, bool with_free_variable) {
      SparseTestProblem problem;
      problem.name = "many_fixed_rows";
      problem.number_variables = with_free_variable ? 2 : 1;
      problem.number_constraints = number_rows;
      problem.objective = [=](const Vector<double>& x) { return with_free_variable ? (x[1] - 1.)*(x[1] - 1.) : 0.; };
      problem.gradient = [=](const Vector<double>& x, Vector<double>& g) {
         g[0] = 0.;
         if (with_free_variable) {
            g[1] = 2.*(x[1] - 1.);
         }
      };
      problem.constraints = [=](const Vector<double>& x, Vector<double>& c) {
         for (size_t row = 0; row < number_rows; ++row) {
            c[row] = x[0] + offset;
         }
      };
      for (size_t row = 0; row < number_rows; ++row) {
         problem.jacobian_rows.push_back(static_cast<uno_int>(row));
         problem.jacobian_columns.push_back(0);
         problem.linear_constraints.push_back(row);
      }
      problem.jacobian = [](const Vector<double>&, double* J) { std::fill(J, J + number_rows, 1.); };
      if (with_free_variable) {
         problem.hessian_rows = {1};
         problem.hessian_columns = {1};
         problem.hessian = [](const Vector<double>&, double rho, const Vector<double>&, double* H) { H[0] = 2.*rho; };
      }
      else {
         problem.hessian = [](const Vector<double>&, double, const Vector<double>&, double*) {};
      }
      problem.variables_lower_bounds = {fixed_value};
      problem.variables_upper_bounds = {fixed_value};
      problem.initial_point = {fixed_value};
      if (with_free_variable) {
         problem.variables_lower_bounds.push_back(-10.);
         problem.variables_upper_bounds.push_back(10.);
         problem.initial_point.push_back(0.);
      }
      problem.constraints_lower_bounds.assign(number_rows, fixed_value);
      problem.constraints_upper_bounds.assign(number_rows, fixed_value);
      return problem;
   }

   bool is_preset_available(const std::string& preset) {
      if (preset == "filtersqp") {
         return std::any_of(QPSolverFactory::available_solvers.begin(), QPSolverFactory::available_solvers.end(),
            [](const char* solver) { return std::string(solver) == "BQPD"; });
      }
      return !SymmetricIndefiniteLinearSolverFactory::available_solvers().empty();
   }

   // the violation of the returned constraint values, in the given norm
   double independent_violation(const Result& result, const std::string& residual_norm) {
      double l1{0.}, l2{0.}, inf{0.};
      for (size_t row = 0; row < number_rows; ++row) {
         const double violation = std::abs(result.constraint_values[row] - fixed_value);
         l1 += violation;
         l2 += violation*violation;
         inf = std::max(inf, violation);
      }
      if (residual_norm == "L1") {
         return l1;
      }
      if (residual_norm == "L2") {
         return std::sqrt(l2);
      }
      return inf;
   }

   // (preset, residual norm, offset of the constant constraints, with a free variable)
   using Parameters = std::tuple<std::string, std::string, double, bool>;

   class PreprocessingResidual: public ::testing::TestWithParam<Parameters> {
   protected:
      void SetUp() override {
         const auto& [preset, residual_norm, offset, with_free_variable] = this->GetParam();
         if (!is_preset_available(preset)) {
            GTEST_SKIP() << "preset not available";
         }
         // the ipopt preset relaxes the constraint bounds (by 1e-8 max(1, |bound|), i.e. 1e-2 here) before the
         // iterations: only the path without iterations (all the variables fixed) is relevant
         if (preset == "ipopt" && with_free_variable) {
            GTEST_SKIP() << "constraint bounds relaxed by the ipopt preset";
         }
      }
   };
} // namespace

TEST_P(PreprocessingResidual, StatusAgreesWithIndependentResidual) {
   const auto& [preset, residual_norm, offset, with_free_variable] = this->GetParam();
   const SparseTestModel model(many_fixed_rows_problem(offset, with_free_variable));
   Options options;
   DefaultOptions::load(options);
   Presets::set(options, preset);
   options.set_string("residual_norm", residual_norm);
   const double primal_tolerance = options.get_double("primal_tolerance");
   Logger::set_level(SILENT);
   Uno uno;
   const Result result = uno.solve(model, options);

   ASSERT_EQ(result.constraint_values.size(), number_rows);
   const double violation = independent_violation(result, residual_norm);
   if (violation <= primal_tolerance) {
      EXPECT_EQ(result.solution_status, SolutionStatus::FEASIBLE_KKT_POINT) << "violation " << violation;
   }
   else {
      EXPECT_NE(result.solution_status, SolutionStatus::FEASIBLE_KKT_POINT) << "violation " << violation;
      // the reported residual is not below the tolerance either
      EXPECT_GT(result.solution_primal_feasibility, primal_tolerance) << "violation " << violation;
   }
}

INSTANTIATE_TEST_SUITE_P(, PreprocessingResidual, ::testing::Combine(
   ::testing::Values("filtersqp", "ipopt"),
   ::testing::Values("L1", "L2", "INF"),
   // 9e-8: each row passes the elimination test, but the L1 and L2 norms of the 256 rows exceed 1e-6
   ::testing::Values(9e-8, 9e-10),
   ::testing::Bool()));
