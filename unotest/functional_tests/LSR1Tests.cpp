// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The L-SR1 Hessian approximation may be indefinite. In the equality-constrained subproblems, the inertia correction does
// not see its low-rank part: the direction could be an ascent direction, and the line search failed. The combination is
// rejected before the first iteration; L-SR1 requires a trust region

#include <string>
#include <vector>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "Uno.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/Result.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "tools/Logger.hpp"

using namespace uno;

namespace {
   // Rosenbrock function, with optional bounds on x0 and an optional equality constraint x0 + x1 = 2. Solution: (1, 1)
   DenseTestModel rosenbrock(bool with_bounds, bool with_equality_constraint) {
      const size_t number_constraints = with_equality_constraint ? 1 : 0;
      const std::vector<double> constraint_bounds(number_constraints, 2.);
      return DenseTestModel("rosenbrock", 2, number_constraints, ProblemType::NONLINEAR,
         [](const Vector<double>& x) { return 100.*(x[1] - x[0]*x[0])*(x[1] - x[0]*x[0]) + (1. - x[0])*(1. - x[0]); },
         [](const Vector<double>& x, Vector<double>& g) {
            g[0] = 400.*x[0]*x[0]*x[0] - 400.*x[0]*x[1] + 2.*x[0] - 2.;
            g[1] = 200.*(x[1] - x[0]*x[0]);
         },
         [=](const Vector<double>& x, Vector<double>& c) { if (with_equality_constraint) c[0] = x[0] + x[1]; },
         [=](const Vector<double>&, double* J) { if (with_equality_constraint) J[0] = J[1] = 1.; },
         [](const Vector<double>& x, double rho, const Vector<double>&, double* H) {
            H[0] = rho*(1200.*x[0]*x[0] - 400.*x[1] + 2.);
            H[1] = -400.*rho*x[0];
            H[2] = 200.*rho;
         },
         {with_bounds ? -5. : -Inf, -Inf}, {with_bounds ? 5. : Inf, Inf}, constraint_bounds, constraint_bounds, {-1.2, 1.});
   }

   Options lsr1_options(const std::string& preset) {
      Options options;
      DefaultOptions::load(options);
      Presets::set(options, preset);
      options.set_string("hessian_model", "LSR1");
      Logger::set_level(SILENT);
      return options;
   }

   void expect_rejected(const Model& model, const Options& options) {
      Uno uno;
      const Result result = uno.solve(model, options);
      EXPECT_EQ(result.optimization_status, OptimizationStatus::ALGORITHMIC_ERROR);
      EXPECT_EQ(result.number_iterations, 0);
   }
} // namespace

TEST(LSR1, RejectedByTheInteriorPointMethod) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the interior-point method requires a linear solver";
   }
   expect_rejected(rosenbrock(true, false), lsr1_options("ipopt"));
}

TEST(LSR1, RejectedByTheLineSearchMethodWithoutInequalityConstraints) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the equality-constrained subproblems require a linear solver";
   }
   Options options = lsr1_options("filtersqp");
   options.set_string("globalization_mechanism", "LS");
   options.set_string("inertia_correction_strategy", "primal_dual");
   expect_rejected(rosenbrock(false, false), options); // unconstrained
   expect_rejected(rosenbrock(false, true), options); // equality-constrained
}

TEST(LSR1, ErrorMessageNamesTheAlternatives) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the interior-point method requires a linear solver";
   }
   const DenseTestModel model = rosenbrock(true, false);
   Options options = lsr1_options("ipopt");
   Logger::set_level(INFO);
   testing::internal::CaptureStdout();
   testing::internal::CaptureStderr();
   Uno uno;
   static_cast<void>(uno.solve(model, options));
   Logger::flush();
   const std::string output = testing::internal::GetCapturedStdout() + testing::internal::GetCapturedStderr();
   Logger::set_level(SILENT);
   EXPECT_NE(output.find("requires a trust region"), std::string::npos) << output;
   EXPECT_NE(output.find("LBFGS"), std::string::npos) << output;
}

// with a trust region, L-SR1 is supported with and without inequality constraints
TEST(LSR1, TrustRegionMethod) {
#ifndef HAS_BQPD
   GTEST_SKIP() << "the test requires BQPD";
#else
   Options options = lsr1_options("filtersqp");
   options.set_string("QP_solver", "BQPD");
   for (const bool with_bounds: {false, true}) {
      for (const bool with_equality_constraint: {false, true}) {
         SCOPED_TRACE(std::string(with_bounds ? "bounds" : "no bounds") +
            (with_equality_constraint ? ", equality constraint" : ", no constraint"));
         const DenseTestModel model = rosenbrock(with_bounds, with_equality_constraint);
         Uno uno;
         const Result result = uno.solve(model, options);
         ASSERT_EQ(result.optimization_status, OptimizationStatus::SUCCESS);
         EXPECT_EQ(result.solution_status, SolutionStatus::FEASIBLE_KKT_POINT);
         EXPECT_NE(uno.get_method_description().find("L-SR1"), std::string::npos) << uno.get_method_description();
         EXPECT_NEAR(result.primal_solution[0], 1., 1e-4);
         EXPECT_NEAR(result.primal_solution[1], 1., 1e-4);
      }
   }
#endif
}

// the auto preset picks the interior-point method for large problems, unless the user asks for L-SR1
TEST(LSR1, AutoPresetPicksATrustRegionMethod) {
#ifndef HAS_BQPD
   GTEST_SKIP() << "the test requires BQPD";
#else
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "the auto preset picks the interior-point method only if a linear solver is available";
   }
   constexpr size_t dimension = 2000;
   const DenseTestModel model("large", dimension, 0, ProblemType::NONLINEAR,
      [](const Vector<double>&) { return 0.; }, [](const Vector<double>&, Vector<double>&) { },
      [](const Vector<double>&, Vector<double>&) { }, [](const Vector<double>&, double*) { },
      [](const Vector<double>&, double, const Vector<double>&, double*) { },
      std::vector<double>(dimension, 0.), std::vector<double>(dimension, 1.), {}, {}, std::vector<double>(dimension, 0.5));

   Options user_options;
   Options options;
   Presets::set(model, options, "auto", user_options);
   ASSERT_EQ(options.get_string("globalization_mechanism"), "LS");

   user_options.set_string("hessian_model", "LSR1");
   Options options_with_lsr1;
   Presets::set(model, options_with_lsr1, "auto", user_options);
   EXPECT_EQ(options_with_lsr1.get_string("globalization_mechanism"), "TR");
   EXPECT_EQ(options_with_lsr1.get_string("inequality_handling_method"), "inequality_constrained");
#endif
}
