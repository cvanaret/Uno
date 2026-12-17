// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Iterative refinement on the uncondensed Newton system of the primal-dual interior-point method, and singularity
// handling in the inertia correction strategy

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <gtest/gtest.h>
#include "ingredients/hessian_models/ExactHessian.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/LSR1Hessian.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/InteriorPointParameters.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/barrier_problems/PrimalDualInteriorPointProblem.hpp"
#include "ingredients/inertia_correction_strategies/PrimalDualInertiaCorrection.hpp"
#include "ingredients/inertia_correction_strategies/UnstableInertiaCorrection.hpp"
#include "ingredients/subproblem/NewtonSystem.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "ingredients/subproblem_solvers/EQPSolver.hpp"
#include "ingredients/subproblem_solvers/LinearSystem.hpp"
#include "ingredients/subproblem_solvers/SubproblemStatus.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/ScalingStrategy.hpp"
#include "model/Model.hpp"
#include "optimization/Direction.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "symbolic/IntegerRange.hpp"
#include "tools/Infinity.hpp"
#include "tools/Statistics.hpp"

using namespace uno;

namespace {
   // min  (x0 - 1)^2 + (x1 - 2)^2 + x0 x1
   // s.t. x0 + x1^2 = 1
   //      x0 - x1 <= 3   (slacked)
   //      0 <= x0 <= 10, x1 >= -5
   class BoundedModel: public Model {
   public:
      BoundedModel(): Model("bounded", 2, 2, 1., -1., 0) { }

      ProblemType get_problem_type() const override { return ProblemType::NONLINEAR; }
      bool has_jacobian_operator() const override { return false; }
      bool has_jacobian_transposed_operator() const override { return false; }
      bool has_hessian_operator() const override { return false; }
      bool has_hessian_matrix() const override { return true; }

      double evaluate_objective(const Vector<double>& x, EvaluationContext& /*context*/) const override {
         return std::pow(x[0] - 1., 2) + std::pow(x[1] - 2., 2) + x[0] * x[1];
      }
      void evaluate_constraints(const Vector<double>& x, Vector<double>& constraints, EvaluationContext& /*context*/) const override {
         constraints[0] = x[0] + x[1] * x[1];
         constraints[1] = x[0] - x[1];
      }
      void evaluate_objective_gradient(const Vector<double>& x, Vector<double>& gradient, EvaluationContext& /*context*/) const override {
         gradient[0] = 2. * (x[0] - 1.) + x[1];
         gradient[1] = 2. * (x[1] - 2.) + x[0];
      }
      View<const uno_int> get_jacobian_row_indices() const override { return view(this->jacobian_rows.data(), 4); }
      View<const uno_int> get_jacobian_column_indices() const override { return view(this->jacobian_columns.data(), 4); }
      void evaluate_jacobian(const Vector<double>& x, double* jacobian_values, EvaluationContext& /*context*/) const override {
         jacobian_values[0] = 1.;
         jacobian_values[1] = 2. * x[1];
         jacobian_values[2] = 1.;
         jacobian_values[3] = -1.;
      }
      // lower triangle: (0, 0), (1, 1), (1, 0)
      void compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const override {
         const uno_int rows[] = {0, 1, 1};
         const uno_int columns[] = {0, 1, 0};
         for (size_t index = 0; index < 3; ++index) {
            row_indices[index] = rows[index] + solver_indexing;
            column_indices[index] = columns[index] + solver_indexing;
         }
      }
      // Lagrangian rho f(x) - y^T c(x)
      void evaluate_lagrangian_hessian(const Vector<double>& /*x*/, double objective_multiplier, const Vector<double>& multipliers,
            View<double> hessian_values, EvaluationContext& /*context*/) const override {
         hessian_values[0] = 2. * objective_multiplier;
         hessian_values[1] = 2. * objective_multiplier - 2. * multipliers[0];
         hessian_values[2] = objective_multiplier;
      }
      void compute_jacobian_vector_product(const double*, const double*, double*, EvaluationContext& /*context*/) const override {
         throw std::runtime_error("not implemented");
      }
      void compute_jacobian_transposed_vector_product(const double*, const double*, double*,
            EvaluationContext& /*context*/) const override {
         throw std::runtime_error("not implemented");
      }
      void compute_hessian_vector_product(View<const double>, View<const double>, double, const Vector<double>&,
            View<double>, EvaluationContext& /*context*/) const override {
         throw std::runtime_error("not implemented");
      }

      const std::vector<double>& get_variables_lower_bounds() const override { return this->variables_lower_bounds; }
      const std::vector<double>& get_variables_upper_bounds() const override { return this->variables_upper_bounds; }
      const std::vector<double>& get_constraints_lower_bounds() const override { return this->constraints_lower_bounds; }
      const std::vector<double>& get_constraints_upper_bounds() const override { return this->constraints_upper_bounds; }
      const std::vector<size_t>& get_equality_constraints() const override { return this->equality_constraints; }
      const std::vector<size_t>& get_inequality_constraints() const override { return this->inequality_constraints; }
      const Collection<size_t>& get_linear_constraints() const override { return this->linear_constraints; }
      const Collection<size_t>& get_nonlinear_constraints() const override { return this->nonlinear_constraints; }

      void initial_primal_point(Vector<double>& x) const override {
         x[0] = 0.5;
         x[1] = 0.3;
      }
      void initial_dual_point(Vector<double>& multipliers) const override { multipliers.fill(0.); }
      void postprocess_solution(Iterate& /*iterate*/, Evaluations& /*evaluations*/) const override { }

      size_t number_jacobian_nonzeros() const override { return 4; }
      size_t number_hessian_nonzeros() const override { return 3; }

      size_t number_model_objective_evaluations() const override { return 0; }
      size_t number_model_constraints_evaluations() const override { return 0; }
      size_t number_model_objective_gradient_evaluations() const override { return 0; }
      size_t number_model_jacobian_evaluations() const override { return 0; }
      size_t number_model_hessian_evaluations() const override { return 0; }
      void reset_number_evaluations() const override { }

   private:
      const std::vector<uno_int> jacobian_rows{0, 0, 1, 1};
      const std::vector<uno_int> jacobian_columns{0, 1, 0, 1};
      const std::vector<double> variables_lower_bounds{0., -5.};
      const std::vector<double> variables_upper_bounds{10., INFINITY};
      const std::vector<double> constraints_lower_bounds{1., -INFINITY};
      const std::vector<double> constraints_upper_bounds{1., 3.};
      const std::vector<size_t> equality_constraints{0};
      const std::vector<size_t> inequality_constraints{1};
      const IntegerRange linear_constraints{1, 2};
      const IntegerRange nonlinear_constraints{0, 1};
   };

   Options make_options(const std::string& linear_solver, size_t min_steps, size_t max_steps) {
      Options options;
      DefaultOptions::load(options);
      Presets::set(options, "ipopt");
      options.set_string("linear_solver", linear_solver);
      options.set_integer("iterative_refinement_min_steps", static_cast<uno_int>(min_steps));
      options.set_integer("iterative_refinement_max_steps", static_cast<uno_int>(max_steps));
      return options;
   }

   // options with which iterative refinement always fails: the solver's failure handling is triggered
   Options make_failing_options(const std::string& linear_solver) {
      Options options = make_options(linear_solver, 1, 10);
      options.set_double("iterative_refinement_residual_ratio_max", 0.);
      options.set_double("iterative_refinement_residual_ratio_singular", 0.);
      return options;
   }

   bool supports_pivoting_tolerance_increase(const std::string& linear_solver) {
      return linear_solver == "MA27" || linear_solver == "MA57" || linear_solver == "MUMPS";
   }

   // the linear system scaling is switched on when iterative refinement fails (before the pivoting tolerance is increased)
   bool scales_on_demand(const Options& options) {
      return options.get_string("linear_system_scaling") != "none" && options.get_bool("linear_system_scaling_on_demand");
   }

   // opt into the linear system scaling (none by default)
   Options with_scaling(Options options, const std::string& method = "ruiz", bool on_demand = true) {
      options.set_string("linear_system_scaling", method);
      options.set_bool("linear_system_scaling_on_demand", on_demand);
      return options;
   }

   const ScalingStrategy* strategy_of(DirectSymmetricIndefiniteLinearSolver<double>* linear_solver) {
      return linear_solver->get_scaling_strategy();
   }

   // primal-dual inertia correction that counts the inertia-checked refactorizations
   class CountingInertiaCorrection: public PrimalDualInertiaCorrection {
   public:
      using PrimalDualInertiaCorrection::PrimalDualInertiaCorrection;
      size_t number_refactorizations{0};

      void refactorize_augmented_matrix(Statistics& statistics, const Subproblem& subproblem, double dual_regularization_parameter,
            const Inertia& expected_inertia, DirectSymmetricIndefiniteLinearSolver<double>& linear_solver,
            BlockAugmentedMatrix block_augmented_matrix, Range<> primal_regularization_variables) override {
         ++this->number_refactorizations;
         PrimalDualInertiaCorrection::refactorize_augmented_matrix(statistics, subproblem, dual_regularization_parameter,
            expected_inertia, linear_solver, block_augmented_matrix, primal_regularization_variables);
      }
   };

   // the primal-dual IPM ingredients at the initial iterate, with a strictly positive barrier parameter
   struct BarrierScenario {
      BoundedModel model{};
      Options options;
      OptimizationProblem problem{model, 100.};
      InteriorPointParameters parameters{0.99, 1e10, 0.25, 1e-2, 1e-2, 1e-5, 1., 1e-12};
      double barrier_parameter{0.1};
      PrimalDualInteriorPointProblem barrier_problem{problem, parameters, barrier_parameter, 100.};
      ExactHessian hessian_model{model};
      CountingInertiaCorrection inertia_correction;
      Subproblem subproblem{barrier_problem, hessian_model, inertia_correction};
      Statistics statistics{};
      Evaluations evaluations{model};
      Iterate iterate{};

      explicit BarrierScenario(const Options& options): options(options), inertia_correction(this->options) {
         this->hessian_model.initialize_statistics(this->statistics);
         this->inertia_correction.initialize_statistics(this->statistics);
         this->iterate = Iterate(this->model.number_variables, this->model.number_constraints);
         this->model.initial_primal_point(this->iterate.primals);
         this->barrier_problem.create_initial_iterate(this->iterate, this->evaluations);
         this->iterate.multipliers.constraints.fill(0.5);
      }

      const Direction& solve(EQPSolver<NoLowRankCorrection>& solver) {
         solver.initialize_statistics(this->statistics);
         solver.initialize_memory(this->subproblem);
         const WarmstartInformation warmstart_information{};
         const Vector<double> initial_point(this->barrier_problem.number_variables);
         return solver.solve(this->statistics, this->subproblem, this->iterate, Inf, initial_point,
            this->evaluations, warmstart_information);
      }
   };

   class BarrierSR1Hessian: public LSR1Hessian {
   public:
      BarrierSR1Hessian(const Model& model, const Options& options): LSR1Hessian(model, 1., options) {
         // I + (1,1)(1,1)ᵀ - (0,1)(0,1)ᵀ equals this fixture's exact Hessian at y0=0.5.
         this->number_entries_in_memory = 2;
         this->U.entry(0, 0) = this->U.entry(1, 0) = this->U.entry(1, 1) = 1.;
         this->correction_scaling[0] = 1.;
         this->correction_scaling[1] = -1.;
      }
   };

   struct LowRankBarrierScenario: BarrierScenario {
      BarrierSR1Hessian low_rank_hessian;
      Subproblem low_rank_subproblem;
      explicit LowRankBarrierScenario(const Options& options): BarrierScenario(options),
            low_rank_hessian(this->model, this->options),
            low_rank_subproblem(this->barrier_problem, this->low_rank_hessian, this->inertia_correction) { }
      const Direction& solve(EQPSolver<WoodburyCorrection>& solver) {
         solver.initialize_statistics(this->statistics);
         solver.initialize_memory(this->low_rank_subproblem);
         return solver.solve(this->statistics, this->low_rank_subproblem, this->iterate, Inf,
            Vector<double>(this->barrier_problem.number_variables), this->evaluations, {});
      }
   };

   // iterative refinement is tested with every available direct linear solver
   class IterativeRefinement: public testing::TestWithParam<std::string> { };

   // access to the linear solver and the refinement tolerance (to simulate failing, then accurate iterations)
   template <typename LowRankCorrection>
   class InspectableEQPSolverFor: public EQPSolver<LowRankCorrection> {
   public:
      using EQPSolver<LowRankCorrection>::EQPSolver;
      DirectSymmetricIndefiniteLinearSolver<double>* linear_solver_pointer() { return this->linear_solver.get(); }
      // per-iteration summary shown in the IR statistics column
      [[nodiscard]] std::string iteration_summary() const {
         return std::to_string(this->iteration_refinement_steps) + join(this->iteration_refinement_flags, ",");
      }
      void set_residual_ratio_max(double value) {
         this->iterative_refinement.residual_ratio_max = value;
         this->iterative_refinement.residual_ratio_singular = std::max(value, this->iterative_refinement.residual_ratio_singular);
      }
   };
   using InspectableEQPSolver = InspectableEQPSolverFor<NoLowRankCorrection>;
} // namespace

GTEST_ALLOW_UNINSTANTIATED_PARAMETERIZED_TEST(IterativeRefinement);
INSTANTIATE_TEST_SUITE_P(LinearSolvers, IterativeRefinement,
   testing::ValuesIn(SymmetricIndefiniteLinearSolverFactory::available_solvers()),
   [](const testing::TestParamInfo<std::string>& info) { return info.param; });

// condensing the uncondensed Newton RHS gives back the condensed RHS
TEST_P(IterativeRefinement, CondensedNewtonRHS) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   const std::unique_ptr<NewtonSystem> newton_system = scenario.subproblem.create_newton_system();
   ASSERT_EQ(newton_system->uncondensed_dimension(), 3 * scenario.barrier_problem.number_variables +
      scenario.barrier_problem.number_constraints - 2); // one bound per variable is infinite: x1 (upper), s (lower)
   const NewtonSystemContext context{scenario.statistics, scenario.iterate, scenario.evaluations};
   Vector<double> values(newton_system->number_nonzeros()), condensed_rhs(newton_system->dimension()),
      uncondensed_rhs(newton_system->uncondensed_dimension()), recondensed_rhs(newton_system->dimension());
   newton_system->evaluate(context, values.view());
   newton_system->assemble_rhs(context, condensed_rhs.view());
   newton_system->uncondense_rhs(condensed_rhs.view(), uncondensed_rhs.view());
   newton_system->condense_rhs(uncondensed_rhs.view(), recondensed_rhs.view());
   for (size_t index: Range(newton_system->dimension())) {
      EXPECT_NEAR(recondensed_rhs[index], condensed_rhs[index], 1e-12 * (1. + std::abs(condensed_rhs[index])));
   }
}

// the refined direction solves the uncondensed Newton system. The residuals are computed independently of the
// iterative refinement machinery, from the derivatives of the model:
//  stationarity:    W dx - J^T dy - dz_L - dz_U = -(∇f + damping - J^T y - z_L - z_U)
//  constraints:     J dx = -c(x)
//  complementarity: z_L dx + (x - l) dz_L = mu - (x - l) z_L   (idem for the upper bounds)
TEST_P(IterativeRefinement, DirectionSolvesUncondensedSystem) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   const Direction& direction = scenario.solve(solver);
   EXPECT_LE(solver.get_residual_ratio(), 1e-10);
   // the matrix is not regularized at this iterate (the residuals below assume it)
   ASSERT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), 0.);

   // barrier problem: variables (x0, x1, s), constraints c0 = x0 + x1^2 - 1 = 0 and c1 = x0 - x1 - s = 0
   const auto& x = scenario.iterate.primals;
   const auto& y = scenario.iterate.multipliers.constraints;
   const auto& z_L = scenario.iterate.multipliers.lower_bounds;
   const auto& z_U = scenario.iterate.multipliers.upper_bounds;
   const auto& dx = direction.primals;
   const auto& dy = direction.multipliers.constraints;
   const auto& dz_L = direction.multipliers.lower_bounds;
   const auto& dz_U = direction.multipliers.upper_bounds;
   const double mu = scenario.barrier_parameter;
   const double damping = scenario.parameters.damping_factor * mu;
   ASSERT_EQ(x.size(), 3);

   const double lower_bounds[3] = {0., -5., -INFINITY};
   const double upper_bounds[3] = {10., INFINITY, 3.};
   const double W[3][3] = {{2., 1., 0.}, {1., 2. - 2. * y[0], 0.}, {0., 0., 0.}};
   const double J[2][3] = {{1., 2. * x[1], 0.}, {1., -1., -1.}};
   const double gradient[3] = {2. * (x[0] - 1.) + x[1], 2. * (x[1] - 2.) + x[0], 0.};
   // damping of the variables bounded on one side only: x1 (lower), s (upper)
   const double damping_terms[3] = {0., damping, -damping};
   const double constraints[2] = {x[0] + x[1] * x[1] - 1., x[0] - x[1] - x[2]};

   const auto expect_near = [](double lhs, double rhs) {
      EXPECT_NEAR(lhs, rhs, 1e-9 * (1. + std::abs(rhs)));
   };
   for (size_t i: Range(3)) {
      double lhs = -dz_L[i] - dz_U[i];
      double rhs = -(gradient[i] + damping_terms[i] - z_L[i] - z_U[i]);
      for (size_t j: Range(3)) {
         lhs += W[i][j] * dx[j];
      }
      for (size_t k: Range(2)) {
         lhs -= J[k][i] * dy[k];
         rhs += J[k][i] * y[k];
      }
      expect_near(lhs, rhs);
   }
   for (size_t k: Range(2)) {
      double lhs = 0.;
      for (size_t j: Range(3)) {
         lhs += J[k][j] * dx[j];
      }
      expect_near(lhs, -constraints[k]);
   }
   for (size_t i: Range(3)) {
      if (std::isfinite(lower_bounds[i])) {
         const double distance = x[i] - lower_bounds[i];
         expect_near(z_L[i] * dx[i] + distance * dz_L[i], mu - distance * z_L[i]);
      }
      if (std::isfinite(upper_bounds[i])) {
         const double distance = x[i] - upper_bounds[i];
         expect_near(z_U[i] * dx[i] + distance * dz_U[i], mu - distance * z_U[i]);
      }
   }
}

// default: no refinement step when the solution is already accurate
TEST_P(IterativeRefinement, DefaultSkipsRefinementWhenAccurate) {
   Options options;
   DefaultOptions::load(options);
   Presets::set(options, "ipopt");
   options.set_string("linear_solver", GetParam());
   BarrierScenario scenario(options);
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   (void)scenario.solve(solver);
   EXPECT_EQ(solver.get_number_refinement_steps(), 0);
   EXPECT_LE(solver.get_residual_ratio(), 1e-10);
}

// IPOPT's default (min_steps = 1): one refinement step per solve
TEST_P(IterativeRefinement, IpoptMinimumPerformsOneStep) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   (void)scenario.solve(solver);
   EXPECT_EQ(solver.get_number_refinement_steps(), 1);
}

// max_steps = 0 disables iterative refinement altogether (min_steps is then irrelevant)
TEST_P(IterativeRefinement, DisabledWhenMaxIsZero) {
   BarrierScenario scenario(make_options(GetParam(), 1, 0));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   const Direction& direction = scenario.solve(solver);
   EXPECT_EQ(solver.get_number_refinement_steps(), 0);
   EXPECT_TRUE(std::isnan(solver.get_residual_ratio()));
   EXPECT_FALSE(solver.is_matrix_deemed_singular());
   EXPECT_TRUE(std::isfinite(direction.norm));
}

TEST_P(IterativeRefinement, MinimumNumberOfSteps) {
   BarrierScenario scenario(make_options(GetParam(), 3, 3));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   (void)scenario.solve(solver);
   EXPECT_EQ(solver.get_number_refinement_steps(), 3);
}

TEST_P(IterativeRefinement, InconsistentOptions) {
   EXPECT_THROW(EQPSolver<NoLowRankCorrection> solver(make_options(GetParam(), 2, 1)), std::invalid_argument);
   Options options = make_options(GetParam(), 1, 10);
   options.set_double("iterative_refinement_improvement_factor", 0.);
   EXPECT_THROW(EQPSolver<NoLowRankCorrection> solver(options), std::invalid_argument);
   options.set_double("iterative_refinement_improvement_factor", 1.5);
   EXPECT_THROW(EQPSolver<NoLowRankCorrection> solver(options), std::invalid_argument);
   options = make_options(GetParam(), 1, 10);
   options.set_double("iterative_refinement_residual_ratio_max", -1.);
   EXPECT_THROW(EQPSolver<NoLowRankCorrection> solver(options), std::invalid_argument);
}

// failure path inside the solver: the pivoting tolerance is increased (if supported) and the matrix refactorized with an
// inertia check, then the matrix is deemed singular and regularized. The direction is still computed
TEST_P(IterativeRefinement, FailureIncreasesPivotingToleranceThenRegularizes) {
   BarrierScenario scenario(make_failing_options(GetParam()));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   const Direction& direction = scenario.solve(solver);
   ASSERT_GT(solver.get_residual_ratio(), 0.) << "the residual ratio is exactly zero: the failure path cannot be tested";
   const size_t expected_increases = (scales_on_demand(scenario.options) ? 1 : 0) + (supports_pivoting_tolerance_increase(GetParam()) ? 1 : 0);
   // the refactorizations with scaling and with the increased pivoting tolerance go through the inertia correction strategy
   EXPECT_EQ(scenario.inertia_correction.number_refactorizations, expected_increases);
   EXPECT_TRUE(solver.is_matrix_deemed_singular());
   // pretend singular: the dual regularization is added first. The dual regularization block ends the matrix values
   const auto& linear_system = static_cast<const LinearSystem&>(solver.get_workspace());
   EXPECT_LT(linear_system.matrix_values[linear_system.number_nonzeros - 1], 0.);
   EXPECT_NE(direction.status, SubproblemStatus::INFEASIBLE);
   EXPECT_TRUE(std::isfinite(direction.norm));
}

// second-order corrections never modify the factorization, even when refinement fails
TEST_P(IterativeRefinement, SecondOrderCorrectionDoesNotModifyFactorization) {
   BarrierScenario scenario(make_failing_options(GetParam()));
   EQPSolver<NoLowRankCorrection> solver(scenario.options);
   (void)scenario.solve(solver);
   const double primal_regularization = scenario.inertia_correction.get_primal_regularization_factor();

   Iterate trial_iterate = scenario.iterate;
   Evaluations trial_evaluations{scenario.model};
   solver.initialize_statistics(scenario.statistics);
   solver.initialize_second_order_corrections(scenario.subproblem, scenario.iterate, trial_iterate, scenario.evaluations,
      trial_evaluations);
   const Direction& direction = solver.compute_second_order_correction(scenario.statistics, scenario.subproblem, scenario.iterate);
   EXPECT_FALSE(solver.is_matrix_deemed_singular());
   EXPECT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), primal_regularization);
   for (size_t variable_index: Range(scenario.barrier_problem.number_variables)) {
      EXPECT_TRUE(std::isfinite(direction.primals[variable_index]));
   }
}

// a matrix deemed singular is first given a dual regularization, then an increasing primal regularization
TEST_P(IterativeRefinement, SingularMatrixIsRegularized) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   const auto linear_solver = SymmetricIndefiniteLinearSolverFactory::create(scenario.options);
   auto& linear_system = linear_solver->get_linear_system();
   linear_system.initialize_augmented_system(scenario.subproblem);
   linear_solver->initialize_memory();
   auto block_augmented_matrix = scenario.subproblem.compute_block_augmented_matrix(linear_system);
   scenario.subproblem.evaluate_lagrangian_hessian(scenario.statistics, scenario.iterate, block_augmented_matrix.hessian,
      scenario.evaluations);
   scenario.subproblem.evaluate_jacobian(scenario.iterate, block_augmented_matrix.jacobian, scenario.evaluations);
   linear_solver->do_symbolic_analysis();
   const double dual_regularization_parameter = scenario.subproblem.dual_regularization_factor();
   scenario.subproblem.regularize_augmented_matrix(scenario.statistics, dual_regularization_parameter, *linear_solver,
      block_augmented_matrix);
   // the inertia is correct without regularization
   EXPECT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), 0.);
   EXPECT_EQ(block_augmented_matrix.dual_inertia_correction[0], 0.);

   // 1st singularity: dual regularization
   ASSERT_TRUE(scenario.subproblem.regularize_singular_augmented_matrix(scenario.statistics, dual_regularization_parameter,
      *linear_solver, block_augmented_matrix));
   const double expected_dual_regularization = scenario.options.get_double("dual_regularization_fraction") * dual_regularization_parameter;
   EXPECT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), 0.);
   EXPECT_DOUBLE_EQ(block_augmented_matrix.dual_inertia_correction[0], -expected_dual_regularization);
   EXPECT_FALSE(linear_solver->matrix_is_singular());

   // 2nd singularity: primal regularization
   ASSERT_TRUE(scenario.subproblem.regularize_singular_augmented_matrix(scenario.statistics, dual_regularization_parameter,
      *linear_solver, block_augmented_matrix));
   EXPECT_DOUBLE_EQ(scenario.inertia_correction.get_primal_regularization_factor(),
      scenario.options.get_double("primal_regularization_initial_factor"));
   EXPECT_DOUBLE_EQ(block_augmented_matrix.primal_inertia_correction[0], scenario.options.get_double("primal_regularization_initial_factor"));

   // refactorization (e.g. after a pivoting tolerance increase) keeps the current regularization if the inertia is correct
   scenario.subproblem.refactorize_augmented_matrix(scenario.statistics, dual_regularization_parameter, *linear_solver,
      block_augmented_matrix);
   EXPECT_DOUBLE_EQ(scenario.inertia_correction.get_primal_regularization_factor(),
      scenario.options.get_double("primal_regularization_initial_factor"));
   EXPECT_DOUBLE_EQ(block_augmented_matrix.dual_inertia_correction[0], -expected_dual_regularization);
   EXPECT_FALSE(linear_solver->matrix_is_singular());
}

// the per-iteration summary (IR statistics column) is reset at each iteration, not accumulated over the iterations
TEST_P(IterativeRefinement, IterationSummaryIsResetAtEachIteration) {
   BarrierScenario scenario(make_options(GetParam(), 2, 2)); // exactly 2 refinement steps per solve
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   EXPECT_EQ(solver.iteration_summary(), "2");
   (void)scenario.solve(solver);
   EXPECT_EQ(solver.iteration_summary(), "2");
}

// failed refinement with a residual ratio below residual_ratio_singular: after the pivoting tolerance increase (if
// supported), the inaccurate solution is accepted and the matrix is not deemed singular (no regularization)
TEST_P(IterativeRefinement, InaccurateSolutionIsAcceptedBelowSingularThreshold) {
   Options options = make_options(GetParam(), 1, 10);
   options.set_double("iterative_refinement_residual_ratio_max", 0.);
   options.set_double("iterative_refinement_residual_ratio_singular", 1.);
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   const Direction& direction = scenario.solve(solver);
   ASSERT_GT(solver.get_residual_ratio(), 0.) << "the residual ratio is exactly zero: the failure path cannot be tested";
   EXPECT_FALSE(solver.is_matrix_deemed_singular());
   const std::string summary = solver.iteration_summary();
   const std::string expected_flags = std::string(scales_on_demand(scenario.options) ? "scal," : "") +
      (supports_pivoting_tolerance_increase(GetParam()) ? "piv," : "") + "inac";
   EXPECT_EQ(summary.substr(summary.size() - expected_flags.size()), expected_flags);
   EXPECT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), 0.);
   EXPECT_TRUE(std::isfinite(direction.norm));
}

// stagnation: refinement stops after min_steps + 1 steps when the residual ratio does not improve enough (here, any
// step stagnates), in each solve of the failure handling
TEST_P(IterativeRefinement, StagnationStopsRefinement) {
   Options options = make_options(GetParam(), 1, 10);
   options.set_double("iterative_refinement_residual_ratio_max", 0.);
   options.set_double("iterative_refinement_residual_ratio_singular", 1.);
   options.set_double("iterative_refinement_improvement_factor", 1e-300);
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   // + refactorizations (scaling, pivoting tolerance)
   const size_t number_solves = 1 + (scales_on_demand(scenario.options) ? 1 : 0) + (supports_pivoting_tolerance_increase(GetParam()) ? 1 : 0);
   EXPECT_EQ(solver.get_number_refinement_steps(), 2 * number_solves);
}

TEST_P(IterativeRefinement, LowRankMatchesExplicitHessianAndRefinesOnce) {
   const Options options = make_options(GetParam(), 1, 10);
   BarrierScenario reference(options);
   EQPSolver<NoLowRankCorrection> exact_solver(options);
   const Direction& expected = reference.solve(exact_solver);
   LowRankBarrierScenario scenario(options);
   EQPSolver<WoodburyCorrection> solver(options, WoodburyCorrection(scenario.low_rank_hessian));
   const Direction& direction = scenario.solve(solver);
   ASSERT_EQ(direction.status, SubproblemStatus::OPTIMAL);
   EXPECT_EQ(solver.get_number_refinement_steps(), 1);
   EXPECT_LE(solver.get_residual_ratio(), 1e-10);
   const auto compare = [](const Vector<double>& actual, const Vector<double>& expected) {
      ASSERT_EQ(actual.size(), expected.size());
      for (size_t i: Range(actual.size())) EXPECT_NEAR(actual[i], expected[i], 1e-10 * (1. + std::abs(expected[i])));
   };
   compare(direction.primals, expected.primals);
   compare(direction.multipliers.constraints, expected.multipliers.constraints);
   compare(direction.multipliers.lower_bounds, expected.multipliers.lower_bounds);
   compare(direction.multipliers.upper_bounds, expected.multipliers.upper_bounds);
}

TEST_P(IterativeRefinement, LowRankRecoveryRefreshesCorrectionAndSOCPreservesMatrix) {
   for (const bool scaled: {false, true}) {
      SCOPED_TRACE(scaled);
      Options options = make_failing_options(GetParam());
      options.set_double("dual_regularization_fraction", 1.);
      options = with_scaling(options, scaled ? "ruiz" : "none");
      LowRankBarrierScenario scenario(options);
      InspectableEQPSolverFor<WoodburyCorrection> solver(options, WoodburyCorrection(scenario.low_rank_hessian));
      const Direction& direction = scenario.solve(solver);
      ASSERT_GT(solver.get_residual_ratio(), 0.);
      EXPECT_TRUE(solver.is_matrix_deemed_singular());
      const size_t expected_refactorizations = (scaled ? 1 : 0) + (supports_pivoting_tolerance_increase(GetParam()) ? 1 : 0);
      EXPECT_EQ(scenario.inertia_correction.number_refactorizations, expected_refactorizations);
      const ScalingStrategy* scaling = strategy_of(solver.linear_solver_pointer());
      if (scaled) {
         ASSERT_NE(scaling, nullptr);
         EXPECT_TRUE(scaling->is_last_factorization_scaled());
         EXPECT_EQ(scaling->get_number_scaling_computations(), 1);
      }
      ASSERT_EQ(direction.status, SubproblemStatus::OPTIMAL);
      const auto& system = static_cast<const LinearSystem&>(solver.get_workspace());
      const auto check_full_residual = [&] {
         Vector<double> product(system.dimension);
         system.compute_matrix_vector_product(system.solution.data(), product.data());
         // Add the known low-rank block [[1,1],[1,0]] independently of the residual implementation.
         product[0] += system.solution[0] + system.solution[1];
         product[1] += system.solution[0];
         for (size_t i: Range(system.dimension)) EXPECT_NEAR(product[i], system.rhs[i], 1e-10 * (1. + std::abs(system.rhs[i])));
      };
      check_full_residual();
      const Vector<double> matrix_values = system.matrix_values;
      const size_t refactorizations = scenario.inertia_correction.number_refactorizations;
      Iterate trial_iterate = scenario.iterate;
      Evaluations trial_evaluations(scenario.model);
      solver.initialize_second_order_corrections(scenario.low_rank_subproblem, scenario.iterate, trial_iterate,
         scenario.evaluations, trial_evaluations);
      const Direction& soc = solver.compute_second_order_correction(scenario.statistics, scenario.low_rank_subproblem, scenario.iterate);
      EXPECT_EQ(soc.status, SubproblemStatus::OPTIMAL);
      EXPECT_FALSE(solver.is_matrix_deemed_singular());
      EXPECT_EQ(scenario.inertia_correction.number_refactorizations, refactorizations);
      for (size_t i: Range(matrix_values.size())) EXPECT_DOUBLE_EQ(matrix_values[i], system.matrix_values[i]);
      check_full_residual();
      if (scaled) {
         EXPECT_EQ(scaling->get_number_scaling_computations(), 1);
      }
   }
}

// Stop after scaling/pivot retries: a singularity retry could hide a stale Woodbury correction.
TEST_P(IterativeRefinement, LowRankRefactorizationRefreshesCorrectionWithoutSingularRecovery) {
   Options options = with_scaling(make_options(GetParam(), 1, 1));
   options.set_double("iterative_refinement_residual_ratio_max", 0.);
   options.set_double("iterative_refinement_residual_ratio_singular", 1.);
   LowRankBarrierScenario scenario(options);
   EQPSolver<WoodburyCorrection> solver(options, WoodburyCorrection(scenario.low_rank_hessian));
   const Direction& direction = scenario.solve(solver);
   ASSERT_EQ(direction.status, SubproblemStatus::OPTIMAL);
   EXPECT_FALSE(solver.is_matrix_deemed_singular());
   EXPECT_EQ(scenario.inertia_correction.number_refactorizations,
      1 + (supports_pivoting_tolerance_increase(GetParam()) ? 1 : 0));
   const auto& system = static_cast<const LinearSystem&>(solver.get_workspace());
   Vector<double> product(system.dimension);
   system.compute_matrix_vector_product(system.solution.data(), product.data());
   // Add the known low-rank block independently of the residual implementation.
   product[0] += system.solution[0] + system.solution[1];
   product[1] += system.solution[0];
   for (size_t i: Range(system.dimension)) {
      EXPECT_NEAR(product[i], system.rhs[i], 1e-10 * (1. + std::abs(system.rhs[i])));
   }
}

// failed refinement switches the linear system scaling on first (then kept), then increases the pivoting tolerance
TEST_P(IterativeRefinement, FailureSwitchesScalingOnBeforePivotingTolerance) {
   Options options = make_options(GetParam(), 1, 10);
   options.set_double("iterative_refinement_residual_ratio_max", 0.);
   options.set_double("iterative_refinement_residual_ratio_singular", 1.);
   options = with_scaling(options);
   ASSERT_TRUE(scales_on_demand(options));
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   const ScalingStrategy* scaled_solver = strategy_of(solver.linear_solver_pointer());
   ASSERT_NE(scaled_solver, nullptr);
   EXPECT_TRUE(scaled_solver->is_active());
   EXPECT_TRUE(scaled_solver->is_last_factorization_scaled());
   EXPECT_EQ(scaled_solver->get_number_scaling_computations(), 1);
   const std::string summary = solver.iteration_summary();
   EXPECT_NE(summary.find("scal"), std::string::npos);
   if (supports_pivoting_tolerance_increase(GetParam())) {
      EXPECT_LT(summary.find("scal"), summary.find("piv"));
   }
   // next iteration (new matrix): the scaling is still on and recomputed once
   (void)scenario.solve(solver);
   EXPECT_TRUE(scaled_solver->is_last_factorization_scaled());
   EXPECT_EQ(scaled_solver->get_number_scaling_computations(), 2);
}

// performance guard: when refinement succeeds, the scaling is never computed
TEST_P(IterativeRefinement, NoScalingWhenRefinementSucceeds) {
   BarrierScenario scenario(with_scaling(make_options(GetParam(), 1, 10)));
   ASSERT_TRUE(scales_on_demand(scenario.options));
   InspectableEQPSolver solver(scenario.options);
   for (size_t iteration = 0; iteration < 3; ++iteration) {
      (void)scenario.solve(solver);
   }
   const ScalingStrategy* scaled_solver = strategy_of(solver.linear_solver_pointer());
   ASSERT_NE(scaled_solver, nullptr);
   EXPECT_FALSE(scaled_solver->is_active());
   EXPECT_EQ(scaled_solver->get_number_scaling_computations(), 0);
}

// no linear system scaling (default): no strategy, and the solvers' own scalings are kept
TEST_P(IterativeRefinement, ScalingDisabled) {
   Options options = make_failing_options(GetParam());
   options.set_string("linear_system_scaling", "none");
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   EXPECT_EQ(strategy_of(solver.linear_solver_pointer()), nullptr);
   EXPECT_EQ(solver.iteration_summary().find("scal"), std::string::npos);
}

// scaling all the matrices does not change the direction
TEST_P(IterativeRefinement, ScaledDirectionEqualsUnscaledDirection) {
   Options reference_options = make_options(GetParam(), 1, 10);
   reference_options.set_string("linear_system_scaling", "none");
   BarrierScenario reference_scenario(reference_options);
   EQPSolver<NoLowRankCorrection> reference_solver(reference_scenario.options);
   const Direction& reference = reference_scenario.solve(reference_solver);
   Options options = make_options(GetParam(), 1, 10);
   options.set_string("linear_system_scaling", "ruiz");
   options.set_bool("linear_system_scaling_on_demand", false);
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   const Direction& direction = scenario.solve(solver);
   const ScalingStrategy* scaled_solver = strategy_of(solver.linear_solver_pointer());
   ASSERT_NE(scaled_solver, nullptr);
   EXPECT_TRUE(scaled_solver->is_last_factorization_scaled());
   EXPECT_LE(solver.get_residual_ratio(), 1e-10);
   for (size_t index: Range(scenario.barrier_problem.number_variables)) {
      EXPECT_NEAR(direction.primals[index], reference.primals[index], 1e-9 * (1. + std::abs(reference.primals[index]))) << "ruiz";
   }
   for (size_t index: Range(scenario.barrier_problem.number_constraints)) {
      EXPECT_NEAR(direction.multipliers.constraints[index], reference.multipliers.constraints[index],
         1e-9 * (1. + std::abs(reference.multipliers.constraints[index]))) << "ruiz";
   }
}

// second-order corrections reuse the scaled factorization: no scaling computation, no activation
TEST_P(IterativeRefinement, SecondOrderCorrectionDoesNotComputeScaling) {
   // the scaling is switched on during the direction computation
   Options options = with_scaling(make_failing_options(GetParam()));
   BarrierScenario scenario(options);
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   const ScalingStrategy* scaled_solver = strategy_of(solver.linear_solver_pointer());
   ASSERT_NE(scaled_solver, nullptr);
   ASSERT_TRUE(scaled_solver->is_active());
   const size_t number_computations = scaled_solver->get_number_scaling_computations();

   Iterate trial_iterate = scenario.iterate;
   Evaluations trial_evaluations{scenario.model};
   solver.initialize_second_order_corrections(scenario.subproblem, scenario.iterate, trial_iterate, scenario.evaluations,
      trial_evaluations);
   const Direction& direction = solver.compute_second_order_correction(scenario.statistics, scenario.subproblem, scenario.iterate);
   EXPECT_EQ(scaled_solver->get_number_scaling_computations(), number_computations);
   EXPECT_TRUE(scaled_solver->is_last_factorization_scaled());
   for (size_t variable_index: Range(scenario.barrier_problem.number_variables)) {
      EXPECT_TRUE(std::isfinite(direction.primals[variable_index]));
   }
}

// SOC before any activation: the scaling stays off even if refinement fails in the SOC solve
TEST_P(IterativeRefinement, SecondOrderCorrectionNeverActivatesScaling) {
   BarrierScenario scenario(with_scaling(make_options(GetParam(), 1, 10)));
   InspectableEQPSolver solver(scenario.options);
   (void)scenario.solve(solver);
   solver.set_residual_ratio_max(0.); // refinement fails from now on
   Iterate trial_iterate = scenario.iterate;
   Evaluations trial_evaluations{scenario.model};
   solver.initialize_second_order_corrections(scenario.subproblem, scenario.iterate, trial_iterate, scenario.evaluations,
      trial_evaluations);
   (void)solver.compute_second_order_correction(scenario.statistics, scenario.subproblem, scenario.iterate);
   const ScalingStrategy* scaled_solver = strategy_of(solver.linear_solver_pointer());
   ASSERT_NE(scaled_solver, nullptr);
   EXPECT_FALSE(scaled_solver->is_active());
   EXPECT_EQ(scaled_solver->get_number_scaling_computations(), 0);
}

namespace {
   // linear solver whose inertia is wrong until the scaling is switched on (e.g. badly scaled matrix with an unreliable
   // inertia): forwards to an unscaled solver
   class UnreliableInertiaSolver: public DirectSymmetricIndefiniteLinearSolver<double> {
   public:
      // supports_scaling: a scaling strategy (on demand) is attached
      UnreliableInertiaSolver(std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> solver, bool supports_scaling):
            solver(std::move(solver)) {
         if (supports_scaling) {
            this->set_scaling_strategy(std::make_unique<ScalingStrategy>(LinearSystemScalingParameters{}));
         }
      }

      void initialize_memory() override { this->solver->initialize_memory(); }
      void do_symbolic_analysis() override { this->solver->do_symbolic_analysis(); }
      [[nodiscard]] Inertia get_inertia() const override {
         if (this->scaling_strategy != nullptr && this->scaling_strategy->is_last_factorization_scaled()) {
            return this->solver->get_inertia();
         }
         return {this->solver->get_linear_system().dimension, 0, 0}; // wrong whatever the regularization
      }
      [[nodiscard]] size_t number_negative_eigenvalues() const override { return this->get_inertia().negative; }
      [[nodiscard]] bool matrix_is_singular() const override { return this->solver->matrix_is_singular(); }
      [[nodiscard]] size_t rank() const override { return this->solver->rank(); }
      [[nodiscard]] LinearSystem& get_linear_system() override { return this->solver->get_linear_system(); }
      [[nodiscard]] COOLinearSystem& get_coo_linear_system() override { return this->solver->get_coo_linear_system(); }

   protected:
      void factorize(bool is_matrix_positive_definite) override {
         this->solver->do_numerical_factorization(is_matrix_positive_definite); // (scaled) values set by the base class
      }
      void solve(const double* rhs, double* solution, size_t number_of_rhs) override {
         this->solver->solve_indefinite_system(rhs, solution, number_of_rhs);
      }

   private:
      std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> solver;
   };

   void regularize(BarrierScenario& scenario, UnreliableInertiaSolver& linear_solver) {
      auto& linear_system = linear_solver.get_linear_system();
      linear_system.initialize_augmented_system(scenario.subproblem);
      linear_solver.initialize_memory();
      auto block_augmented_matrix = scenario.subproblem.compute_block_augmented_matrix(linear_system);
      scenario.subproblem.evaluate_lagrangian_hessian(scenario.statistics, scenario.iterate, block_augmented_matrix.hessian,
         scenario.evaluations);
      scenario.subproblem.evaluate_jacobian(scenario.iterate, block_augmented_matrix.jacobian, scenario.evaluations);
      linear_solver.do_symbolic_analysis();
      scenario.subproblem.regularize_augmented_matrix(scenario.statistics, scenario.subproblem.dual_regularization_factor(),
         linear_solver, block_augmented_matrix);
   }
} // namespace

// last resort of the inertia correction: when the regularization exceeds its threshold, the scaling is switched on once
// and the inertia correction restarts from the initial regularization
TEST_P(IterativeRefinement, FailedInertiaCorrectionSwitchesScalingOn) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   UnreliableInertiaSolver linear_solver(SymmetricIndefiniteLinearSolverFactory::create(scenario.options, false), true);
   EXPECT_NO_THROW(regularize(scenario, linear_solver));
   ASSERT_NE(linear_solver.get_scaling_strategy(), nullptr);
   EXPECT_TRUE(linear_solver.get_scaling_strategy()->is_active());
   EXPECT_TRUE(linear_solver.get_scaling_strategy()->is_last_factorization_scaled());
   // the inertia is correct without regularization once scaled
   EXPECT_EQ(scenario.inertia_correction.get_primal_regularization_factor(), 0.);
}

TEST_P(IterativeRefinement, FailedInertiaCorrectionWithoutScalingThrows) {
   BarrierScenario scenario(make_options(GetParam(), 1, 10));
   UnreliableInertiaSolver linear_solver(SymmetricIndefiniteLinearSolverFactory::create(scenario.options, false), false);
   EXPECT_THROW(regularize(scenario, linear_solver), UnstableInertiaCorrection);
   EXPECT_EQ(linear_solver.get_scaling_strategy(), nullptr);
}

// options without the defaults (e.g. a standalone linear solver): the factory does not require the scaling options and
// attaches no strategy
TEST_P(IterativeRefinement, FactoryWithoutScalingOptions) {
   Options options;
   options.set_string("linear_solver", GetParam());
   std::unique_ptr<DirectSymmetricIndefiniteLinearSolver<double>> linear_solver;
   ASSERT_NO_THROW(linear_solver = SymmetricIndefiniteLinearSolverFactory::create(options));
   EXPECT_EQ(linear_solver->get_scaling_strategy(), nullptr);
}
