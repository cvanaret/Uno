// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <limits>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/DirectQuasiNewtonHessian.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/LBFGSHessian.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/LSR1Hessian.hpp"
#include "ingredients/inertia_correction_strategies/NoInertiaCorrection.hpp"
#include "ingredients/inertia_correction_strategies/PrimalDualInertiaCorrection.hpp"
#include "ingredients/subproblem_solvers/EQPSolver.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "tools/Statistics.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "ingredients/subproblem_solvers/COOLinearSystem.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/LowRankCorrection.hpp"
#include "linear_algebra/CompensatedSum.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"

using namespace uno;

namespace {
   class SyntheticHessian: public DirectQuasiNewtonHessian {
   public:
      SyntheticHessian(const Model& model, const Options& options): DirectQuasiNewtonHessian("synthetic", model, 1., options) { }
      std::vector<std::vector<double>> columns{};
      std::vector<double> coefficients{};
      size_t get_correction_rank() const override { return this->coefficients.size(); }
      View<const double> get_correction_column(size_t k) const override { return view(this->columns[k].data(), this->columns[k].size()); }
      double get_correction_column_scaling(size_t k) const override { return this->coefficients[k]; }
      bool positive_definite{false};
      bool is_positive_definite() const override { return this->positive_definite; }
      void initialize_statistics(Statistics&) const override { }
      void notify_trial_iterate(Statistics&, const Iterate&, const Iterate&, Evaluations&, Evaluations&) override { }
      void compute_hessian_vector_product(View<const double>, View<const double> v, double, const Vector<double>&, View<double> result,
            Evaluations&) override {
         result = v;
         for (size_t k = 0; k < this->coefficients.size(); ++k) {
            double dot = 0.;
            for (size_t i = 0; i < v.size(); ++i) dot += this->columns[k][i] * v[i];
            for (size_t i = 0; i < v.size(); ++i) result[i] += this->coefficients[k] * this->columns[k][i] * dot;
         }
      }
   protected:
      void recompute_hessian_representation() override { }
   };

   class DiagonalSolver: public DirectSymmetricIndefiniteLinearSolver<double> {
   public:
      std::vector<double> diagonal{1., 1.};
      COOLinearSystem system{0};
      size_t number_solves{0};
      DiagonalSolver() { this->system.dimension = 2; this->system.rhs.resize(2); }
      void initialize_memory() override { }
      void do_symbolic_analysis() override { }
      void factorize(bool) override { }
      void solve(const double* rhs, double* solution, size_t nrhs) override {
         ++this->number_solves;
         for (size_t k = 0; k < nrhs * this->system.dimension; ++k) solution[k] = rhs[k] / this->diagonal[k % this->system.dimension];
      }
      Inertia get_inertia() const override {
         const size_t positive = static_cast<size_t>(std::count_if(this->diagonal.begin(), this->diagonal.end(), [](double d) { return d > 0.; }));
         const size_t negative = static_cast<size_t>(std::count_if(this->diagonal.begin(), this->diagonal.end(), [](double d) { return d < 0.; }));
         return {positive, negative, this->diagonal.size() - positive - negative};
      }
      size_t number_negative_eigenvalues() const override { return this->get_inertia().negative; }
      bool matrix_is_singular() const override { return 0 < this->get_inertia().zero; }
      size_t rank() const override { return this->diagonal.size() - this->get_inertia().zero; }
      LinearSystem& get_linear_system() override { return this->system; }
      COOLinearSystem& get_coo_linear_system() override { return this->system; }
   };

   class ProductLBFGS: public LBFGSHessian {
   public:
      ProductLBFGS(const Model& model, const Options& options, size_t rank, double diagonal = 1.): LBFGSHessian(model, 1., options) {
         this->delta = diagonal;
         this->number_entries_in_memory = rank;
         for (size_t j: Range(this->memory_size)) {
            for (size_t i: Range(model.number_variables)) {
               this->U.entry(i, j) = static_cast<double>(1 + i + j) / 3.;
               this->V.entry(i, j) = static_cast<double>(2 + 2 * i + j) / 5.;
            }
         }
      }
   };

   class ProductLSR1: public LSR1Hessian {
   public:
      ProductLSR1(const Model& model, const Options& options, size_t rank): LSR1Hessian(model, 1., options) {
         this->number_entries_in_memory = rank;
         for (size_t j: Range(this->memory_size)) {
            this->correction_scaling[j] = (j % 2 == 0) ? 2. : -3.;
            for (size_t i: Range(model.number_variables)) {
               this->U.entry(i, j) = static_cast<double>(1 + 2 * i + j) / 3.;
            }
         }
      }
   };

   class LowRankCorrectionTest: public testing::Test {
   protected:
      Options options{};
      DenseTestModel model{"quadratic", 2, 0, ProblemType::NONLINEAR,
         [](const Vector<double>& x) { return (x[0] * x[0] + x[1] * x[1]) / 2.; },
         [](const Vector<double>& x, Vector<double>& g) { g = x; },
         [](const Vector<double>&, Vector<double>&) { }, [](const Vector<double>&, double*) { },
         [](const Vector<double>&, double w, const Vector<double>&, double* h) { h[0] = w; h[1] = 0.; h[2] = w; },
         {-Inf, -Inf}, {Inf, Inf}, {}, {}, {1., 2.}};
      OptimizationProblem problem{model, 100.};
      NoInertiaCorrection regularization{};
      DiagonalSolver solver{};
      std::unique_ptr<SyntheticHessian> hessian{};
      std::unique_ptr<Subproblem> subproblem{};
      std::unique_ptr<WoodburyCorrection> correction{};
      void SetUp() override {
         DefaultOptions::load(this->options);
         this->hessian = std::make_unique<SyntheticHessian>(this->model, this->options);
         this->subproblem = std::make_unique<Subproblem>(this->problem, *this->hessian, this->regularization);
         this->correction = std::make_unique<WoodburyCorrection>(*this->hessian);
      }
      Inertia update() {
         this->correction->update(*this->subproblem, this->solver);
         return this->correction->get_inertia(this->solver.get_inertia());
      }
      Vector<double> solve(const std::vector<double>& b) {
         Vector<double> rhs(b.size()), x(b.size());
         for (size_t i = 0; i < b.size(); ++i) rhs[i] = b[i];
         this->correction->solve(this->solver, rhs, x);
         return x;
      }
   };
} // namespace

TEST_F(LowRankCorrectionTest, RankZeroPreservesBaseInertiaAndSolution) {
   EXPECT_TRUE(this->update() == Inertia(2, 0, 0));
   Vector<double> b{1., 2.};
   this->correction->solve(this->solver, b, b);
   EXPECT_DOUBLE_EQ(b[0], 1.);
   EXPECT_DOUBLE_EQ(b[1], 2.);
}

TEST_F(LowRankCorrectionTest, MatrixViewRefreshesCorrectionForChangedBaseFactors) {
   this->hessian->columns = {{2., 0.}};
   this->hessian->coefficients = {-1.};
   BlockAugmentedMatrix blocks{};
   EXPECT_TRUE(blocks.evaluate_inertia(*this->subproblem, this->solver) == Inertia(2, 0, 0));
   EXPECT_EQ(this->solver.number_solves, 0);
   blocks.low_rank_correction = this->correction.get();
   EXPECT_TRUE(blocks.evaluate_inertia(*this->subproblem, this->solver) == Inertia(1, 1, 0));
   this->solver.diagonal = {5., 1.};
   EXPECT_TRUE(blocks.evaluate_inertia(*this->subproblem, this->solver) == Inertia(2, 0, 0));
   EXPECT_EQ(this->solver.number_solves, 2);
   Vector<double> b{1., 2.};
   this->correction->solve(this->solver, b, b);
   EXPECT_NEAR(b[0], 1., 1e-14);
   EXPECT_DOUBLE_EQ(b[1], 2.);
}

TEST_F(LowRankCorrectionTest, MatrixViewDoesNotSolveWithSingularBaseFactors) {
   this->solver.diagonal = {0., 1.};
   this->hessian->columns = {{1., 0.}};
   this->hessian->coefficients = {1.};
   BlockAugmentedMatrix blocks{};
   blocks.low_rank_correction = this->correction.get();
   EXPECT_TRUE(blocks.evaluate_inertia(*this->subproblem, this->solver) == Inertia(1, 0, 1));
   EXPECT_EQ(this->solver.number_solves, 0);
}

TEST_F(LowRankCorrectionTest, MatrixViewInvalidatesCorrectionWhenBaseBecomesSingular) {
   this->hessian->columns = {{1., 1.}};
   this->hessian->coefficients = {2.};
   BlockAugmentedMatrix blocks{};
   blocks.low_rank_correction = this->correction.get();
   EXPECT_EQ(blocks.evaluate_inertia(*this->subproblem, this->solver), Inertia(2, 0, 0));
   this->solver.diagonal = {0., 3.};
   EXPECT_EQ(blocks.evaluate_inertia(*this->subproblem, this->solver), Inertia(1, 0, 1));
   EXPECT_EQ(this->solver.number_solves, 1);
   EXPECT_THROW((void) this->solve({4., 5.}), std::runtime_error);
   this->solver.diagonal = {1., 3.};
   EXPECT_EQ(blocks.evaluate_inertia(*this->subproblem, this->solver), Inertia(2, 0, 0));
   const Vector<double> x = this->solve({4., 5.});
   EXPECT_NEAR(x[0], 10./11., 1e-14);
   EXPECT_NEAR(x[1], 7./11., 1e-14);
}

TEST_F(LowRankCorrectionTest, NegativeRankOneTermChangesInertia) {
   this->hessian->columns = {{2., 0.}};
   this->hessian->coefficients = {-1.};
   EXPECT_TRUE(this->update() == Inertia(1, 1, 0));
   Vector<double> b{1., 2.};
   this->correction->solve(this->solver, b, b);
   EXPECT_NEAR(b[0], -1. / 3., 1e-14);
   EXPECT_DOUBLE_EQ(b[1], 2.);
   this->hessian->coefficients = {1.};
   EXPECT_TRUE(this->update() == Inertia(2, 0, 0));
}

TEST_F(LowRankCorrectionTest, PositiveRankOneTermCanRemoveNegativeBaseCurvature) {
   this->solver.diagonal = {1., -1.};
   this->hessian->columns = {{0., 2.}};
   this->hessian->coefficients = {1.};
   EXPECT_TRUE(this->update() == Inertia(2, 0, 0));
}

TEST_F(LowRankCorrectionTest, SingularCorrectionIsReportedToRegularization) {
   this->hessian->columns = {{1., 0.}};
   this->hessian->coefficients = {-1.};
   EXPECT_TRUE(this->update() == Inertia(1, 0, 1));
   Vector<double> b{1., 2.};
   EXPECT_THROW(this->correction->solve(this->solver, b, b), std::runtime_error);
}

TEST_F(LowRankCorrectionTest, TwoByTwoPivotHasCorrectInertiaAndSolve) {
   this->hessian->columns = {{1., 0.}, {1., 1.}};
   this->hessian->coefficients = {-1., -0.5};
   // T = [[0, 1], [1, 0]], K = [[-0.5, -0.5], [-0.5, 0.5]].
   EXPECT_TRUE(this->update() == Inertia(1, 1, 0));
   Vector<double> b{1., 2.};
   this->correction->solve(this->solver, b, b);
   EXPECT_NEAR(-0.5 * b[0] - 0.5 * b[1], 1., 1e-14);
   EXPECT_NEAR(-0.5 * b[0] + 0.5 * b[1], 2., 1e-14);
}

TEST_F(LowRankCorrectionTest, TwoByTwoPivotPreservesInertiaWithWidelySeparatedScales) {
   const double large = std::ldexp(1., 500);
   const double small = std::ldexp(1., -500);
   this->hessian->columns = {{small, 0.}, {large, large}, {0., 2. * large}};
   this->hessian->coefficients = {-large * large, -small * small, 1.};
   // T starts with the 2-by-2 pivot [[0, 1], [1, 2^1000]]; its eigenvalues have opposite signs.
   // The full matrix is [[-1, -1], [-1, 2^1002]].
   EXPECT_EQ(this->update(), Inertia(1, 1, 0));
}

TEST_F(LowRankCorrectionTest, InvalidCoefficientsAreRejected) {
   this->hessian->columns = {{1., 0.}};
   for (double value: {0., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
      this->hessian->coefficients = {value};
      EXPECT_THROW(this->update(), std::runtime_error);
   }
}

TEST_F(LowRankCorrectionTest, SingularFullMatrixTriggersRegularization) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "requires a direct linear solver";
   }
   this->hessian->columns = {{1., 0.}};
   this->hessian->coefficients = {-1.};
   PrimalDualInertiaCorrection regularization(this->options);
   Subproblem subproblem(this->problem, *this->hessian, regularization);
   Statistics statistics;
   regularization.initialize_statistics(statistics);
   EQPSolver<WoodburyCorrection> solver(this->options, WoodburyCorrection(*this->hessian));
   solver.initialize_memory(subproblem);
   solver.initialize_statistics(statistics);
   Iterate iterate(2, 0);
   this->model.initial_primal_point(iterate.primals);
   Evaluations evaluations(this->model);
   const Direction& direction = solver.solve(statistics, subproblem, iterate, Inf, Vector<double>(2), evaluations, {});
   ASSERT_EQ(direction.status, SubproblemStatus::OPTIMAL);
   const double shift = regularization.get_primal_regularization_factor();
   ASSERT_GT(shift, 0.);
   EXPECT_NEAR(shift * direction.primals[0], -1., 1e-10);
   EXPECT_NEAR((1. + shift) * direction.primals[1], -2., 1e-12);
}

TEST_F(LowRankCorrectionTest, RefinementReducesErrorOfIllConditionedFullMatrix) {
   if (SymmetricIndefiniteLinearSolverFactory::available_solvers().empty()) {
      GTEST_SKIP() << "requires a direct linear solver";
   }
   this->hessian->columns = {{1e5, 0.}};
   this->hessian->coefficients = {1.};
   long double errors[2]{};
   size_t index = 0;
   for (const int max_steps: {0, 10}) {
      Options options = this->options;
      options.set_integer("iterative_refinement_min_steps", 1);
      options.set_integer("iterative_refinement_max_steps", max_steps);
      EQPSolver<WoodburyCorrection> solver(options, WoodburyCorrection(*this->hessian));
      Statistics statistics;
      solver.initialize_statistics(statistics);
      solver.initialize_memory(*this->subproblem);
      Iterate iterate(2, 0);
      this->model.initial_primal_point(iterate.primals);
      Evaluations evaluations(this->model);
      const Direction& direction = solver.solve(statistics, *this->subproblem, iterate, Inf, Vector<double>(2), evaluations, {});
      ASSERT_EQ(direction.status, SubproblemStatus::OPTIMAL);
      // Independent residual for diag(1 + 1e10, 1) dx = -(1, 2), evaluated in extended precision.
      errors[index++] = std::abs((1.L + 1e10L) * direction.primals[0] + 1.L);
      EXPECT_NEAR(direction.primals[1], -2., 1e-14);
      if (max_steps == 0) {
         EXPECT_EQ(solver.get_number_refinement_steps(), 0);
         EXPECT_TRUE(std::isnan(solver.get_residual_ratio()));
      }
      else {
         EXPECT_GE(solver.get_number_refinement_steps(), 1);
         EXPECT_LE(solver.get_residual_ratio(), 1e-10);
      }
   }
   EXPECT_GT(errors[0], 1e-9L);
   EXPECT_LT(errors[1], errors[0] * 1e-3L);
   EXPECT_LT(errors[1], 1e-12L);
}

TEST_F(LowRankCorrectionTest, ResidualProductAddsOnlyLowRankPrimalContribution) {
   this->hessian->columns = {{1., 0.}, {1., 1.}};
   this->hessian->coefficients = {-1., -0.5};
   this->update();
   const Vector<double> vector{2., 3., 5., 7.};
   Vector<double> product{11., 13., 17., 19.};
   this->correction->add_matrix_vector_product(vector.view(), product.view());
   EXPECT_DOUBLE_EQ(product[0], 6.5);
   EXPECT_DOUBLE_EQ(product[1], 10.5);
   EXPECT_DOUBLE_EQ(product[2], 17.);
   EXPECT_DOUBLE_EQ(product[3], 19.);
   Vector<double> rhs{1., 2.};
   this->correction->solve(this->solver, rhs, rhs);
   EXPECT_NEAR(rhs[0], -3., 1e-14);
   EXPECT_NEAR(rhs[1], 1., 1e-14);
}

TEST_F(LowRankCorrectionTest, CorrectionProductDoesNotSubtractTheDiagonalFromAFullProduct) {
   ProductLBFGS hessian(this->model, this->options, 1, 1e18);
   const Vector<double> vector{1., -1.};
   Vector<double> product(2, 0.);
   Vector<double> coefficients(2);
   hessian.add_correction_matrix_vector_product(vector.view(), product.view(), coefficients.view());
   EXPECT_NEAR(product[0], -11. / 225., 1e-14);
   EXPECT_NEAR(product[1], -22. / 225., 1e-14);
}

TEST_F(LowRankCorrectionTest, CorrectionProductSupportsOverlappingInputAndOutput) {
   this->hessian->columns = {{1., 0.}, {1., 1.}};
   this->hessian->coefficients = {-1., -0.5};
   this->update();
   Vector<double> vector{2., 3., 5., 7.};
   this->correction->add_matrix_vector_product(vector.view(), vector.view());
   EXPECT_DOUBLE_EQ(vector[0], -2.5);
   EXPECT_DOUBLE_EQ(vector[1], 0.5);
   EXPECT_DOUBLE_EQ(vector[2], 5.);
   EXPECT_DOUBLE_EQ(vector[3], 7.);
}

TEST_F(LowRankCorrectionTest, DenseCorrectionProductsMatchIndependentRankOneSum) {
   for (size_t rank: {0, 1, 3, 6}) {
      ProductLBFGS bfgs(this->model, this->options, rank);
      ProductLSR1 sr1(this->model, this->options, rank);
      for (DirectQuasiNewtonHessian* hessian: {static_cast<DirectQuasiNewtonHessian*>(&bfgs),
            static_cast<DirectQuasiNewtonHessian*>(&sr1)}) {
         const Vector<double> vector{2., -3., 5., 7.};
         Vector<double> product{11., 13., 17., 19.};
         Vector<double> coefficients(2 * 6, std::numeric_limits<double>::quiet_NaN());
         long double correction[2]{};
         for (size_t j: Range(hessian->get_correction_rank())) {
            const auto column = hessian->get_correction_column(j);
            const long double coefficient = hessian->get_correction_column_scaling(j) *
               (static_cast<long double>(column[0]) * vector[0] + static_cast<long double>(column[1]) * vector[1]);
            for (size_t i: Range(2)) correction[i] += coefficient * column[i];
         }
         hessian->add_correction_matrix_vector_product(vector.view(), product.view(), coefficients.view());
         for (size_t i: Range(2)) EXPECT_NEAR(product[i], static_cast<double>(11.L + 2.L * i + correction[i]), 1e-12);
         EXPECT_DOUBLE_EQ(product[2], 17.);
         EXPECT_DOUBLE_EQ(product[3], 19.);

         Vector<double> overlapping = vector;
         hessian->add_correction_matrix_vector_product(overlapping.view(), overlapping.view(), coefficients.view());
         for (size_t i: Range(2)) EXPECT_NEAR(overlapping[i], static_cast<double>(vector[i] + correction[i]), 1e-12);
         EXPECT_DOUBLE_EQ(overlapping[2], 5.);
         EXPECT_DOUBLE_EQ(overlapping[3], 7.);

         hessian->compute_hessian_vector_product({}, vector.view(), 1., Vector<double>(0), product.view());
         for (size_t i: Range(2)) EXPECT_NEAR(product[i], static_cast<double>(vector[i] + correction[i]), 1e-12);
         EXPECT_THROW(hessian->compute_hessian_vector_product({}, vector.view(), 2., Vector<double>(0), product.view()),
            std::runtime_error);
      }
   }
}

TEST_F(LowRankCorrectionTest, CompensatedSparseProductRetainsProductErrorThroughRightHandSideSubtraction) {
   COOLinearSystem system(0);
   system.dimension = 2;
   system.number_nonzeros = 2;
   system.matrix_row_indices = {0, 1};
   system.matrix_column_indices = {0, 0};
   system.matrix_values = Vector<double>{1e12, -1e12};
   const Vector<double> vector{1. + 5. * std::numeric_limits<double>::epsilon(), 1.};
   Vector<double> product(2), compensation(2);
   constexpr double rhs = 0.0010986328125;
   system.compute_matrix_vector_product(vector.data(), product.data());
   EXPECT_DOUBLE_EQ(product[0] - rhs, 0.);
   system.compute_matrix_vector_product(vector.data(), product.data(), 0, 0, compensation.view());
   compensated_add(product[0], compensation[0], -rhs);
   const double reference = 5e12 * std::numeric_limits<double>::epsilon() - rhs;
   EXPECT_NEAR(product[0] + compensation[0], reference, 1e-20);
   EXPECT_GT(reference, 1e-5);
}

TEST_F(LowRankCorrectionTest, CompensatedLowRankProductKeepsProjectionLowPartAndRankCancellation) {
   this->hessian->columns = {{1e12, -1e12}};
   this->hessian->coefficients = {1.};
   this->update();
   const Vector<double> vector{1. + 5. * std::numeric_limits<double>::epsilon(), 1.};
   Vector<double> product{-1098632812.5, 1098632812.5};
   Vector<double> compensation(2, 0.);
   this->correction->add_matrix_vector_product(vector.view(), product.view(), compensation.view());
   const double reference = 1e12 * (5e12 * std::numeric_limits<double>::epsilon() - 0.0010986328125);
   EXPECT_NEAR(product[0] + compensation[0], reference, 1e-8);
   EXPECT_NEAR(product[1] + compensation[1], -reference, 1e-8);

   this->hessian->columns = {{1., 0.}, {1., 0.}, {1., 0.}};
   this->hessian->coefficients = {1e16, 1., -1e16};
   this->update();
   product.fill(0.);
   compensation.fill(0.);
   const Vector<double> ones{1., 1.};
   this->correction->add_matrix_vector_product(ones.view(), product.view(), compensation.view());
   EXPECT_DOUBLE_EQ(product[0] + compensation[0], 1.);
   EXPECT_DOUBLE_EQ(product[1] + compensation[1], 0.);
}

// (diag(1, 3) + 2 (1 1)ᵀ(1 1)) x = (4, 5) -> [[3, 2], [2, 5]] x = (4, 5) -> x = (10/11, 7/11)
TEST_F(LowRankCorrectionTest, WoodburySolveMatchesFullMatrix) {
   this->hessian->columns = {{1., 1.}};
   this->hessian->coefficients = {2.};
   this->solver.diagonal = {1., 3.};
   this->update();
   const Vector<double> x = this->solve({4., 5.});
   EXPECT_NEAR(x[0], 10./11., 1e-14);
   EXPECT_NEAR(x[1], 7./11., 1e-14);
}

// the factorization of A became singular (update() not called): the correction of the previous factorization must not
// be used
TEST_F(LowRankCorrectionTest, SingularFactorizationInvalidatesCorrection) {
   this->hessian->columns = {{1., 1.}};
   this->hessian->coefficients = {2.};
   this->solver.diagonal = {1., 3.};
   this->update();
   (void) this->solve({4., 5.});
   this->solver.diagonal = {0., 3.};
   this->correction->invalidate();
   EXPECT_THROW((void) this->solve({4., 5.}), std::runtime_error);
}

// the factorization of A was overwritten (least-squares multiplier system), the correction must not be used
TEST_F(LowRankCorrectionTest, OverwrittenFactorizationInvalidatesCorrection) {
   this->hessian->columns = {{1., 1.}};
   this->hessian->coefficients = {2.};
   this->update();
   this->correction->invalidate();
   EXPECT_THROW((void) this->solve({4., 5.}), std::runtime_error);
}

// the limited memory was reset (rank 0): the full matrix is A, even after an invalidation
TEST_F(LowRankCorrectionTest, RankZeroAfterInvalidationIsPlainSolve) {
   this->hessian->columns = {{1., 1.}};
   this->hessian->coefficients = {2.};
   this->update();
   this->hessian->columns.clear();
   this->hessian->coefficients.clear();
   this->solver.diagonal = {2., 4.};
   this->correction->invalidate();
   const Vector<double> x = this->solve({4., 5.});
   EXPECT_DOUBLE_EQ(x[0], 2.);
   EXPECT_DOUBLE_EQ(x[1], 1.25);
}
