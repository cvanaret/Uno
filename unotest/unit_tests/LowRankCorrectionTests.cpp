// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Unit tests of the Woodbury correction of the augmented matrix with a low-rank Hessian approximation

#include <algorithm>
#include <cmath>
#include <limits>
#include <gtest/gtest.h>
#include "../DenseTestModel.hpp"
#include "ingredients/hessian_models/quasi_newton/direct/DirectQuasiNewtonHessian.hpp"
#include "ingredients/inertia_correction_strategies/NoInertiaCorrection.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "tools/Statistics.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "ingredients/subproblem_solvers/COOLinearSystem.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/LowRankCorrection.hpp"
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
      void update() {
         this->correction->update(*this->subproblem, this->solver);
      }
      Vector<double> solve(const std::vector<double>& b) {
         Vector<double> rhs(b.size()), x(b.size());
         for (size_t i = 0; i < b.size(); ++i) rhs[i] = b[i];
         this->correction->solve(this->solver, rhs, x);
         return x;
      }
   };
} // namespace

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
