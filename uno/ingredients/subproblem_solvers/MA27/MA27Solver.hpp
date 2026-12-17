// Copyright (c) 2024 Manuel Schaich
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_MA27SOLVER_H
#define UNO_MA27SOLVER_H

#include <array>
#include <vector>
#include "../DirectSymmetricIndefiniteLinearSolver.hpp"
#include "../COOLinearSystem.hpp"
#include "../PivotingToleranceSchedule.hpp"
#include "linear_algebra/Indexing.hpp"
#ifdef HSL_RUNTIME_LOADING
#include "ingredients/subproblem_solvers/HSL/HSLLoader.hpp"
#endif

namespace uno {
   // forward declaration
   template <typename ElementType>
   class Vector;

   // settings taken from IPOPT
   struct MA27Settings {
      static constexpr double pivoting_threshold = 1e-8;
      static constexpr double max_pivoting_threshold = 1e-4; // https://coin-or.github.io/Ipopt/OPTIONS.html#OPT_ma27_pivtolmax
      static constexpr double pivoting_threshold_increase_exponent = 0.75;
      static constexpr int liw_init_factor = 5;
      static constexpr int la_init_factor = 5;

      // workspace sizes, clamped to the largest size MA27 (32-bit integers) can address
      // initial size: required_size (computed by the analysis) with a safety factor
      [[nodiscard]] static int initial_workspace_size(int required_size, int safety_factor);
      // size_estimate (a size that may suffice) + 50%, and at least current_size + 1
      [[nodiscard]] static int larger_workspace_size(size_t current_size, int size_estimate);
   };

   struct MA27Workspace {
      int n{};                         // dimension of current factorisation (maximal value here is <= max_dimension)
      int nnz{};                     // number of nonzeros of current factorisation
      std::array<int, 30> icntl{};      // integer array of length 30; integer control values
      std::array<double, 5> cntl{};     // double array of length 5; double control values

      int liw{};
      std::vector<int> iw{};           // integer workspace of length liw
      std::vector<int> ikeep{};        // integer array of 3*n; pivot sequence
      std::vector<int> iw1{};          // integer workspace array of length n
      int nsteps{};                    // integer, to be set by ma27
      int iflag{};                     // integer; 0 if pivot order chosen automatically; 1 if the pivot order set by ikeep
      std::array<int, 20> info{};       // integer array of length 20
      double ops{};                    // double, operations count

      int la{};
      std::vector<double> factor{};    // data array of length la;
      int maxfrt{};                    // integer, to be set by ma27
      std::vector<double> w{};         // double workspace
      const size_t number_factorization_attempts{5};
   };

   class MA27Solver: public DirectSymmetricIndefiniteLinearSolver<double> {
   public:
      MA27Solver();
      ~MA27Solver() override = default;

      void initialize_memory() override;

      void do_symbolic_analysis() override;

      [[nodiscard]] Inertia get_inertia() const override;
      [[nodiscard]] size_t number_negative_eigenvalues() const override;
      // [[nodiscard]] bool matrix_is_positive_definite() const override;
      [[nodiscard]] bool matrix_is_singular() const override;
      [[nodiscard]] size_t rank() const override;
      [[nodiscard]] bool increase_pivoting_tolerance() override;

      [[nodiscard]] LinearSystem& get_linear_system() override;
      [[nodiscard]] COOLinearSystem& get_coo_linear_system() override;

   private:
#ifdef HSL_RUNTIME_LOADING
      // the HSL library is not replaced while this solver is alive (constructed before the symbols are checked)
      HSLLibraryUse hsl_library_use{};
#endif
      void factorize(bool is_matrix_positive_definite) override;
      void solve(const double* rhs, double* solution, size_t number_of_rhs) override;

      MA27Workspace workspace{};
      COOLinearSystem linear_system{Indexing::Fortran_indexing};
      PivotingToleranceSchedule pivoting_tolerance_schedule{MA27Settings::max_pivoting_threshold, MA27Settings::pivoting_threshold_increase_exponent};

      bool analysis_performed{false};
      bool factorization_performed{false};

      void check_factorization_status() const;

      [[nodiscard]] int& MA27_ICNTL(size_t index);
      [[nodiscard]] double& MA27_CNTL(size_t index);
      [[nodiscard]] int MA27_INFO(size_t index) const;
   };
} // namespace

#endif // UNO_MA27SOLVER_H
