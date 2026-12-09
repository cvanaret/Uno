// Copyright (c) 2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_HIGHSSOLVER_H
#define UNO_HIGHSSOLVER_H

#include <memory>
#include <Highs.h>
#include "../QPSolver.hpp"

namespace uno {
   // forward declarations
   class HiGHSQuadraticProgram;
   class Options;
   class QuadraticProgram;

   class HiGHSSolver : public QPSolver {
   public:
      explicit HiGHSSolver(const Options& options);
      ~HiGHSSolver() override;

      void initialize_memory(const Subproblem& subproblem) override;
      // HiGHS needs the explicit Hessian matrix
      [[nodiscard]] bool requires_hessian_matrix(const Subproblem& /*subproblem*/) const override { return true; }

      [[nodiscard]] QuadraticProgram& get_quadratic_program() override;

      void solve(Statistics& statistics, const Vector<double>& initial_point, Direction& direction,
         const WarmstartInformation& warmstart_information) override;

      [[nodiscard]] SolverWorkspace& get_workspace() override;

   protected:
      // HiGHS-native quadratic program (built by IQPSolver before each solve)
      std::unique_ptr<HiGHSQuadraticProgram> quadratic_program{};
      Highs highs_solver;
      // auxiliary LP solver that computes a feasible starting point (and basis) for the active-set QP solver
      Highs phase1_solver;
      HighsLp phase1_lp;

      const bool print_subproblem;
      // warm start the simplex method on the LP subproblems with the previous basis (option HiGHS_warm_start). The phase-1
      // LP of the QP subproblems is always warm started
      const bool warm_start;
      HighsBasis previous_basis{};
      HighsBasis previous_phase1_basis{};
      size_t previous_number_variables{0};
      size_t previous_number_constraints{0};

      void solve_subproblem(Direction& direction);
      void hot_start_qp_solver();
      void set_previous_basis(Highs& solver, const HighsBasis& basis) const;
      [[nodiscard]] HighsInt compute_objective_scale() const;
   };
} // namespace

#endif // UNO_HIGHSSOLVER_H
