// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_IQPSOLVER_H
#define UNO_IQPSOLVER_H

#include <memory>
#include "SubproblemSolver.hpp"
#include "optimization/Direction.hpp"
#include "linear_algebra/Vector.hpp"

namespace uno {
   // forward declarations
   class LPSolver;

   // Inequality-constrained QP subproblem solver.
   //
   // IQPSolver is the inequality analogue of EQPSolver: it is the SubproblemSolver that takes a
   // Subproblem, builds a QuadraticProgram from it, and delegates the numerical solve to a backend
   // (BQPD/HiGHS) that knows only the QuadraticProgram. This mirrors EQPSolver delegating to a
   // DirectSymmetricIndefiniteLinearSolver that knows only a LinearSystem. The backend is held as an
   // LPSolver so that both curvature-free (LP) and quadratic (QP) subproblems can be wrapped; the
   // factory hands IQPSolver an LPSolver or a QPSolver as appropriate.
   class IQPSolver : public SubproblemSolver {
   public:
      explicit IQPSolver(std::unique_ptr<LPSolver> qp_solver);
      ~IQPSolver() override;

      void initialize_memory(const Subproblem& subproblem) override;
      [[nodiscard]] bool requires_hessian_matrix(const Subproblem& subproblem) const override;
      void compute_least_squares_multipliers(const Subproblem& subproblem, Iterate& iterate, Evaluations& evaluations,
         double multipliers_threshold) override;

      [[nodiscard]] const Direction& solve(Statistics& statistics, const Subproblem& subproblem, const Iterate& current_iterate,
         double trust_region_radius, const Vector<double>& initial_point, Evaluations& current_evaluations,
         const WarmstartInformation& warmstart_information) override;

      [[nodiscard]] bool has_second_order_corrections() const override;
      void initialize_second_order_corrections(const Subproblem& subproblem, const Iterate& current_iterate,
         const Iterate& trial_iterate, Evaluations& current_evaluations, Evaluations& trial_evaluations) override;
      const Direction& compute_second_order_correction(Statistics& statistics, const Subproblem& subproblem,
         const Iterate& current_iterate) override;
      void update_second_order_corrections(const Subproblem& subproblem, const Iterate& trial_iterate,
         Evaluations& trial_evaluations) override;

      [[nodiscard]] const SolverWorkspace& get_workspace() const override;

   private:
      Direction direction;
      std::unique_ptr<LPSolver> qp_solver;
      // second-order corrections: shift s = c(x + d) - c(x) - J(x) d of the linearized constraints, where d is the last
      // rejected step (the original step, then the successive corrections)
      Direction direction_SOC{};
      Vector<double> constraints_shift_SOC{}, constraints_buffer_SOC{};
      // c(x) and the evaluations at x (Jacobian J(x)), set by initialize_second_order_corrections(). The evaluations are
      // owned by the caller and outlive the SOC loop (initialize, then compute/update pairs at the same current iterate)
      Vector<double> current_constraints_SOC{};
      const Evaluations* current_evaluations_SOC{nullptr};

      // s <- s - c(x) - J(x) d
      void subtract_linearized_constraints(const Subproblem& subproblem, const Vector<double>& step);

      static void compute_dual_direction(const Subproblem& subproblem, const Iterate& current_iterate, Multipliers& direction_multipliers);
   };
} // namespace

#endif // UNO_IQPSOLVER_H
