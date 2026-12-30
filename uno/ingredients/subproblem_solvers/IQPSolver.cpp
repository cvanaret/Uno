// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "IQPSolver.hpp"
#include <stdexcept>
#include "LPSolver.hpp"
#include "QuadraticProgram.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "optimization/Direction.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "linear_algebra/Vector.hpp"
#include "tools/Logger.hpp"

namespace uno {
   IQPSolver::IQPSolver(std::unique_ptr<LPSolver> qp_solver):
      SubproblemSolver(), qp_solver(std::move(qp_solver)) {
   }

   IQPSolver::~IQPSolver() = default;

   void IQPSolver::initialize_memory(const Subproblem& subproblem) {
      this->direction = Direction(subproblem.number_variables, subproblem.number_constraints);
      this->qp_solver->initialize_memory(subproblem);
   }

   void IQPSolver::compute_least_squares_multipliers(const Subproblem& /*subproblem*/, Iterate& /*iterate*/,
         Evaluations& /*evaluations*/, double /*multipliers_threshold*/) {
      DEBUG << "The IQP solver does not compute least-squares multipliers, keeping existing multipliers\n";
   }

   const Direction& IQPSolver::solve(Statistics& statistics, const Subproblem& subproblem, const Iterate& current_iterate,
         double trust_region_radius, const Vector<double>& initial_point, Evaluations& current_evaluations,
         const WarmstartInformation& warmstart_information) {
      this->direction.reset();
      // build the QuadraticProgram from the Subproblem at the current iterate
      QuadraticProgram& quadratic_program = this->qp_solver->get_quadratic_program();
      quadratic_program.fill(statistics, subproblem, current_iterate, trust_region_radius, current_evaluations, warmstart_information);

      // solve the QP
      this->qp_solver->solve(statistics, initial_point, this->direction, warmstart_information);
      // a solution with non-finite components (e.g. after a breakdown of the QP solver) cannot be used
      if (this->direction.status != SubproblemStatus::ERROR && !this->direction.is_finite()) {
         DEBUG << "The subproblem solution has non-finite components\n";
         this->direction.status = SubproblemStatus::ERROR;
      }

      // compute the dual direction
      compute_dual_direction(subproblem, current_iterate, this->direction.multipliers);
      direction.norm = norm_inf(view(direction.primals, 0, subproblem.problem.get_number_original_variables()));
      return this->direction;
   }

   bool IQPSolver::requires_hessian_matrix(const Subproblem& subproblem) const {
      return subproblem.has_curvature() && this->qp_solver->requires_hessian_matrix(subproblem);
   }

   bool IQPSolver::has_second_order_corrections() const {
      return this->qp_solver->supports_second_order_corrections();
   }

   // second-order correction (Fletcher & Leyffer): the subproblem is solved again with the linearized constraints
   // l <= c(x) + J(x) d' + s <= u, where s = c(x + d) - c(x) - J(x) d is the curvature of the constraints along the rejected
   // step d. This corrects the Maratos effect (the full SQP step increases the infeasibility near a solution)
   void IQPSolver::initialize_second_order_corrections(const Subproblem& subproblem, const Iterate& current_iterate,
         const Iterate& trial_iterate, Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      const size_t number_constraints = subproblem.number_constraints;
      this->constraints_shift_SOC.resize(number_constraints);
      this->constraints_buffer_SOC.resize(number_constraints);
      this->current_constraints_SOC.resize(number_constraints);
      if (this->direction_SOC.primals.size() != subproblem.number_variables) {
         this->direction_SOC = Direction(subproblem.number_variables, number_constraints);
      }
      // s = c(x + d) - c(x) - J(x) d
      subproblem.problem.evaluate_constraints(trial_iterate, this->constraints_shift_SOC.view(), trial_evaluations);
      subproblem.problem.evaluate_constraints(current_iterate, this->current_constraints_SOC.view(), current_evaluations);
      this->current_evaluations_SOC = &current_evaluations;
      this->subtract_linearized_constraints(subproblem, this->direction.primals);
   }

   const Direction& IQPSolver::compute_second_order_correction(Statistics& statistics, const Subproblem& subproblem,
         const Iterate& current_iterate) {
      this->direction_SOC.reset();
      QuadraticProgram& quadratic_program = this->qp_solver->get_quadratic_program();
      quadratic_program.shift_constraint_bounds(this->constraints_shift_SOC);
      // only the constraint bounds changed (same iterate, Jacobian, Hessian and trust region)
      WarmstartInformation warmstart_information{};
      warmstart_information.no_changes();
      warmstart_information.constraint_bounds_changed = true;
      try {
         // start from the rejected step
         this->qp_solver->solve(statistics, this->direction.primals, this->direction_SOC, warmstart_information);
      }
      catch (...) {
         quadratic_program.restore_constraint_bounds();
         throw;
      }
      // the next subproblems (e.g. with a smaller radius) use the original constraint bounds
      quadratic_program.restore_constraint_bounds();
      if (this->direction_SOC.status != SubproblemStatus::ERROR && !this->direction_SOC.is_finite()) {
         this->direction_SOC.status = SubproblemStatus::ERROR;
      }
      compute_dual_direction(subproblem, current_iterate, this->direction_SOC.multipliers);
      this->direction_SOC.norm = norm_inf(view(this->direction_SOC.primals, 0,
         subproblem.problem.get_number_original_variables()));
      return this->direction_SOC;
   }

   void IQPSolver::update_second_order_corrections(const Subproblem& subproblem, const Iterate& trial_iterate,
         Evaluations& trial_evaluations) {
      // s = c(x + d_soc) - c(x) - J(x) d_soc: curvature of the constraints along the last (rejected) correction.
      // IPOPT's recursion c_soc <- alpha c_soc + c(x + d_soc) cannot be used here: it relies on J(x) d = -c(x), which does not
      // hold for the linearized constraints l <= c(x) + J(x) d <= u (nonzero or inactive bounds, trust region)
      if (this->current_evaluations_SOC == nullptr) {
         throw std::runtime_error("IQPSolver::update_second_order_corrections: the SOCs were not initialized");
      }
      subproblem.problem.evaluate_constraints(trial_iterate, this->constraints_shift_SOC.view(), trial_evaluations);
      this->subtract_linearized_constraints(subproblem, this->direction_SOC.primals);
   }

   const SolverWorkspace& IQPSolver::get_workspace() const {
      return this->qp_solver->get_workspace();
   }

   // protected member functions

   // s <- s - c(x) - J(x) d
   void IQPSolver::subtract_linearized_constraints(const Subproblem& subproblem, const Vector<double>& step) {
      this->constraints_shift_SOC -= this->current_constraints_SOC;
      this->constraints_buffer_SOC.fill(0.);
      subproblem.problem.add_jacobian_vector_product(view(step, 0, subproblem.number_variables),
         this->constraints_buffer_SOC.view(), *this->current_evaluations_SOC);
      this->constraints_shift_SOC -= this->constraints_buffer_SOC;
   }

   // because of the way we form LPs/QPs, we get the new *multipliers* back from the solver. To get the dual
   // displacements/direction, we need to subtract the current multipliers
   void IQPSolver::compute_dual_direction(const Subproblem& subproblem, const Iterate& current_iterate, Multipliers& direction_multipliers) {
      view(direction_multipliers.constraints, 0, subproblem.number_constraints) -=
         view(current_iterate.multipliers.constraints, 0, subproblem.number_constraints);
      view(direction_multipliers.lower_bounds, 0, subproblem.number_variables) -=
         view(current_iterate.multipliers.lower_bounds, 0, subproblem.number_variables);
      view(direction_multipliers.upper_bounds, 0, subproblem.number_variables) -=
         view(current_iterate.multipliers.upper_bounds, 0, subproblem.number_variables);
   }
} // namespace
