// Copyright (c) 2024-2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include "HiGHSSolver.hpp"
#include "HiGHSQuadraticProgram.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "optimization/Direction.hpp"
#include "options/Options.hpp"
#include "tools/Infinity.hpp"
#include "tools/Logger.hpp"

namespace uno {
   namespace {
      // a rejected option (e.g. renamed in a later HiGHS release, or out of HiGHS's bounds) must not go unnoticed
      template <typename Value>
      void set_highs_option(Highs& highs_solver, const std::string& option_name, const Value& value) {
         if (highs_solver.setOptionValue(option_name, value) != HighsStatus::kOk) {
            throw std::runtime_error("HiGHS rejected the value of its option " + option_name);
         }
      }
   } // namespace

   HiGHSSolver::HiGHSSolver(const Options& options):
         QPSolver(), print_subproblem(options.get_bool("print_subproblem")),
         // (the solver may be built from partial options, e.g. in the tests)
         warm_start(options.get_bool_optional("HiGHS_warm_start").value_or(false)) {
      INFO << "Running HiGHS v" << highsVersion() << '\n';
      set_highs_option(this->highs_solver, "output_flag", false);
      // with HiGHS's default feasibility tolerances (1e-7), the subproblem steps may violate the linearized
      // constraints and the multipliers may vanish within these tolerances: near a solution, the outer iterations
      // stall with a stationarity residual well above Uno's tolerances (e.g. 5e-6 for SLP on a disk)
      const double feasibility_tolerance = options.get_double("HiGHS_feasibility_tolerance");
      // HiGHS's range check accepts NaN (comparisons with NaN are false)
      if (!std::isfinite(feasibility_tolerance) || feasibility_tolerance < 1e-10) {
         throw std::runtime_error("The option HiGHS_feasibility_tolerance must be finite and at least 1e-10");
      }
      set_highs_option(this->highs_solver, "primal_feasibility_tolerance", feasibility_tolerance);
      set_highs_option(this->highs_solver, "dual_feasibility_tolerance", feasibility_tolerance);
      // the phase-1 LP solver (hot start of the QP solver) uses the same tolerances: HiGHS checks the feasibility of
      // the hot-start point against its dual feasibility tolerance and cold starts if the point is not feasible
      set_highs_option(this->phase1_solver, "output_flag", false);
      set_highs_option(this->phase1_solver, "primal_feasibility_tolerance", feasibility_tolerance);
      set_highs_option(this->phase1_solver, "dual_feasibility_tolerance", feasibility_tolerance);
      // construct an empty HiGHS-native quadratic program so that get_quadratic_program() can be used to
      // build it directly from data (no Subproblem); the full solver instead calls initialize_memory(subproblem)
      this->quadratic_program = std::make_unique<HiGHSQuadraticProgram>();
   }

   HiGHSSolver::~HiGHSSolver() = default;

   void HiGHSSolver::initialize_memory(const Subproblem& subproblem) {
      this->quadratic_program->initialize_memory(subproblem);
   }

   QuadraticProgram& HiGHSSolver::get_quadratic_program() {
      return *this->quadratic_program;
   }

   void HiGHSSolver::solve(Statistics& /*statistics*/, const Vector<double>& /*initial_point*/, Direction& direction,
         const WarmstartInformation& warmstart_information) {
      if (this->print_subproblem) {
         DEBUG << "Subproblem:\n";
         DEBUG << "Hessian: " << view(this->quadratic_program->model.hessian_.value_) << '\n';
         DEBUG << "Linear objective part: " << view(this->quadratic_program->model.lp_.col_cost_) << '\n';
         DEBUG << "Jacobian: " << view(this->quadratic_program->model.lp_.a_matrix_.value_) << '\n';
         for (size_t variable_index = 0; variable_index < this->quadratic_program->number_variables; variable_index++) {
            DEBUG << "d" << variable_index << " in [" << this->quadratic_program->model.lp_.col_lower_[variable_index] << ", " <<
               this->quadratic_program->model.lp_.col_upper_[variable_index] << "]\n";
         }
         for (size_t constraint_index = 0; constraint_index < this->quadratic_program->number_constraints; constraint_index++) {
            DEBUG << "linearized c" << constraint_index << " in [" << this->quadratic_program->model.lp_.row_lower_[constraint_index] << ", " <<
               this->quadratic_program->model.lp_.row_upper_[constraint_index]<< "]\n";
         }
      }
      // the bases of the previous solve are reused if the structure of the subproblem did not change
      const bool same_structure = !warmstart_information.hessian_sparsity_changed &&
         !warmstart_information.jacobian_sparsity_changed &&
         this->previous_number_variables == this->quadratic_program->number_variables &&
         this->previous_number_constraints == this->quadratic_program->number_constraints;
      if (!same_structure) {
         this->previous_basis.valid = false;
         this->previous_phase1_basis.valid = false;
      }
      this->previous_number_variables = this->quadratic_program->number_variables;
      this->previous_number_constraints = this->quadratic_program->number_constraints;
      this->solve_subproblem(direction);
   }

   SolverWorkspace& HiGHSSolver::get_workspace() {
      return *this->quadratic_program;
   }

   // protected member functions

   void HiGHSSolver::solve_subproblem(Direction& direction) {
      // solve the subproblem
      HighsStatus return_status = this->highs_solver.passModel(this->quadratic_program->model);
      if (return_status == HighsStatus::kError) {
         throw std::runtime_error("HiGHS could not read the model.");
      }

      // safeguard: HiGHS' active-set QP solver may stall on convex QPs with a semidefinite Hessian (e.g. the l1 feasibility
      // subproblems, without curvature in the elastic variables). Bound the number of QP iterations generously, so that
      // the solve fails (SubproblemStatus::ERROR) instead of never returning
      const size_t dimension = this->quadratic_program->number_variables + this->quadratic_program->number_constraints;
      this->highs_solver.setOptionValue("qp_iteration_limit", static_cast<HighsInt>(1000 + 10 * dimension));

      const bool is_qp = (0 < this->quadratic_program->model.hessian_.dim_ && !this->quadratic_program->model.hessian_.index_.empty());
      if (is_qp) {
         // safeguard: provide the active-set QP solver with a feasible starting point (see hot_start_qp_solver())
         this->hot_start_qp_solver();
      }
      else {
         // LP: warm start the simplex method with the basis of the previous solve
         this->set_previous_basis(this->highs_solver, this->previous_basis);
      }

      DEBUG2 << "Running HiGHS\n";
      set_highs_option(this->highs_solver, "user_objective_scale", static_cast<HighsInt>(0));
      return_status = this->highs_solver.run(); // solve
      DEBUG2 << "Ran HiGHS\n";
      DEBUG << "HiGHS status: " << static_cast<int>(return_status) << '\n';

      // safeguard: HiGHS' active-set QP solver declares zero curvature along a direction p when p^T H p <= 1e-7
      // (absolute threshold pQp_zero_threshold in qpsolver/settings.hpp, HiGHS 1.16) and then takes a simplex-like step
      // to the next bound. With a tiny (e.g. regularized) Hessian, it then cycles between the bounds until the iteration
      // limit is reached. Scaling the objective (gradient and Hessian) by a power of 2 does not change the solution,
      // but lifts the curvature above the threshold: retry once with an objective scale based on the smallest curvature
      if (this->quadratic_program->model.hessian_.dim_ > 0 && this->highs_solver.getModelStatus() == HighsModelStatus::kIterationLimit) {
         const HighsInt objective_scale = this->compute_objective_scale();
         if (0 < objective_scale) {
            DEBUG << "HiGHS reached the iteration limit: retrying with user_objective_scale = " << objective_scale << '\n';
            this->highs_solver.passModel(this->quadratic_program->model);
            this->hot_start_qp_solver();
            set_highs_option(this->highs_solver, "user_objective_scale", objective_scale);
            return_status = this->highs_solver.run();
            set_highs_option(this->highs_solver, "user_objective_scale", static_cast<HighsInt>(0));
            DEBUG << "HiGHS status: " << static_cast<int>(return_status) << '\n';
         }
      }

      // if HiGHS could not optimize (e.g. because of an indefinite Hessian, which it cannot handle), report its model status
      if (return_status == HighsStatus::kError) {
         throw std::runtime_error("HiGHS failed to solve the subproblem (model status: " +
            this->highs_solver.modelStatusToString(this->highs_solver.getModelStatus()) +
            "). Note that HiGHS cannot handle indefinite Hessians");
      }
      HighsModelStatus model_status = highs_solver.getModelStatus();
      DEBUG << "HiGHS model status: " << static_cast<int>(model_status) << '\n';

      if (model_status == HighsModelStatus::kInfeasible || model_status == HighsModelStatus::kUnboundedOrInfeasible) {
         direction.status = SubproblemStatus::INFEASIBLE;
         return;
      }
      else if (model_status == HighsModelStatus::kUnbounded) {
         direction.status = SubproblemStatus::UNBOUNDED_PROBLEM;
         return;
      }
      // catch all other errors
      else if (model_status != HighsModelStatus::kOptimal) {
         direction.status = SubproblemStatus::ERROR;
         return;
      }

      direction.status = SubproblemStatus::OPTIMAL;
      const HighsSolution& solution = this->highs_solver.getSolution();
      const HighsBasis& basis = this->highs_solver.getBasis();
      if (!is_qp && this->warm_start) {
         this->previous_basis = basis;
      }
      const auto& variables_lower_bounds = this->quadratic_program->model.lp_.col_lower_;
      const auto& variables_upper_bounds = this->quadratic_program->model.lp_.col_upper_;
      // read the primal solution and bound dual solution
      for (size_t variable_index = 0; variable_index < this->quadratic_program->number_variables; variable_index++) {
         // HiGHS' QP solver may report a nonbasic variable at a bound with a value off that bound: place the nonbasic
         // variables on their active bound (consistently with the bound multipliers), and project onto the bounds
         double primal_value = solution.col_value[variable_index];
         if (basis.valid) {
            const HighsBasisStatus variable_status = basis.col_status[variable_index];
            if (variable_status == HighsBasisStatus::kLower && is_finite(variables_lower_bounds[variable_index])) {
               primal_value = variables_lower_bounds[variable_index];
            }
            else if (variable_status == HighsBasisStatus::kUpper && is_finite(variables_upper_bounds[variable_index])) {
               primal_value = variables_upper_bounds[variable_index];
            }
         }
         direction.primals[variable_index] = std::min(std::max(primal_value, variables_lower_bounds[variable_index]),
            variables_upper_bounds[variable_index]);
         const double bound_multiplier = solution.col_dual[variable_index];
         if (0. < bound_multiplier) {
            direction.multipliers.lower_bounds[variable_index] = bound_multiplier;
         }
         else {
            direction.multipliers.upper_bounds[variable_index] = bound_multiplier;
         }
      }
      // gather the constraint multipliers (the dual-displacement mapping is performed by IQPSolver)
      for (size_t constraint_index = 0; constraint_index < this->quadratic_program->number_constraints; constraint_index++) {
         direction.multipliers.constraints[constraint_index] = solution.row_dual[constraint_index];
      }
      const HighsInfo& info = this->highs_solver.getInfo();
      direction.subproblem_objective = info.objective_function_value;
   }

   // power-of-2 objective scale that brings the smallest positive diagonal Hessian entry to (at least) 1
   HighsInt HiGHSSolver::compute_objective_scale() const {
      const HighsHessian& hessian = this->quadratic_program->model.hessian_;
      double smallest_curvature = std::numeric_limits<double>::infinity();
      for (HighsInt column_index = 0; column_index < hessian.dim_; column_index++) {
         double diagonal_entry = 0.; // the Hessian may contain duplicate diagonal entries (summed by HiGHS)
         for (HighsInt nonzero_index = hessian.start_[static_cast<size_t>(column_index)];
               nonzero_index < hessian.start_[static_cast<size_t>(column_index) + 1]; nonzero_index++) {
            if (hessian.index_[static_cast<size_t>(nonzero_index)] == column_index) {
               diagonal_entry += hessian.value_[static_cast<size_t>(nonzero_index)];
            }
         }
         if (0. < diagonal_entry) {
            smallest_curvature = std::min(smallest_curvature, diagonal_entry);
         }
      }
      if (smallest_curvature == std::numeric_limits<double>::infinity() || 1. <= smallest_curvature) {
         return 0;
      }
      // cap the scale to avoid excessively large costs
      constexpr HighsInt maximum_objective_scale = 20;
      return std::min(maximum_objective_scale, static_cast<HighsInt>(std::ceil(-std::log2(smallest_curvature))));
   }

   // passModel discards the basis of a solver: the previous basis (of a subproblem with the same structure) is given back.
   // Any basis of the right dimensions is a valid starting basis for the simplex method (it may be primal or dual
   // infeasible); if HiGHS rejects it, the solve cold starts
   void HiGHSSolver::set_previous_basis(Highs& solver, const HighsBasis& basis) const {
      if (this->warm_start && basis.valid) {
         if (solver.setBasis(basis) == HighsStatus::kError) {
            DEBUG2 << "HiGHS rejected the previous basis: cold start\n";
         }
         else {
            DEBUG2 << "HiGHS warm started with the previous basis\n";
         }
      }
   }

   // Without a hot start, HiGHS' active-set QP solver computes its starting point by solving a phase-1 LP, then zeroes
   // all primal values and row activities whose magnitude is below 1e-4 (zero_activity_tolerance in
   // qpsolver/feasibility_highs.hpp, HiGHS 1.16). Close to a solution of the NLP, the SQP steps are smaller than this
   // threshold: the QP solver starts from an infeasible point and returns an infeasible "optimal" point (with a
   // kSolveError status, or worse, with a kOptimal status and a wrong solution). With a valid hot start (feasible point
   // + basis), the QP solver uses the starting point as is. We therefore solve the phase-1 LP ourselves.
   void HiGHSSolver::hot_start_qp_solver() {
      const HighsLp& lp = this->quadratic_program->model.lp_;
      // phase-1 LP: same feasible set, zero objective
      this->phase1_lp = lp;
      this->phase1_lp.col_cost_.assign(lp.col_cost_.size(), 0.);
      this->phase1_lp.offset_ = 0.;
      bool hot_start = false;
      const bool phase1_model_passed = (this->phase1_solver.passModel(this->phase1_lp) != HighsStatus::kError);
      // warm start the phase-1 LP with the basis of the previous phase-1 LP (always: any feasible point of the phase-1 LP
      // is a valid hot start of the QP solver)
      if (phase1_model_passed && this->previous_phase1_basis.valid) {
         if (this->phase1_solver.setBasis(this->previous_phase1_basis) == HighsStatus::kError) {
            DEBUG2 << "HiGHS rejected the previous phase-1 basis: cold start\n";
         }
      }
      if (phase1_model_passed && this->phase1_solver.run() != HighsStatus::kError &&
            this->phase1_solver.getModelStatus() == HighsModelStatus::kOptimal) {
         const HighsSolution& phase1_solution = this->phase1_solver.getSolution();
         const HighsBasis& phase1_basis = this->phase1_solver.getBasis();
         if (phase1_basis.valid) {
            this->previous_phase1_basis = phase1_basis;
         }
         if (phase1_solution.value_valid && phase1_basis.valid) {
            hot_start = (this->highs_solver.setSolution(phase1_solution) != HighsStatus::kError &&
               this->highs_solver.setBasis(phase1_basis) != HighsStatus::kError);
         }
      }
      // if the phase-1 LP failed (e.g. infeasible QP), let HiGHS compute its own starting point and diagnose
      set_highs_option(this->highs_solver, "qp_allow_hot_start", hot_start);
      DEBUG2 << "HiGHS QP solver " << (hot_start ? "hot started with a phase-1 point\n" : "cold started\n");
   }
} // namespace
