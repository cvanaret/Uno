// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cmath>
#include <algorithm>
#include <cassert>
#include <mutex>
#include <stdexcept>
#include <thread>
#include "BQPDSolver.hpp"
#include "BQPDQuadraticProgram.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "linear_algebra/Indexing.hpp"
#include "linear_algebra/Vector.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/Direction.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "options/Options.hpp"
#include "symbolic/Range.hpp"
#include "tools/Logger.hpp"
#include "tools/SolveIdentifier.hpp"
#include "fortran_interface.h"

#define WSC FC_GLOBAL(wsc, WSC)
#define EPSC FC_GLOBAL(epsc, EPSC)
#define BQPD FC_GLOBAL(bqpd, BQPD)
#define hessian_vector_product FC_GLOBAL(gdotx, GDOTX)

extern "C" {
   void hessian_vector_product([[maybe_unused]] int *dimension, const double vector[], const double ws[],
      const int lws[], double result[]);

   // fortran common block used in bqpd/bqpd.f
   extern struct {
      int kk, ll, kkk, lll, mxws, mxlws;
   } WSC;

   // fortran common block used in bqpd/bqpd.f: machine precision, tolerance (hoped-for relative accuracy, also the
   // absolute threshold below which residuals are considered zero) and emin
   extern struct {
      double eps, tol, emin;
   } EPSC;

   extern void BQPD(const int* n, const int* m, int* k, int* kmax, double* a, int* la, double* x, double* bl, double* bu,
      double* f, double* fmin, double* g, double* r, double* w, double* e, int* ls, double* alp, int* lp, int* mlp, int* peq,
      double* ws, int* lws, const int* mode, int* ifail, int* info, int* iprint, int* nout);
}

namespace uno {
   namespace {
      // heuristics to select kmax (the maximum size of the nullspace)
      // approach implemented in filterSQP
      int pick_kmax_filtersqp(size_t number_variables, size_t /*number_constraints*/) {
         return std::min(static_cast<int>(number_variables), 500);
      }

      // approach implemented in Minotaur
      // https://github.com/coin-or/minotaur/blob/51a8bb78241a0b2e9ae94802aa76af8319f99192/src/interfaces/UnoEngine.cpp#L277
      int pick_kmax_minotaur(size_t number_variables, size_t /*number_constraints*/) {
         size_t kmax = 0;
         if (number_variables <= 1500) {
            kmax = number_variables;
         }
         /*
         else if (number_variables <= 5000) {
            kmax = number_variables - number_constraints/5; // caution, this may underflow
         }
         */
         else {
            kmax = 5000;
         }
         // BQPD requires kmax <= n
         return static_cast<int>(std::min(kmax, number_variables));
      }
   }

   // preallocate a bunch of stuff
   BQPDSolver::BQPDSolver(const Options& options):
         QPSolver(),
         // select a heuristic to pick kmax (the max size of the nullspace)
         pick_kmax(options.get_string("BQPD_kmax_heuristic") == "minotaur" ? pick_kmax_minotaur : pick_kmax_filtersqp),
         alp(static_cast<size_t>(this->mlp)),
         lp(static_cast<size_t>(this->mlp)),
         tolerance(options.get_double("BQPD_tolerance")),
         current_tolerance(this->tolerance),
         use_constraint_scaling(options.get_bool("BQPD_scale_constraints")),
         print_subproblem(options.get_bool("print_subproblem")) {
      INFO << "Running BQPD v2011.10.05\n";
      // construct an empty BQPD-native quadratic program so that get_quadratic_program() can be used to build
      // it directly from data (no Subproblem); the full solver instead calls initialize_memory(subproblem)
      this->quadratic_program = std::make_unique<BQPDQuadraticProgram>();
   }

   namespace {
      // BQPD keeps its state in Fortran common blocks (e.g. wsc_, whose workspace sizes BQPD trusts): the BQPD runs of
      // all the solvers of the process are serialized
      std::mutex bqpd_mutex;
      // BQPD is not reentrant: a BQPD run cannot be started from a callback of a BQPD run on the same thread (e.g. a
      // nested solve in a Hessian callback)
      thread_local bool bqpd_running{false};
      // the thread and the solve of the last BQPD run (protected by bqpd_mutex). The warm starts of BQPD also rely on its
      // common blocks (e.g. the sparse factors of sparseL.f): when another thread or another solve (e.g. a solve nested in
      // an objective callback, on the same thread) ran BQPD in between, BQPD cold-starts. (Within a solve, the BQPD
      // solvers of the optimality and feasibility phases alternate: as before, their warm starts are kept)
      bool bqpd_has_run{false};
      std::thread::id last_bqpd_thread{};
      size_t last_bqpd_solve{0};
   } // namespace

   BQPDSolver::~BQPDSolver() = default;

   bool BQPDSolver::requires_hessian_matrix(const Subproblem& subproblem) const {
      // same condition as the allocation of the explicit Hessian in BQPDQuadraticProgram::initialize_memory
      return !subproblem.is_hessian_positive_definite() && subproblem.performs_primal_regularization();
   }

   void BQPDSolver::initialize_memory(const Subproblem& subproblem) {
      // build the BQPD-native quadratic program (allocates gradients/Hessian/bounds storage and the
      // iteration-invariant sparsity patterns)
      this->quadratic_program = std::make_unique<BQPDQuadraticProgram>();
      this->quadratic_program->initialize_memory(subproblem);
      // allocate the BQPD algorithm scratch
      this->allocate_workspace(subproblem.number_variables, subproblem.number_constraints, subproblem.number_jacobian_nonzeros(),
         subproblem.has_curvature());
   }

   void BQPDSolver::allocate_workspace(size_t number_variables, size_t number_constraints, size_t number_jacobian_nonzeros, bool is_qp) {
      // BQPD algorithm scratch
      this->w.resize(number_variables + number_constraints);
      this->gradient_solution.resize(number_variables);
      this->residuals.resize(number_variables + number_constraints);
      this->e.resize(number_variables + number_constraints);

      // default active set
      this->active_set.resize(number_variables + number_constraints);
      for (size_t variable_index: Range(number_variables + number_constraints)) {
         this->active_set[variable_index] = static_cast<int>(variable_index + Indexing::Fortran_indexing);
      }

      // kmax (the max size of the nullspace) is 0 for an LP
      this->kmax = is_qp ? pick_kmax(number_variables, number_constraints) : 0;

      // allocation of integer and real workspaces
      this->nprof = std::max(number_jacobian_nonzeros + number_variables, 5 /* heuristic */ * number_jacobian_nonzeros);
      this->mxws = this->compute_mxws();
      this->mxlws = this->compute_mxlws();
      this->ws.resize(this->mxws);
      this->lws.resize(this->mxlws);
   }

   size_t BQPDSolver::compute_mxws() const {
      return static_cast<size_t>(this->kmax * (this->kmax + 9) / 2) + 2 * this->quadratic_program->number_variables +
         this->quadratic_program->number_constraints /* (required by bqpd.f) */ +
         5 * this->quadratic_program->number_variables + this->nprof; /* (required by sparseL.f) */
   }

   size_t BQPDSolver::compute_mxlws() const {
      // 1 pointer hidden in lws (the quadratic program), counted in entries of lws (int)
      constexpr size_t hidden_pointers_size = 1 * hidden_pointer_size_in_lws;
      return hidden_pointers_size + static_cast<size_t>(this->kmax) /* (required by bqpd.f) */ +
         9 * this->quadratic_program->number_variables + this->quadratic_program->number_constraints /* (required by sparseL.f) */;
   }

   QuadraticProgram& BQPDSolver::get_quadratic_program() {
      return *this->quadratic_program;
   }

   void BQPDSolver::solve(Statistics& /*statistics*/, const Vector<double>& initial_point, Direction& direction,
         const WarmstartInformation& warmstart_information) {
      if (bqpd_running) {
         throw std::runtime_error("BQPD is not reentrant: it cannot be used by a solve started from a callback of BQPD");
      }
      const std::lock_guard<std::mutex> lock(bqpd_mutex);
      struct RunningFlag {
         RunningFlag() { bqpd_running = true; }
         ~RunningFlag() { bqpd_running = false; }
         RunningFlag(const RunningFlag&) = delete;
         RunningFlag& operator=(const RunningFlag&) = delete;
      };
      const RunningFlag running_flag{};

      // lazily allocate the BQPD scratch if the quadratic program was built directly from data (i.e.
      // initialize_memory(subproblem) was not called). The full solver path allocates it up front, so this
      // check is a no-op there.
      if (this->active_set.size() != this->quadratic_program->number_variables + this->quadratic_program->number_constraints) {
         this->allocate_workspace(this->quadratic_program->number_variables, this->quadratic_program->number_constraints,
            this->quadratic_program->number_jacobian_nonzeros, this->quadratic_program->has_curvature());
      }

      // initialize wsc_ common block (Hessian & workspace for BQPD)
      WSC.mxws = static_cast<int>(this->mxws);
      WSC.mxlws = static_cast<int>(this->mxlws);
      WSC.kk = 0; // length of ws that is used by gdotx
      WSC.ll = 0; // length of lws that is used by gdotx

      // hide a pointer to the quadratic program so that the gdotx callback can compute Hessian-vector products
      hide_pointer(0, this->lws.data(), *this->quadratic_program);
      WSC.ll += static_cast<int>(hidden_pointer_size_in_lws);

      if (this->print_subproblem) {
         this->display_subproblem(initial_point);
      }
      this->solve_subproblem(initial_point, direction, warmstart_information);
   }

   SolverWorkspace& BQPDSolver::get_workspace() {
      return *this->quadratic_program;
   }

   // private member functions

   void BQPDSolver::display_subproblem(const Vector<double>& initial_point) const {
      const BQPDQuadraticProgram& quadratic_program = *this->quadratic_program;
      const size_t number_jacobian_nonzeros = quadratic_program.jacobian_values.size();
      DEBUG << "Subproblem:\n";
      DEBUG << "Linear objective part: " << view(quadratic_program.gradients, 0, quadratic_program.number_variables) << '\n';
      // note: Hessian values may not be available yet
      DEBUG << "Jacobian: " << view(quadratic_program.gradients, quadratic_program.number_variables,
         quadratic_program.number_variables + number_jacobian_nonzeros) << '\n';
      for (size_t variable_index: Range(quadratic_program.number_variables)) {
         DEBUG << "d" << variable_index << " in [" << quadratic_program.lower_bounds[variable_index] << ", " <<
            quadratic_program.upper_bounds[variable_index] << "]\n";
      }
      for (size_t constraint_index: Range(quadratic_program.number_constraints)) {
         DEBUG << "linearized c" << constraint_index << " in [" <<
            quadratic_program.lower_bounds[quadratic_program.number_variables + constraint_index] << ", " <<
            quadratic_program.upper_bounds[quadratic_program.number_variables + constraint_index] << "]\n";
      }
      DEBUG << "Initial point: " << initial_point << '\n';
   }

   // we use (x*4)/3 to increase by 33% TODO add an option
   bool BQPDSolver::check_sufficient_workspace_size(BQPDStatus bqpd_status) {
      switch (bqpd_status) {
         case BQPDStatus::REDUCED_HESSIAN_INSUFFICIENT_SPACE: {
            assert(this->kmax > 0);
            // increase kmax (by at least 1), but no need to go above n
            const int number_variables = static_cast<int>(this->quadratic_program->number_variables);
            if (number_variables <= this->kmax) {
               return true; // kmax cannot be increased: give up (reported as a solver error)
            }
            this->kmax = std::min(std::max(this->kmax + 1, (this->kmax*4)/3), number_variables);
            // reallocate the vectors ws and lws
            this->mxws = this->compute_mxws();
            this->mxlws = this->compute_mxlws();
            this->ws.resize(this->mxws);
            this->lws.resize(this->mxlws);
            WSC.mxws = static_cast<int>(this->mxws);
            WSC.mxlws = static_cast<int>(this->mxlws);
            return false;
         }

         case BQPDStatus::SPARSE_INSUFFICIENT_SPACE:
            // allocate more size for (sparse) factors
            this->nprof *= 2;
            this->mxws = this->compute_mxws();
            this->mxlws = (this->mxlws*4)/3;
            this->ws.resize(this->mxws);
            this->lws.resize(this->mxlws);
            WSC.mxws = static_cast<int>(this->mxws);
            WSC.mxlws = static_cast<int>(this->mxlws);
            return false;

         default:
            break;
      }
      return true;
   }

   void BQPDSolver::solve_subproblem(const Vector<double>& initial_point, Direction& direction,
         const WarmstartInformation& warmstart_information) {
      BQPDQuadraticProgram& quadratic_program = *this->quadratic_program;
      view(direction.primals, 0, quadratic_program.number_variables) = view(initial_point, 0, quadratic_program.number_variables);
      const int n = static_cast<int>(quadratic_program.number_variables);
      const int m = static_cast<int>(quadratic_program.number_constraints);

      BQPDMode mode = determine_mode(warmstart_information);
      // another thread or another solve ran BQPD in between: the common blocks do not correspond to this solver. Only the
      // modes that reuse the previous state of BQPD are downgraded: the first run of a solve (ACTIVE_SET_EQUALITIES) does
      // not depend on whether BQPD ran before in the process
      const bool another_run_in_between = bqpd_has_run &&
         (last_bqpd_thread != std::this_thread::get_id() || last_bqpd_solve != SolveIdentifier::current());
      if (another_run_in_between && BQPDMode::ACTIVE_SET_EQUALITIES < mode) {
         mode = BQPDMode::COLD_START;
      }
      bqpd_has_run = true;
      last_bqpd_thread = std::this_thread::get_id();
      last_bqpd_solve = SolveIdentifier::current();
      // the previous run was aborted by a Hessian failure: its active set was computed with zero Hessian products
      if (this->previous_run_aborted) {
         mode = BQPDMode::COLD_START;
         this->previous_run_aborted = false;
      }
      this->scale_constraints();
      // the common block is shared by all the BQPD instances: set the tolerance before each run
      EPSC.tol = this->current_tolerance;
      // solve the LP/QP
      bool termination = false;
      size_t number_workspace_increases = 0;
      while (!termination) {
         DEBUG2 << "Running BQPD\n";
         const int mode_integer = static_cast<int>(mode);
         BQPD(&n, &m, &this->k, &this->kmax, this->scaled_gradients.data(),
            quadratic_program.gradients_sparsity.data(), direction.primals.data(),
            this->scaled_lower_bounds.data(), this->scaled_upper_bounds.data(), &direction.subproblem_objective,
            &this->fmin, this->gradient_solution.data(), this->residuals.data(), this->w.data(), this->e.data(),
            this->active_set.data(), this->alp.data(), this->lp.data(), &this->mlp, &this->peq_solution,
            this->ws.data(), this->lws.data(), &mode_integer, &this->ifail, this->info.data(), &this->iprint, &this->nout);
         DEBUG2 << "Ran BQPD\n";
         // a Hessian-vector product failed during the run: BQPD worked with zero products from then on. Rethrow the
         // exception now that BQPD has returned (the caller handles a HessianEvaluationError like any evaluation error)
         if (quadratic_program.has_hessian_vector_product_exception()) {
            DEBUG << "A Hessian-vector product failed during the BQPD run\n";
            this->previous_run_aborted = true;
            quadratic_program.rethrow_hessian_vector_product_exception();
         }
         const BQPDStatus bqpd_status = bqpd_status_from_int(this->ifail);
         // if the workspace was insufficient, enlarge it (a bounded number of times) and solve again from scratch
         const bool workspace_enlarged = (number_workspace_increases < BQPDSolver::max_number_workspace_increases) &&
            !this->check_sufficient_workspace_size(bqpd_status);
         if (workspace_enlarged) {
            ++number_workspace_increases;
            mode = BQPDMode::COLD_START;
         }
         // too many restarts (BQPD's refactorizations upon loss of accuracy) from an active set provided by Uno: the
         // active set may be the cause (e.g. that of a previous, aborted run). Solve once more from a cold start
         else if (bqpd_status == BQPDStatus::MAX_RESTARTS_REACHED && mode != BQPDMode::COLD_START) {
            DEBUG << "BQPD max restarts reached, solving again from a cold start\n";
            mode = BQPDMode::COLD_START;
         }
         // the subproblem is declared infeasible although the null step is feasible up to roundoff (1e-10): the infeasibility is
         // numerical (BQPD's zero test on the residuals is absolute, e.g. degenerate or badly scaled linear constraints
         // whose right-hand sides disagree at roundoff level). Loosen the tolerance of this solver for the rest of the run
         // (by a factor 100 the first time, then 10, up to loosest_tolerance) and solve again from a cold start
         // (on an infeasible problem, BQPD returns the sum of the constraint infeasibilities in f: a genuine (even small)
         // inconsistency of the linearized constraints, e.g. ALLINITA (~1e-7), is not loosened)
         else if (bqpd_status == BQPDStatus::INFEASIBLE && this->current_tolerance < BQPDSolver::loosest_tolerance &&
               direction.subproblem_objective <= BQPDSolver::numerical_infeasibility_threshold &&
               this->is_null_step_almost_feasible()) {
            this->current_tolerance = std::min(BQPDSolver::loosest_tolerance, (this->current_tolerance == this->tolerance) ?
               100. * this->current_tolerance : 10. * this->current_tolerance);
            EPSC.tol = this->current_tolerance;
            DEBUG << "BQPD: numerically infeasible subproblem (sum of infeasibilities " << direction.subproblem_objective <<
               "), the tolerance is loosened to " << this->current_tolerance << '\n';
            mode = BQPDMode::COLD_START;
         }
         else {
            termination = true;
            direction.status = status_from_bqpd_status(bqpd_status);
         }
      }

      // project primal solution into bounds
      for (size_t variable_index: Range(quadratic_program.number_variables)) {
         direction.primals[variable_index] = std::min(std::max(direction.primals[variable_index],
            quadratic_program.lower_bounds[variable_index]), quadratic_program.upper_bounds[variable_index]);
      }
      // gather the multipliers (the dual-displacement mapping is performed by IQPSolver)
      this->set_multipliers(quadratic_program.number_variables, direction.multipliers);
   }

   // the null step d = 0 satisfies the bounds of the subproblem up to a small violation
   bool BQPDSolver::is_null_step_almost_feasible() const {
      constexpr double threshold = 1e-10;
      for (size_t index: Range(this->scaled_lower_bounds.size())) {
         if (threshold < this->scaled_lower_bounds[index] || this->scaled_upper_bounds[index] < -threshold) {
            return false;
         }
      }
      return true;
   }

   void BQPDSolver::scale_constraints() {
      const BQPDQuadraticProgram& quadratic_program = *this->quadratic_program;
      const size_t number_variables = quadratic_program.number_variables;
      const size_t number_constraints = quadratic_program.number_constraints;
      this->scaled_gradients.assign(quadratic_program.gradients.begin(), quadratic_program.gradients.end());
      this->scaled_lower_bounds.assign(quadratic_program.lower_bounds.begin(), quadratic_program.lower_bounds.end());
      this->scaled_upper_bounds.assign(quadratic_program.upper_bounds.begin(), quadratic_program.upper_bounds.end());
      this->constraint_scaling.assign(number_constraints, 1.);
      if (!this->use_constraint_scaling) {
         return;
      }
      // la(0) points to the column starts: la(la(0) + j) is the (1-based) start of column j in a (column 0: objective)
      const auto& la = quadratic_program.gradients_sparsity;
      const size_t position_of_column_starts = static_cast<size_t>(la[0]);
      constexpr double infinite_bound = 1e30; // BQPD's infinite bounds (see BQPDQuadraticProgram)
      for (size_t constraint_index: Range(number_constraints)) {
         const size_t start = static_cast<size_t>(la[position_of_column_starts + 1 + constraint_index]) - 1;
         const size_t end = static_cast<size_t>(la[position_of_column_starts + 2 + constraint_index]) - 1;
         double squared_norm = 0.;
         for (size_t position = start; position < end; ++position) {
            squared_norm += this->scaled_gradients[position] * this->scaled_gradients[position];
         }
         const double norm = std::sqrt(squared_norm);
         if (0. < norm && std::isfinite(norm)) {
            const double scaling = 1. / norm;
            this->constraint_scaling[constraint_index] = scaling;
            for (size_t position = start; position < end; ++position) {
               this->scaled_gradients[position] *= scaling;
            }
            double& lower_bound = this->scaled_lower_bounds[number_variables + constraint_index];
            double& upper_bound = this->scaled_upper_bounds[number_variables + constraint_index];
            if (-infinite_bound < lower_bound) {
               lower_bound *= scaling;
            }
            if (upper_bound < infinite_bound) {
               upper_bound *= scaling;
            }
         }
      }
   }

   BQPDMode BQPDSolver::determine_mode(const WarmstartInformation& warmstart_information) {
      BQPDMode mode = BQPDMode::USER_DEFINED_ACTIVE_SET;
      // if problem structure changed, use cold start
      if (warmstart_information.hessian_sparsity_changed || warmstart_information.jacobian_sparsity_changed) {
         mode = BQPDMode::ACTIVE_SET_EQUALITIES;
      }
      // if only the variable bounds changed, reuse the active set estimate and the Jacobian information
      else if (warmstart_information.trust_region_changed && !warmstart_information.new_iterate &&
            !warmstart_information.constraint_bounds_changed) {
         mode = BQPDMode::UNCHANGED_ACTIVE_SET_AND_JACOBIAN;
      }
      return mode;
   }

   void BQPDSolver::set_multipliers(size_t number_variables, Multipliers& direction_multipliers) const {
      const BQPDQuadraticProgram& quadratic_program = *this->quadratic_program;
      direction_multipliers.reset();
      // active constraints
      for (size_t active_constraint_index: Range(number_variables - static_cast<size_t>(this->k))) {
         const size_t index = static_cast<size_t>(std::abs(this->active_set[active_constraint_index])) - Indexing::Fortran_indexing;

         // bound constraint
         if (index < number_variables) {
            // variable is not fixed
            if (quadratic_program.lower_bounds[index] < quadratic_program.upper_bounds[index]) {
               if (0 <= this->active_set[active_constraint_index]) { // lower bound active
                  direction_multipliers.lower_bounds[index] = this->residuals[index];
               }
               else { // upper bound active
                  direction_multipliers.upper_bounds[index] = -this->residuals[index];
               }
            }
            else { // variable fixed
               if (0. <= this->residuals[index]) {
                  direction_multipliers.lower_bounds[index] = this->residuals[index];
               }
               else {
                  direction_multipliers.upper_bounds[index] = this->residuals[index];
               }
            }
         }
         else {
            // general constraint (the multiplier of the scaled constraint s c is s times that of c)
            size_t constraint_index = index - number_variables;
            const double scaling = this->constraint_scaling[constraint_index];
            if (0 <= this->active_set[active_constraint_index]) { // lower bound active
               direction_multipliers.constraints[constraint_index] = scaling * this->residuals[index];
            }
            else { // upper bound active
               direction_multipliers.constraints[constraint_index] = -scaling * this->residuals[index];
            }
         }
      }
   }

   BQPDStatus BQPDSolver::bqpd_status_from_int(int ifail) {
      assert(0 <= ifail && ifail <= 8 && "BQPDSolver.bqpd_status_from_int: ifail does not belong to [0, 8]");
      return static_cast<BQPDStatus>(ifail);
   }

   SubproblemStatus BQPDSolver::status_from_bqpd_status(BQPDStatus bqpd_status) {
      switch (bqpd_status) {
         case BQPDStatus::OPTIMAL:
            return SubproblemStatus::OPTIMAL;
         case BQPDStatus::UNBOUNDED_PROBLEM:
            return SubproblemStatus::UNBOUNDED_PROBLEM;
         case BQPDStatus::BOUND_INCONSISTENCY:
            DEBUG << "BQPD error: bound inconsistency\n";
            return SubproblemStatus::ERROR;
         case BQPDStatus::INFEASIBLE:
            return SubproblemStatus::INFEASIBLE;
            // errors
         case BQPDStatus::INCORRECT_PARAMETER:
            DEBUG << "BQPD error: incorrect parameter\n";
            return SubproblemStatus::ERROR;
         case BQPDStatus::LP_INSUFFICIENT_SPACE:
            DEBUG << "BQPD error: insufficient LP space\n";
            return SubproblemStatus::ERROR;
         case BQPDStatus::MAX_RESTARTS_REACHED:
            DEBUG << "BQPD max restarts reached\n";
            return SubproblemStatus::ERROR;
         case BQPDStatus::REDUCED_HESSIAN_INSUFFICIENT_SPACE:
            DEBUG << "BQPD error: insufficient space for the reduced Hessian\n";
            return SubproblemStatus::ERROR;
         case BQPDStatus::SPARSE_INSUFFICIENT_SPACE:
            DEBUG << "BQPD error: insufficient space for the sparse factors\n";
            return SubproblemStatus::ERROR;
         default:
            throw std::invalid_argument("The BQPD ifail is not consistent with the Uno status values");
      }
   }
} // namespace

void hessian_vector_product(int* dimension, const double vector[], const double /*ws*/[], const int lws[], double result[]) {
   using namespace uno;

   assert(dimension != nullptr && "BQPDSolver::hessian_vector_product: the dimension n passed by pointer is NULL");

   // retrieve the quadratic program and delegate the (Subproblem-free) Hessian-vector product
   BQPDQuadraticProgram* quadratic_program = uno::retrieve_pointer<uno::BQPDQuadraticProgram>(0, lws);
   assert(quadratic_program != nullptr);
   const size_t number_variables = static_cast<size_t>(*dimension);
   // noexcept: an exception must not unwind through the Fortran frames of BQPD. It is rethrown in solve_subproblem()
   quadratic_program->compute_hessian_vector_product_for_bqpd(view(vector, number_variables), view(result, number_variables));
}