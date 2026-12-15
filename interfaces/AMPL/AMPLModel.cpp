// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <array>
#include <cassert>
#include <memory>
#include <stdexcept>
#include <utility>
#include "AMPLModel.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationStatus.hpp"
#include "symbolic/UnaryNegation.hpp"
#include "tools/Logger.hpp"
#include "tools/Infinity.hpp"
#include "Uno.hpp"

#ifndef _ASL_EW_
// exported by the ASL (pshvprod.c), but not declared in its headers
extern "C" void hvpcompe_ASL(ASL* asl, real* hv, const real* p, int nobj, const real* ow, const real* y, fint* nerror);
#endif

namespace uno {
   namespace {
      // Evaluation contexts and evaluation workspaces of the ASL
      // An evaluation workspace of the ASL holds one point at a time, with the function values and partials computed
      // there. When the workspace switches to another point, the stale values and partials are recomputed lazily (nxval
      // stamps); nothing is recomputed when the point is unchanged. The second-order routines (sphes, hvcomp) work at the
      // last point of the workspace, not at a point passed as argument.
      // - the classic ASL ("solvers") has a single evaluation workspace, the ASL object, shared by the contexts. The
      //   contexts have no state of their own: the only state of a point, the point held by the ASL, is tracked by the
      //   ASL itself. After an evaluation at a trial point, the first evaluation at the current point recomputes there.
      // - the ASL2 ("solvers2") has one evaluation workspace (EvalWorkspace) per context. The workspaces of the current
      //   and trial points are independent: going back to the current point recomputes nothing.
      // In both cases, an evaluation makes the workspace of its context hold the evaluated point (KnownPointGuard), so that
      // every routine works at the requested point: a context may be reused for another point, and a workspace of the
      // ASL2 may have been used by a destroyed context.
#ifdef _ASL_EW_
      using Workspace = EvalWorkspace;

      Workspace* evaluation_workspace(ASL* /*asl*/, EvaluationContext& context) {
         return downcast_context<AMPLEvaluationContext>(context).workspace;
      }

      // the workspace in which the ASL computes the sparsity of the Hessian
      Workspace* default_workspace(ASL* asl) {
         return asl->i.Ew0;
      }

      const SputInfo* hessian_sparsity(ASL* asl) {
         return asl->i.Ew0->Sputinfo;
      }

      void leave_known_point(Workspace* workspace) {
         xunknown_ASL(workspace);
      }
#else
      using Workspace = ASL;

      Workspace* evaluation_workspace(ASL* asl, EvaluationContext& /*context*/) {
         return asl;
      }

      Workspace* default_workspace(ASL* asl) {
         return asl;
      }

      const SputInfo* hessian_sparsity(ASL* asl) {
         return asl->i.sputinfo_;
      }

      void leave_known_point(Workspace* asl) {
         asl->i.x_known = 0; // xunknown()
      }
#endif

      // registers x as the point of the workspace for its lifetime (xknown). Leaving the known-point mode (xunknown) is
      // required: while x is known, the ASL skips its checks of the point, and a later evaluation at another point would
      // silently be performed at x. A failure (e.g. a defined variable that cannot be evaluated at x) throws the evaluation
      // error of the evaluated quantity
      template <typename EvaluationErrorType>
      class KnownPointGuard {
      public:
         KnownPointGuard(ASL* asl, Workspace* workspace, const double* x): workspace(workspace) {
            fint error_flag = 0;
            asl->p.Xknown(this->workspace, x, &error_flag);
            if (0 < error_flag) {
               // the destructor is not called if the constructor throws
               leave_known_point(this->workspace);
               throw EvaluationErrorType();
            }
         }

         ~KnownPointGuard() {
            leave_known_point(this->workspace);
         }

         KnownPointGuard(const KnownPointGuard&) = delete;
         KnownPointGuard& operator=(const KnownPointGuard&) = delete;

      private:
         Workspace* const workspace;
      };
   } // namespace

#ifdef _ASL_EW_
   // the evaluation workspaces of the ASL2 are allocated in the memory of the ASL (ewalloc) and freed with it: there is no
   // way to free a single workspace. The workspaces of the destroyed contexts are therefore recycled: the pool holds the
   // available workspaces, and allocates a workspace only when none is available. The default workspace of the ASL (Ew0),
   // in which the Hessian sparsity was computed, is the first available workspace.
   // The pool is not thread-safe: the contexts must be created and destroyed by a single thread
   class AMPLWorkspacePool {
   public:
      AMPLWorkspacePool(ASL* asl, size_t number_hessian_nonzeros):
            asl(asl), number_hessian_nonzeros(number_hessian_nonzeros), available_workspaces{asl->i.Ew0} {
      }

      [[nodiscard]] EvalWorkspace* acquire() {
         if (!this->available_workspaces.empty()) {
            EvalWorkspace* workspace = this->available_workspaces.back();
            this->available_workspaces.pop_back();
            return workspace;
         }
         EvalWorkspace* workspace = this->asl->p.EWalloc(this->asl);
         if (workspace == nullptr) {
            throw std::runtime_error("The ASL could not allocate an evaluation workspace");
         }
         // the Hessian sparsity of the workspace, computed as in the default workspace (otherwise sphes sets it up lazily)
         [[maybe_unused]] const fint number_nonzeros = this->asl->p.Sphset(workspace, nullptr, -1, 1, 1, 2);
         assert(static_cast<size_t>(number_nonzeros) == this->number_hessian_nonzeros &&
            "The Hessian sparsity of the evaluation workspace differs from that of the default workspace");
         ++this->number_allocated_workspaces;
         return workspace;
      }

      // the workspace is not accessed: the ASL may have been freed if the context outlived the model
      void release(EvalWorkspace* workspace) {
         this->available_workspaces.push_back(workspace);
      }

      [[nodiscard]] size_t number_workspaces() const {
         return this->number_allocated_workspaces;
      }

   private:
      ASL* const asl;
      const size_t number_hessian_nonzeros;
      std::vector<EvalWorkspace*> available_workspaces;
      size_t number_allocated_workspaces{1}; // the default workspace
   };

   AMPLEvaluationContext::AMPLEvaluationContext(std::shared_ptr<AMPLWorkspacePool> workspace_pool):
         workspace_pool(std::move(workspace_pool)), workspace(this->workspace_pool->acquire()) {
   }

   AMPLEvaluationContext::~AMPLEvaluationContext() {
      this->workspace_pool->release(this->workspace);
   }
#endif

   ASLPointer generate_asl(const std::string& file_name) {
      ASLPointer asl{ASL_alloc(ASL_read_pfgh)};
      if (asl == nullptr) {
         throw std::runtime_error("The ASL could not be allocated");
      }
      FILE* nl = jac0dim_ASL(asl.get(), file_name.data(), static_cast<int>(file_name.size()));
      if (nl == nullptr) {
         throw std::runtime_error("The nl file could not be read");
      }

      int n_discrete = asl->i.nbv_ + asl->i.niv_ + asl->i.nlvbi_ + asl->i.nlvci_ + asl->i.nlvoi_;
      if (0 < n_discrete) {
         throw std::runtime_error("Uno does not support discrete variables");
      }

      // preallocate initial primal and dual solutions
      asl->i.X0_ = static_cast<double*>(M1zapalloc_ASL(&asl->i, sizeof(double) * static_cast<size_t>(asl->i.n_var_)));
      asl->i.pi0_ = static_cast<double*>(M1zapalloc_ASL(&asl->i, sizeof(double) * static_cast<size_t>(asl->i.n_con_)));

      // read the file_name.nl file
      asl->i.Fortran_ = 0; // indices start at 0
      const int read_error = pfgh_read_ASL(asl.get(), nl, ASL_findgroups | ASL_return_read_err);
      if (read_error != 0) {
         throw std::runtime_error("pfgh_read_ASL was to able to read the ASL");
      }
#ifndef _ASL_EW_
      // ASL before ampl/asl 95d2466 (2026-10-29): pfgh_read does not install hvcompe, and the slot keeps the default stub,
      // which aborts ("hvcompe called before pfgh_read"). Install it only if the slot still holds the stub: with an
      // objective adjustment (obj_adj.c), pfgh_read installed hvcompe_adj, which must be kept
      if (asl->p.Hvcompe == edagpars_ASL.Hvcompe) {
         asl->p.Hvcompe = asl->p.Hvcompe_nomap = hvpcompe_ASL;
      }
#endif

      // set the sign convention for the Lagrangian: Uno uses ∇²L(x, y) = ∇²f(x) - \sum_j y_j ∇²c_j(x)
      fint error_flag{0};
      lagscale_ASL(asl.get(), AMPLModel::lagrangian_sign_convention, &error_flag);
      if (error_flag != 0) {
         throw std::runtime_error("lagscale_ASL could not set the sign convention of the Lagrangian");
      }
      return asl;
   }

   // generate the ASL object and call the private constructor
   AMPLModel::AMPLModel(const std::string& file_name) : AMPLModel(file_name, generate_asl(file_name)) {
   }

   AMPLModel::AMPLModel(const std::string& file_name, ASLPointer asl) :
         Model(file_name, static_cast<size_t>(asl->i.n_var_), static_cast<size_t>(asl->i.n_con_),
            // the first objective is minimized or maximized (a feasibility problem has no objective)
            (0 < asl->i.n_obj_ && asl->i.objtype_[0] == 1) ? -1. : 1. /* optimization sense */,
            AMPLModel::lagrangian_sign_convention, 0),
         asl(std::move(asl)),
         objective_weights(static_cast<size_t>(this->asl->i.n_obj_), 0.),
         // compute sparsity pattern and number of nonzeros of Lagrangian Hessian
         number_asl_hessian_nonzeros(this->compute_lagrangian_hessian_sparsity()),
#ifdef _ASL_EW_
         workspace_pool(std::make_shared<AMPLWorkspacePool>(this->asl.get(), this->number_asl_hessian_nonzeros)),
#endif
         variables_lower_bounds(this->number_variables, -Inf),
         variables_upper_bounds(this->number_variables, Inf),
         constraints_lower_bounds(this->number_constraints, -Inf),
         constraints_upper_bounds(this->number_constraints, Inf),
         // AMPL orders the constraints based on the function type: nonlinear first (nlc of them), then linear
         linear_constraints(static_cast<size_t>(this->asl->i.nlc_), this->number_constraints),
         nonlinear_constraints(0, static_cast<size_t>(this->asl->i.nlc_)),
         // problem_type is computed based on number_asl_hessian_nonzeros and linear_constraints
         problem_type(this->determine_problem_type()) {
      // Jacobian storage: use goff fields of struct cgrad
      this->asl->i.congrd_mode = 2;

      // variables bounds
      if (this->asl->i.LUv_ != nullptr) {
         for (size_t variable_index: Range(this->number_variables)) {
            this->variables_lower_bounds[variable_index] = this->asl->i.LUv_[2*variable_index];
            this->variables_upper_bounds[variable_index] = this->asl->i.LUv_[2*variable_index + 1];
         }
      }

      // constraints bounds
      if (this->asl->i.LUrhs_ != nullptr) {
         for (size_t constraint_index: Range(this->number_constraints)) {
            this->constraints_lower_bounds[constraint_index] = this->asl->i.LUrhs_[2*constraint_index];
            this->constraints_upper_bounds[constraint_index] = this->asl->i.LUrhs_[2*constraint_index + 1];
         }
      }

      // partition equality/inequality constraints
      partition_constraints(this->equality_constraints, this->inequality_constraints);

      // Jacobian sparsity
      this->compute_jacobian_sparsity();
   }

   AMPLModel::~AMPLModel() = default;

   std::unique_ptr<EvaluationContext> AMPLModel::create_evaluation_context() const {
#ifdef _ASL_EW_
      return std::make_unique<AMPLEvaluationContext>(this->workspace_pool);
#else
      // the contexts have no state of their own
      return Model::create_evaluation_context();
#endif
   }

   size_t AMPLModel::number_evaluation_workspaces() const {
#ifdef _ASL_EW_
      return this->workspace_pool->number_workspaces();
#else
      return 1;
#endif
   }

   ProblemType AMPLModel::get_problem_type() const {
      return this->problem_type;
   }
   
   bool AMPLModel::has_jacobian_operator() const {
      return false;
   }

   bool AMPLModel::has_jacobian_transposed_operator() const {
      return false;
   }

   bool AMPLModel::has_hessian_operator() const {
      // The Hessian-vector products are computed at the correct point. With the classic ASL (a single evaluation workspace),
      // the first product at the current iterate after each evaluation at a trial iterate recomputes the function values
      // and partials there; the ASL2 (one evaluation workspace per context) recomputes nothing. Until the operator is
      // benchmarked against the explicit Hessian, we form the explicit Hessian with both libraries
      return false;
   }

   bool AMPLModel::has_hessian_matrix() const {
      return true;
   }

   double AMPLModel::evaluate_objective(const Vector<double>& x, EvaluationContext& context) const {
      fint error_flag = 0;
      // feasibility problem: zero objective
      if (this->objective_weights.empty()) {
         ++this->number_model_evaluations.objective;
         return 0.;
      }
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<FunctionEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());
      const double result = this->optimization_sense * this->asl->p.Objval(workspace, 0, x.data(), &error_flag);
      if (0 < error_flag) {
         throw FunctionEvaluationError();
      }
      ++this->number_model_evaluations.objective;
      return result;
   }

   void AMPLModel::evaluate_constraints(const Vector<double>& x, Vector<double>& constraints, EvaluationContext& context) const {
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<FunctionEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());
      fint error_flag = 0;
      this->asl->p.Conval(workspace, x.data(), constraints.data(), &error_flag);
      if (0 < error_flag) {
         throw FunctionEvaluationError();
      }
      ++this->number_model_evaluations.constraints;
   }

   // dense gradient
   void AMPLModel::evaluate_objective_gradient(const Vector<double>& x, Vector<double>& gradient, EvaluationContext& context) const {
      // feasibility problem: zero objective
      if (this->objective_weights.empty()) {
         gradient.fill(0.);
         ++this->number_model_evaluations.objective_gradient;
         return;
      }
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<GradientEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());
      fint error_flag = 0;
      this->asl->p.Objgrd(workspace, 0, x.data(), gradient.data(), &error_flag);
      if (0 < error_flag) {
         throw GradientEvaluationError();
      }
      if (this->optimization_sense != 1.) {
         gradient.scale(this->optimization_sense);
      }
      ++this->number_model_evaluations.objective_gradient;
   }

   View<const uno_int> AMPLModel::get_jacobian_row_indices() const {
      return this->jacobian_row_indices.view();
   }

   View<const uno_int> AMPLModel::get_jacobian_column_indices() const {
      return this->jacobian_column_indices.view();
   }

   void AMPLModel::compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const {
      const SputInfo* sparsity = hessian_sparsity(this->asl.get());
      const fint* asl_column_start = sparsity->hcolstarts;
      const fint* asl_row_index = sparsity->hrownos;
      size_t current_index = 0;
      for (size_t column_index: Range(this->number_variables)) {
         for (size_t nonzero_index: Range(static_cast<size_t>(asl_column_start[column_index]), static_cast<size_t>(asl_column_start[column_index + 1]))) {
            const uno_int row_index = static_cast<uno_int>(asl_row_index[nonzero_index]);
            row_indices[current_index] = row_index + solver_indexing;
            column_indices[current_index] = static_cast<uno_int>(column_index) + solver_indexing;
            ++current_index;
         }
      }
   }

   void AMPLModel::evaluate_jacobian(const Vector<double>& x, double* jacobian_values, EvaluationContext& context) const {
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<JacobianEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());
      fint error_flag = 0;
      this->asl->p.Jacval(workspace, x.data(), jacobian_values, &error_flag);
      if (0 < error_flag) {
         throw JacobianEvaluationError();
      }
      ++this->number_model_evaluations.jacobian;
   }

   void AMPLModel::evaluate_lagrangian_hessian(const Vector<double>& x, double objective_multiplier, const Vector<double>& multipliers,
         View<double> hessian_values, EvaluationContext& context) const {
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<HessianEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());
      fint error_flag = 0;
      this->asl->p.Sphese(workspace, nullptr, hessian_values.data(), -1,
         this->weighted_objectives(objective_multiplier), multipliers.data(), &error_flag);
      if (0 < error_flag) {
         throw HessianEvaluationError();
      }
      ++this->number_model_evaluations.hessian;
   }

   void AMPLModel::compute_jacobian_vector_product(const double* /*x*/, const double* /*vector*/, double* /*result*/,
         EvaluationContext& /*context*/) const {
      throw std::runtime_error("AMPLModel::compute_jacobian_vector_product not implemented");
   }

   void AMPLModel::compute_jacobian_transposed_vector_product(const double* /*x*/, const double* /*vector*/,
         double* /*result*/, EvaluationContext& /*context*/) const {
      throw std::runtime_error("AMPLModel::compute_jacobian_transposed_vector_product not implemented");
   }

   void AMPLModel::compute_hessian_vector_product(View<const double> x, View<const double> vector, double objective_multiplier,
         const Vector<double>& multipliers, View<double> result, EvaluationContext& context) const {
      Workspace* const workspace = evaluation_workspace(this->asl.get(), context);
      const KnownPointGuard<HessianEvaluationError> known_point_guard(this->asl.get(), workspace, x.data());

      // compute the Hessian-vector product
      fint error_flag = 0;
      this->asl->p.Hvcompe(workspace, result.data(), vector.data(), -1, this->weighted_objectives(objective_multiplier),
         multipliers.data(), &error_flag);
      if (0 < error_flag) {
         throw HessianEvaluationError();
      }
   }

   const std::vector<double>& AMPLModel::get_variables_lower_bounds() const {
      return this->variables_lower_bounds;
   }

   const std::vector<double>& AMPLModel::get_variables_upper_bounds() const {
      return this->variables_upper_bounds;
   }

   const std::vector<double>& AMPLModel::get_constraints_lower_bounds() const {
      return this->constraints_lower_bounds;
   }

   const std::vector<double>& AMPLModel::get_constraints_upper_bounds() const {
      return this->constraints_upper_bounds;
   }

   const std::vector<size_t>& AMPLModel::get_equality_constraints() const {
      return this->equality_constraints;
   }

   const std::vector<size_t>& AMPLModel::get_inequality_constraints() const {
      return this->inequality_constraints;
   }

   const Collection<size_t>& AMPLModel::get_linear_constraints() const {
      return this->linear_constraints;
   }

   const Collection<size_t>& AMPLModel::get_nonlinear_constraints() const {
      return this->nonlinear_constraints;
   }

   // initial primal point
   void AMPLModel::initial_primal_point(Vector<double>& x) const {
      assert(x.size() >= this->number_variables);
      std::copy_n(this->asl->i.X0_, this->number_variables, x.begin());
   }

   // initial dual point
   void AMPLModel::initial_dual_point(Vector<double>& multipliers) const {
      assert(multipliers.size() >= this->number_constraints);
      std::copy_n(this->asl->i.pi0_, this->number_constraints, multipliers.begin());
      // the initial duals are in the conventions of the duals returned to AMPL (see Uno::postprocess_multipliers_signs)
      if (this->has_opposite_multiplier_signs()) {
         for (size_t constraint_index: Range(this->number_constraints)) {
            multipliers[constraint_index] = -multipliers[constraint_index];
         }
      }
   }

   void AMPLModel::postprocess_solution(Iterate& /*iterate*/, Evaluations& /*evaluations*/) const {
      // do nothing
   }

   // AMPL solve result codes (solve_result_num): 0-99 solved, 100-199 solved?, 200-299 infeasible, 300-399 unbounded,
   // 400-499 limit, 500-599 failure
   int AMPLModel::ampl_solve_code(OptimizationStatus optimization_status, SolutionStatus solution_status) {
      switch (optimization_status) {
         case OptimizationStatus::ITERATION_LIMIT:
            return 400;
         case OptimizationStatus::TIME_LIMIT:
            return 401;
         case OptimizationStatus::USER_TERMINATION:
         case OptimizationStatus::USER_INTERRUPTION:
            return 402;
         case OptimizationStatus::EVALUATION_ERROR:
            return 500;
         case OptimizationStatus::ALGORITHMIC_ERROR:
            return 501;
         case OptimizationStatus::SUCCESS:
         case OptimizationStatus::STAGNATION:
            break;
      }
      switch (solution_status) {
         case SolutionStatus::FEASIBLE_KKT_POINT:
            return 0;
         case SolutionStatus::FEASIBLE_FJ_POINT: // stationary, without constraint qualification
         case SolutionStatus::FEASIBLE_SMALL_STEP:
            return 100;
         case SolutionStatus::INFEASIBLE_STATIONARY_POINT:
            return 200;
         case SolutionStatus::DIVERGING_ITERATE:
         case SolutionStatus::UNBOUNDED_OBJECTIVE:
            return 300;
         case SolutionStatus::INFEASIBLE_SMALL_STEP:
         case SolutionStatus::NOT_OPTIMAL:
            break;
      }
      return 502;
   }

   void AMPLModel::write_solution_to_file(Result& result) const {
      // write the primal-dual solution and status into a *.sol file
      this->asl->p.solve_code_ = AMPLModel::ampl_solve_code(result.optimization_status, result.solution_status);

      // include the bound duals in the .sol file, using suffixes
      SufDecl lower_bound_suffix{const_cast<char*>("lower_bound_duals"), nullptr, ASL_Sufkind_var | ASL_Sufkind_real, 0};
      SufDecl upper_bound_suffix{const_cast<char*>("upper_bound_duals"), nullptr, ASL_Sufkind_var | ASL_Sufkind_real, 0};
      std::array<SufDecl, 2> suffixes{lower_bound_suffix, upper_bound_suffix};
      suf_declare_ASL(this->asl.get(), suffixes.data(), suffixes.size());
      suf_rput_ASL(this->asl.get(), "lower_bound_duals", ASL_Sufkind_var, result.lower_bound_dual_solution.data());
      suf_rput_ASL(this->asl.get(), "upper_bound_duals", ASL_Sufkind_var, result.upper_bound_dual_solution.data());

      Option_Info option_info{};
      option_info.wantsol = 9; // write the solution without printing the message to stdout
      std::string message = "Uno ";
      message.append(Uno::current_version()).append(": ");
      // the optimization status when the solve did not succeed (e.g. "Stagnation: Feasible small step")
      if (result.optimization_status != OptimizationStatus::SUCCESS) {
         message.append(optimization_status_to_message(result.optimization_status)).append(": ");
      }
      message.append(solution_status_to_message(result.solution_status));

      // flip the signs of the constraint multipliers (different Lagrangian convention between ASL and Uno)
      Vector<double> ampl_dual_solution = -result.constraint_dual_solution;
      write_sol_ASL(this->asl.get(), message.data(), result.primal_solution.data(), ampl_dual_solution.data(), &option_info);
   }

   // writes a *.sol file without solution when the solve failed before Uno could return a result (e.g. an invalid option):
   // AMPL expects a *.sol file
   void AMPLModel::write_failure_to_file(const std::string& message) const {
      this->asl->p.solve_code_ = 503;
      Option_Info option_info{};
      option_info.wantsol = 9; // write the solution without printing the message to stdout
      std::string full_message = "Uno ";
      full_message.append(Uno::current_version()).append(": ").append(message);
      write_sol_ASL(this->asl.get(), full_message.data(), nullptr, nullptr, &option_info);
   }

   size_t AMPLModel::number_jacobian_nonzeros() const {
      return static_cast<size_t>(this->asl->i.nzc_);
   }

   size_t AMPLModel::number_hessian_nonzeros() const {
      return this->number_asl_hessian_nonzeros;
   }

   size_t AMPLModel::number_model_objective_evaluations() const {
      return this->number_model_evaluations.objective;
   }

   size_t AMPLModel::number_model_constraints_evaluations() const {
      return this->number_model_evaluations.constraints;
   }

   size_t AMPLModel::number_model_objective_gradient_evaluations() const {
      return this->number_model_evaluations.objective_gradient;
   }

   size_t AMPLModel::number_model_jacobian_evaluations() const {
      return this->number_model_evaluations.jacobian;
   }

   size_t AMPLModel::number_model_hessian_evaluations() const {
      return this->number_model_evaluations.hessian;
   }

   void AMPLModel::reset_number_evaluations() const {
      this->number_model_evaluations.reset();
   }

   // protected member functions

   // the weights of the objectives in the Lagrangian Hessian: the first objective has the objective multiplier (scaled by
   // the objective sign), the others are ignored. nullptr if the model has no objective (the Hessian of the constraints)
   double* AMPLModel::weighted_objectives(double objective_multiplier) const {
      if (this->objective_weights.empty()) {
         return nullptr;
      }
      this->objective_weights[0] = this->optimization_sense * objective_multiplier;
      return this->objective_weights.data();
   }

   void AMPLModel::compute_jacobian_sparsity() {
      this->jacobian_row_indices.resize(this->number_jacobian_nonzeros());
      this->jacobian_column_indices.resize(this->number_jacobian_nonzeros());

      for (size_t constraint_index: Range(this->number_constraints)) {
         cgrad* constraint_gradient = this->asl->i.Cgrad_[constraint_index];
         while (constraint_gradient != nullptr) {
            const int variable_index = constraint_gradient->varno;
            // at the moment, the Jacobian is stored column-wise (that is, ordered by variables)
            const size_t index = static_cast<size_t>(constraint_gradient->goff);
            this->jacobian_row_indices[index] = static_cast<uno_int>(constraint_index);
            this->jacobian_column_indices[index] = variable_index;
            constraint_gradient = constraint_gradient->next;
         }
      }
   }

   size_t AMPLModel::compute_lagrangian_hessian_sparsity() const {
      // compute the maximum number of nonzero elements, provided that all multipliers are non-zero
      // int (*Sphset) (ASL*, SputInfo**, int nobj, int ow, int y, int uptri);
      // store in lower-triangular part
      constexpr int triangular = 2;
      return static_cast<size_t>(this->asl->p.Sphset(default_workspace(this->asl.get()), nullptr, -1, 1, 1, triangular));
   }

   ProblemType AMPLModel::determine_problem_type() const {
      // in an LP, there are no Hessian terms and all the constraints are linear
      if (this->number_asl_hessian_nonzeros == 0 && this->linear_constraints.size() == this->number_constraints) {
         return ProblemType::LINEAR;
      }
      // as is, we cannot conclude whether the model is a QP (this requires extra work). We simply report an NLP
      else {
         return ProblemType::NONLINEAR;
      }
   }
} // namespace
