// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <utility>
#include <stdexcept>
#include <string>
#include "HessianSubproblemSolverJointFactory.hpp"
#include "HessianModel.hpp"
#include "ExactHessian.hpp"
#include "quasi_newton/inverse/InverseLBFGSHessian.hpp"
#include "quasi_newton/direct/LBFGSHessian.hpp"
#include "quasi_newton/direct/LSR1Hessian.hpp"
#include "IdentityHessian.hpp"
#include "ZeroHessian.hpp"
#include "ingredients/inertia_correction_strategies/InertiaCorrectionStrategy.hpp"
#include "ingredients/inertia_correction_strategies/InertiaCorrectionStrategyFactory.hpp"
#include "ingredients/subproblem_solvers/IQPSolver.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SubproblemSolverFactory.hpp"
#include "model/Model.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"
#include "tools/Exceptions.hpp"

namespace uno {
   namespace {
      // creates the subproblem solver, and checks that it can use the Hessian representation: a solver that requires an
      // explicit Hessian matrix (e.g. HiGHS) cannot use a Hessian model without one (e.g. the direct quasi-Newton models).
      // If the Hessian model was picked automatically (no Hessian provided), another QP solver that does not need the
      // matrix (BQPD) is used if available, and reported as an override; otherwise, the combination is rejected before the
      // first iteration
      // (templated on the Hessian model: the factory picks the subproblem solver from its concrete type, e.g. a low-rank
      // correction for the quasi-Newton models)
      template <typename ConcreteHessianModel>
      std::unique_ptr<SubproblemSolver> create_compatible_subproblem_solver(const ConcreteHessianModel& hessian_model,
            const Subproblem& subproblem, bool uses_trust_region, const Options& options, bool automatic_hessian_model,
            std::vector<OptionOverride>& option_overrides) {
         auto subproblem_solver = SubproblemSolverFactory::create(hessian_model, subproblem, uses_trust_region, options);
         // only the QP solvers are concerned: the linear solvers of the equality-constrained subproblems handle the
         // quasi-Newton models with a low-rank correction
         const bool is_qp_solver = (dynamic_cast<const IQPSolver*>(subproblem_solver.get()) != nullptr);
         if (!is_qp_solver || hessian_model.has_hessian_matrix() || !subproblem_solver->requires_hessian_matrix(subproblem)) {
            return subproblem_solver;
         }
         const std::string QP_solver = options.get_string("QP_solver");
         const bool is_bqpd_available = std::any_of(QPSolverFactory::available_solvers.begin(),
            QPSolverFactory::available_solvers.end(), [](const char* solver) { return std::string(solver) == "BQPD"; });
         if (automatic_hessian_model && is_bqpd_available && QP_solver != "BQPD") {
            Options compatible_options = options;
            compatible_options.set_string("QP_solver", "BQPD");
            subproblem_solver = SubproblemSolverFactory::create(hessian_model, subproblem, uses_trust_region,
               compatible_options);
            if (!subproblem_solver->requires_hessian_matrix(subproblem)) {
               WARNING << "The QP solver " << QP_solver << " requires an explicit Hessian matrix, which the " <<
                  hessian_model.name << " does not provide: using BQPD instead\n";
               option_overrides.emplace_back("QP_solver", QP_solver, "BQPD",
                  "explicit Hessian matrix required by " + QP_solver);
               return subproblem_solver;
            }
         }
         throw InvalidArgument("The subproblem solver (QP_solver = " + QP_solver + ") requires an explicit Hessian "
            "matrix, which the " + hessian_model.name + " does not provide. Provide the Lagrangian Hessian, or use a QP "
            "solver that only needs Hessian-vector products (QP_solver = BQPD)");
      }
   } // namespace

   Ingredients HessianSubproblemSolverJointFactory::create(const OptimizationProblem& problem, bool uses_trust_region,
         double objective_multiplier, const Options& options, std::vector<OptionOverride>& option_overrides) {
      const Model& model = problem.model;
      std::unique_ptr<InertiaCorrectionStrategy> inertia_correction_strategy = InertiaCorrectionStrategyFactory::create(options);
      const std::string& hessian_model_type = options.get_string("hessian_model");

      // first look at the problem type. If it is an LP, pick zero Hessian model
      if (model.get_problem_type() == ProblemType::LINEAR) {
         option_overrides.emplace_back("hessian_model", hessian_model_type, "zero", "LP");
         auto hessian_model = std::make_unique<ZeroHessian>(model.number_variables);
         Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
         auto subproblem_solver = SubproblemSolverFactory::create(*hessian_model, subproblem, uses_trust_region, options);
         return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
      }

      // then look at the option hessian_model
      // from now onwards, the problem is nonlinear (QP or NLP)
      bool default_to_lbfgs = false;
      std::string lbfgs_reason{};
      if (hessian_model_type == "exact") {
         if (model.has_hessian_matrix() || model.has_hessian_operator()) {
            auto hessian_model = std::make_unique<ExactHessian>(model);
            Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
            auto subproblem_solver = SubproblemSolverFactory::create(*hessian_model, subproblem, uses_trust_region, options);
            // a Hessian operator only is not enough if the subproblem solver needs the matrix (e.g. a direct linear
            // solver in the interior-point method): pick L-BFGS
            if (model.has_hessian_matrix() || !subproblem_solver->requires_hessian_matrix(subproblem)) {
               return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
            }
            default_to_lbfgs = true;
            lbfgs_reason = "only a Hessian operator available";
            WARNING << "Only a Hessian operator was provided, but the subproblem solver requires an explicit Hessian "
               "matrix, setting an L-BFGS Hessian instead\n";
         }
         else {
            // no Hessian (matrix or operator) is available: pick L-BFGS
            default_to_lbfgs = true;
            lbfgs_reason = "no Hessian available";
            WARNING << "An exact Hessian (matrix or operator) was not provided, setting an L-BFGS Hessian instead\n";
         }
      }

      if (hessian_model_type == "LBFGS" || default_to_lbfgs) {
         if (default_to_lbfgs) {
            option_overrides.emplace_back("hessian_model", hessian_model_type, "LBFGS", lbfgs_reason);
         }
         if (0 < model.number_constraints || model.has_bound_constraints() || uses_trust_region) { // constrained
            auto hessian_model = std::make_unique<LBFGSHessian>(model, objective_multiplier, options);
            Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
            auto subproblem_solver = create_compatible_subproblem_solver(*hessian_model, subproblem, uses_trust_region,
               options, default_to_lbfgs, option_overrides);
            return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
         }
         else { // unconstrained
            auto hessian_model = std::make_unique<InverseLBFGSHessian>(model, options);
            Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
            auto subproblem_solver = SubproblemSolverFactory::create(*hessian_model, subproblem, uses_trust_region, options);
            return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
         }
      }
      else if (hessian_model_type == "LSR1") {
         auto hessian_model = std::make_unique<LSR1Hessian>(model, objective_multiplier, options);
         Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
         auto subproblem_solver = create_compatible_subproblem_solver(*hessian_model, subproblem, uses_trust_region,
            options, false, option_overrides);
         return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
      }
      else if (hessian_model_type == "identity") {
         auto hessian_model = std::make_unique<IdentityHessian>(model.number_variables);
         Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
         auto subproblem_solver = SubproblemSolverFactory::create(*hessian_model, subproblem, uses_trust_region, options);
         return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
      }
      else if (hessian_model_type == "zero") {
         auto hessian_model = std::make_unique<ZeroHessian>(model.number_variables);
         Subproblem subproblem{problem, *hessian_model, *inertia_correction_strategy};
         auto subproblem_solver = SubproblemSolverFactory::create(*hessian_model, subproblem, uses_trust_region, options);
         return {std::move(inertia_correction_strategy), std::move(hessian_model), std::move(subproblem_solver)};
      }
      throw InvalidArgument("Hessian model " + hessian_model_type + " does not exist");
   }
} // namespace