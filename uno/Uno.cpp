// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include "Uno.hpp"
#include "optimization/Multipliers.hpp"
#include "tools/SolveDeadline.hpp"
#include "ingredients/constraint_relaxation_strategies/ConstraintRelaxationStrategyFactory.hpp"
#include "ingredients/globalization_mechanisms/GlobalizationMechanismFactory.hpp"
#include "ingredients/globalization_strategies/GlobalizationStrategyFactory.hpp"
#include "ingredients/hessian_models/HessianSubproblemSolverJointFactory.hpp"
#include "ingredients/inequality_handling_methods/InequalityHandlingMethodFactory.hpp"
#include "ingredients/inertia_correction_strategies/InertiaCorrectionStrategyFactory.hpp"
#include "ingredients/subproblem_solvers/QPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/LPSolverFactory.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "../interfaces/C/Uno_C_API.h"
#include "linear_algebra/Norm.hpp"
#include "linear_algebra/Vector.hpp"
#include "model/BoundRelaxedModel.hpp"
#include "model/Model.hpp"
#include "model/ModelReduction.hpp"
#include "model/ReducedModel.hpp"
#include "model/ScaledModel.hpp"
#include "optimization/EvaluationCache.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/UserTermination.hpp"
#include "optimization/InitialPointPerturbation.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationStatus.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "tools/InterruptHandler.hpp"
#include "tools/Logger.hpp"
#include "tools/SolveIdentifier.hpp"
#include "tools/Statistics.hpp"
#include "tools/Timer.hpp"
#include "tools/UserCallbacks.hpp"

namespace uno {
   namespace {
      // forwards the iterates to the user callbacks in the space of the user model: the iterate of the reformulated
      // problem is postprocessed (removal of the slacks and elastics, unscaling of the multipliers, expansion of the
      // reduced model) and the multipliers get the sign convention of the user, as in the Result.
      // Note: Model::postprocess_solution is therefore also called on intermediate (copied) iterates when the user
      // callbacks are active; with a reduced model, recovering the bound multipliers of the fixed variables evaluates
      // the Lagrangian gradient of the user model
      class UserSpaceCallbacks: public UserCallbacks {
      public:
         UserSpaceCallbacks(UserCallbacks& user_callbacks, const Model& user_model, const Model& model,
               const std::unique_ptr<GlobalizationMechanism>& globalization_mechanism):
               UserCallbacks(), user_callbacks(user_callbacks), user_model(user_model), model(model),
               globalization_mechanism(globalization_mechanism) { }

         void notify_acceptable_iterate(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier,
               double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) override {
            if (!this->user_callbacks.is_notification_active()) {
               return;
            }
            const Iterate& iterate = this->to_user_space(primals, multipliers, objective_multiplier);
            this->user_callbacks.notify_acceptable_iterate(iterate.primals, iterate.multipliers, objective_multiplier,
               primal_feasibility_residual, stationarity_residual, complementarity_residual);
         }

         bool termination(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier,
               double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) override {
            if (!this->user_callbacks.is_termination_active()) {
               return false;
            }
            const Iterate& iterate = this->to_user_space(primals, multipliers, objective_multiplier);
            return this->user_callbacks.termination(iterate.primals, iterate.multipliers, objective_multiplier,
               primal_feasibility_residual, stationarity_residual, complementarity_residual);
         }

         [[nodiscard]] bool is_active() const override {
            return this->user_callbacks.is_active();
         }

         [[nodiscard]] bool is_notification_active() const override {
            return this->user_callbacks.is_notification_active();
         }

         [[nodiscard]] bool is_termination_active() const override {
            return this->user_callbacks.is_termination_active();
         }

      private:
         UserCallbacks& user_callbacks;
         const Model& user_model;
         const Model& model;
         const std::unique_ptr<GlobalizationMechanism>& globalization_mechanism;
         Iterate buffer{};
         // the last mapped iterate (the notification and the termination check of an iterate map it once)
         Iterate last_mapped{};
         bool has_last_mapped{false};

         const Iterate& to_user_space(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier) {
            const auto equal = [](const Vector<double>& first, const Vector<double>& second) {
               return first.size() == second.size() && std::equal(first.begin(), first.end(), second.begin());
            };
            if (this->has_last_mapped && this->last_mapped.objective_multiplier == objective_multiplier &&
                  equal(this->last_mapped.primals, primals) &&
                  equal(this->last_mapped.multipliers.constraints, multipliers.constraints) &&
                  equal(this->last_mapped.multipliers.lower_bounds, multipliers.lower_bounds) &&
                  equal(this->last_mapped.multipliers.upper_bounds, multipliers.upper_bounds)) {
               return this->buffer;
            }
            this->has_last_mapped = false;
            this->buffer.set_dimensions(primals.size(), multipliers.constraints.size());
            this->buffer.primals = primals;
            this->buffer.multipliers = multipliers;
            this->buffer.objective_multiplier = objective_multiplier;
            // no cached function values: the postprocessing only maps the primal-dual iterate
            Evaluations evaluations(this->model);
            if (this->globalization_mechanism != nullptr) {
               this->globalization_mechanism->postprocess_solution(this->buffer, evaluations);
            }
            else {
               this->model.postprocess_solution(this->buffer, evaluations);
            }
            // same sign convention as in Uno::postprocess_multipliers_signs
            if (this->user_model.has_opposite_multiplier_signs()) {
               this->buffer.multipliers.constraints.scale(-1.);
               this->buffer.multipliers.lower_bounds.scale(-1.);
               this->buffer.multipliers.upper_bounds.scale(-1.);
            }
            // the mapping succeeded: remember the iterate
            this->last_mapped.set_dimensions(primals.size(), multipliers.constraints.size());
            this->last_mapped.primals = primals;
            this->last_mapped.multipliers = multipliers;
            this->last_mapped.objective_multiplier = objective_multiplier;
            this->has_last_mapped = true;
            return this->buffer;
         }
      };
   } // namespace

   // solve without user callbacks
   Result Uno::solve(const Model& model, const Options& options) {
      // pass user callbacks that do nothing
      NoUserCallbacks user_callbacks{};
      return this->solve(model, options, user_callbacks);
   }

   // solve with user callbacks
   Result Uno::solve(const Model& model, const Options& options, UserCallbacks& user_callbacks) {
      // identifies this solve on the current thread (e.g. for the warm starts of BQPD), also when it is nested in a
      // callback of another solve
      const SolveIdentifier solve_identifier{};
      DISCRETE << "Model " << model.name << " has " << model.number_variables <<
         " variables, " << model.number_constraints << " constraints (" << model.get_equality_constraints().size() <<
         " equality, " << model.get_inequality_constraints().size() << " inequality)\n";
      DISCRETE << "Problem class: " << to_string(model.get_problem_type()) << '\n';

      // the whole solve lifecycle (reformulations of the model included) is guarded: an error is reported in the Result
      try {
         // eliminate the fixed variables. A removed constraint may not hide a violation that the solver would reject (the
         // function scaling only shrinks the constraints)
         ModelReduction reduction = ModelReduction::detect(model, 0.1 * options.get_double("primal_tolerance"));
         // as in uno_solve, the evaluations of the preprocessing are not counted
         model.reset_number_evaluations();
         if (reduction.is_trivial()) {
            return this->reformulate_and_solve(model, model, options, user_callbacks);
         }
         const ReducedModel reduced_model(model, std::move(reduction));
         if (reduced_model.number_variables == 0) {
            return this->evaluate_single_point(model, reduced_model, options);
         }
         return this->reformulate_and_solve(model, reduced_model, options, user_callbacks);
      }
      catch (const UserTermination& e) {
         DISCRETE << e.what() << '\n';
         return this->create_failure_result(model, OptimizationStatus::USER_TERMINATION, options.get_bool("print_solution"));
      }
      catch (const EvaluationError& e) {
         DISCRETE << "An evaluation error occurred: " << e.what() << '\n';
         return this->create_failure_result(model, OptimizationStatus::EVALUATION_ERROR, options.get_bool("print_solution"));
      }
      catch (const std::exception& e) {
         DISCRETE << "An error occurred: " << e.what() << '\n';
         return this->create_failure_result(model, OptimizationStatus::ALGORITHMIC_ERROR, options.get_bool("print_solution"));
      }
   }

   // user_model is the original model provided by the user, model is the possibly reduced model
   Result Uno::reformulate_and_solve(const Model& user_model, const Model& model, const Options& options,
         UserCallbacks& user_callbacks) {
      // the functions are scaled at the initial point
      Vector<double> initial_primals(model.number_variables);
      model.initial_primal_point(initial_primals);

      // reformulate the model if:
      // - the user wants an interior-point method with log barrier function
      // - the model has bound constraints or inequality constraints
      if (options.get_string("inequality_handling_method") == "interior_point" && options.get_string("barrier_function") == "log" &&
            (model.has_bound_constraints() || model.has_inequality_constraints())) {
         // slightly relax the bound constraints. As in IPOPT, the original (unscaled) bounds are relaxed: relaxing the
         // scaled bounds would allow violations of the original constraints of up to relaxation/constraint scaling
         const BoundRelaxedModel bound_relaxed_model(model, options);
         const ScaledModel scaled_model(bound_relaxed_model, initial_primals, options);
         return uno_solve(user_model, scaled_model, options, user_callbacks);
      }
      const ScaledModel scaled_model(model, initial_primals, options);
      return uno_solve(user_model, scaled_model, options, user_callbacks);
   }

   // whether all the multipliers are available
   bool Uno::are_multipliers_finite(const Multipliers& multipliers) {
      const auto is_finite_vector = [](const Vector<double>& vector) {
         return std::all_of(vector.begin(), vector.end(), [](double value) { return std::isfinite(value); });
      };
      return is_finite_vector(multipliers.constraints) && is_finite_vector(multipliers.lower_bounds) &&
         is_finite_vector(multipliers.upper_bounds);
   }

   // all the variables were eliminated: the only point is a KKT point iff the remaining constraints are satisfied (their
   // multipliers are 0, and the bound multipliers of the fixed variables absorb the stationarity)
   Result Uno::evaluate_single_point(const Model& user_model, const Model& model, const Options& options) {
      this->globalization_mechanism.reset();
      this->method_description = "preprocessing (all variables eliminated)";
      Timers timers;
      timers.solve.start();
      Iterate iterate(0, model.number_constraints);
      Evaluations evaluations(model);
      OptimizationStatus optimization_status = OptimizationStatus::SUCCESS;
      try {
         evaluations.evaluate_constraints(model, iterate.primals);
         // the removed constraints count as well: their violations may add up in the residual norm
         const Norm residual_norm = norm_from_string(options.get_string("residual_norm"));
         iterate.scaled_residuals.primal_infeasibility = norm_of_concatenation(residual_norm,
            model.constraint_violation(evaluations.constraints, residual_norm),
            model.removed_constraints_violation(residual_norm));
         iterate.scaled_residuals.stationarity = iterate.scaled_residuals.complementarity = 0.;
         iterate.status = (iterate.scaled_residuals.primal_infeasibility <= options.get_double("primal_tolerance")) ?
            SolutionStatus::FEASIBLE_KKT_POINT : SolutionStatus::INFEASIBLE_STATIONARY_POINT;
      }
      catch (const EvaluationError& error) {
         DISCRETE << error.what() << '\n';
         optimization_status = OptimizationStatus::EVALUATION_ERROR;
      }
      if (!this->postprocess_solution(user_model, model, iterate, evaluations)) {
         if (optimization_status == OptimizationStatus::SUCCESS) {
            optimization_status = OptimizationStatus::EVALUATION_ERROR;
         }
         // the stationarity relies on the recovered multipliers of the fixed variables
         if (!are_multipliers_finite(iterate.multipliers)) {
            iterate.scaled_residuals.stationarity = std::numeric_limits<double>::quiet_NaN();
         }
      }
      timers.solve.stop();
      Result result = this->create_result(user_model, optimization_status, std::move(iterate), std::move(evaluations), 0,
         timers, {});
      postprocess_multipliers_signs(user_model, result);
      this->print_optimization_summary(result, options.get_bool("print_solution"));
      return result;
   }

   // result of a solve that failed outside the optimization loop: no iterate is available
   Result Uno::create_failure_result(const Model& model, OptimizationStatus optimization_status, bool print_solution) {
      this->globalization_mechanism.reset();
      this->method_description = "strategy combination not initialized";
      Iterate iterate(model.number_variables, model.number_constraints);
      Evaluations evaluations(model);
      evaluations.objective = std::numeric_limits<double>::quiet_NaN();
      evaluations.constraints.fill(std::numeric_limits<double>::quiet_NaN());
      Result result = this->create_result(model, optimization_status, std::move(iterate), std::move(evaluations), 0,
         Timers{}, {});
      this->print_optimization_summary(result, print_solution);
      return result;
   }

   // protected solve function
   // user_model is the original model provided by the user, model is the possibly reformulated model (function scaling,
   // relaxed bounds)
   Result Uno::uno_solve(const Model& user_model, const Model& model, const Options& options, UserCallbacks& callbacks) {
      // a Ctrl+C interrupts the solve, unless the host handles SIGINT itself (handle_interrupts = false)
      const bool handle_interrupts = options.get_bool("handle_interrupts");
      std::optional<InterruptGuard> interrupt_guard{};
      if (handle_interrupts) {
         interrupt_guard.emplace();
      }
      // the user callbacks receive the iterates in the space of the user model
      UserSpaceCallbacks user_callbacks(callbacks, user_model, model, this->globalization_mechanism);
      // drop the ingredients of a previous solve: they must not postprocess the iterate of this solve
      this->globalization_mechanism.reset();
      // the ingredients hold evaluations (e.g. the watchdog iterate of the line search) whose evaluation contexts must be
      // destroyed before the solve returns (see EvaluationContext): the ingredients are destroyed on every exit path
      struct IngredientsReset {
         std::unique_ptr<GlobalizationMechanism>& globalization_mechanism;
         ~IngredientsReset() { this->globalization_mechanism.reset(); }
      } ingredients_reset{this->globalization_mechanism};
      this->method_description = "strategy combination not initialized";
      Statistics statistics = create_statistics(model, options.get_bool("print_extended_statistics"));
      statistics.timers.solve.start();
      // the retry loops inside an iteration check the time limit and the interruptions as well
      const SolveDeadline deadline(statistics.timers.solve, options.get_double("time_limit"), handle_interrupts);

      // initialize initial primal and dual points
      Iterate current_iterate(model.number_variables, model.number_constraints);
      model.initial_primal_point(current_iterate.primals);
      model.initial_dual_point(current_iterate.multipliers.constraints);
      model.reset_number_evaluations();
      EvaluationCache evaluation_cache{model};

      bool termination = false;
      OptimizationStatus optimization_status = OptimizationStatus::SUCCESS;

      // initialize the strategies and generate the initial iterate
      std::vector<OptionOverride> option_overrides;
      // linear_solver has no default value: the default linear solver is picked now that all the options are known (e.g.
      // libhsl_path). It is reported as an override, so that the interfaces return it after the solve
      if (!options.contains("linear_solver")) {
         try {
            if (const std::optional<std::string> linear_solver = SymmetricIndefiniteLinearSolverFactory::default_solver(options)) {
               option_overrides.emplace_back("linear_solver", std::nullopt, *linear_solver, "default linear solver");
            }
         }
         catch (const std::exception&) {
            // e.g. libhsl_path cannot be loaded: the error is raised if the ingredients create a linear solver
         }
      }
      const size_t max_iterations = options.get_unsigned_int("max_iterations"); // maximum number of iterations
      if (max_iterations == 0) {
         termination = true;
         optimization_status = OptimizationStatus::ITERATION_LIMIT;
      }
      else {
         const std::optional<OptimizationStatus> initialization_failure = this->initialize(statistics, model,
            current_iterate, evaluation_cache, options, option_overrides);
         if (initialization_failure.has_value()) {
            termination = true;
            optimization_status = *initialization_failure;
         }
      }

      // outer loop: compute a sequence of accepted iterates
      size_t major_iterations = 0;
      // allocate the trial iterate once and for all
      Iterate trial_iterate(current_iterate);
      const double time_limit = options.get_double("time_limit"); // solve time limit (can be inf)
      WarmstartInformation warmstart_information{};
      warmstart_information.whole_problem_changed();
      try {
         while (!termination) {
            ++major_iterations;
            statistics.iteration = major_iterations;
            statistics.start_new_line();
            statistics.set("Iter", major_iterations);
            DEBUG << "\n### Outer iteration " << major_iterations << '\n';

            // compute an acceptable iterate by solving a subproblem at the current point
            warmstart_information.iterate_changed();
            this->globalization_mechanism->compute_next_iterate(statistics, model, current_iterate, trial_iterate,
               evaluation_cache, warmstart_information, user_callbacks);
            // stop when the same iterate is repeated (e.g. the tolerances cannot be reached)
            this->globalization_mechanism->detect_stagnation(model, current_iterate, trial_iterate,
               evaluation_cache.trial_evaluations);
            termination = check_termination(trial_iterate, major_iterations, max_iterations,
               statistics.timers.solve.get_elapsed_time(), time_limit, handle_interrupts && InterruptGuard::interrupt_requested(),
               optimization_status, user_callbacks);

            // the trial iterate becomes the current iterate for the next iteration
            std::swap(current_iterate, trial_iterate);
            std::swap(evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations);
         }
      }
      // a user callback requested the termination: return the last accepted iterate
      catch (const UserTermination& exception) {
         statistics.start_new_line();
         statistics.set("Status", "user termination");
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) statistics.print_current_line();
         DEBUG << exception.what() << '\n';
         optimization_status = OptimizationStatus::USER_TERMINATION;
      }
      // the time limit was reached (or an interruption requested) inside an iteration: return the last accepted iterate
      catch (const SolveInterruption& exception) {
         statistics.start_new_line();
         statistics.set("Status", (exception.status == OptimizationStatus::TIME_LIMIT) ? "time limit" : "interrupted");
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) statistics.print_current_line();
         DEBUG << exception.what() << '\n';
         optimization_status = exception.status;
      }
      // catch errors during the optimization process
      catch (std::exception& exception) {
         statistics.start_new_line();
         statistics.set("Status", exception.what());
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) statistics.print_current_line();
         DEBUG << exception.what() << '\n';
         optimization_status = OptimizationStatus::ALGORITHMIC_ERROR;
      }

      // after a termination request, the user functions are not called again
      const bool valid_final_evaluations = this->postprocess_solution(user_model, model, current_iterate,
         evaluation_cache.current_evaluations, optimization_status != OptimizationStatus::USER_TERMINATION);
      // a successful (or stagnating) solve whose function values could not be evaluated at the final iterate is an
      // evaluation error
      if (!valid_final_evaluations && (optimization_status == OptimizationStatus::SUCCESS ||
            optimization_status == OptimizationStatus::STAGNATION)) {
         optimization_status = OptimizationStatus::EVALUATION_ERROR;
      }
      statistics.timers.solve.stop();
      Result result = this->create_result(user_model, optimization_status, std::move(current_iterate),
         std::move(evaluation_cache.current_evaluations), major_iterations, statistics.timers, std::move(option_overrides));
      postprocess_multipliers_signs(user_model, result);
      this->print_optimization_summary(result, options.get_bool("print_solution"));
      return result;
   }
   
   std::string Uno::current_version() {
      return std::to_string(UNO_VERSION_MAJOR) + "." + std::to_string(UNO_VERSION_MINOR) + "." + std::to_string(UNO_VERSION_PATCH);
   }
   
   void Uno::print_available_strategies(const Options& user_options) {
      // computed first: if libhsl_path cannot be loaded, nothing is printed
      const std::vector<std::string> inequality_handling_methods = InequalityHandlingMethodFactory::available_strategies(user_options);
      const std::vector<std::string> linear_solvers = SymmetricIndefiniteLinearSolverFactory::available_solvers(user_options);
      std::cout << "Available Uno strategies:\n";
      std::cout << "- Constraint relaxation strategies: " << join(ConstraintRelaxationStrategyFactory::available_strategies, ", ") << '\n';
      std::cout << "- Globalization mechanisms: " << join(GlobalizationMechanismFactory::available_strategies, ", ") << '\n';
      std::cout << "- Globalization strategies: " << join(GlobalizationStrategyFactory::available_strategies, ", ") << '\n';
      std::cout << "- Inequality handling methods: " << join(inequality_handling_methods, ", ") << '\n';
      std::cout << "- Hessian models: " << join(HessianSubproblemSolverJointFactory::available_strategies, ", ") << '\n';
      std::cout << "- Inertia correction strategies: " << join(InertiaCorrectionStrategyFactory::available_strategies, ", ") << '\n';
      std::cout << "- QP solvers: " << join(QPSolverFactory::available_solvers, ", ") << '\n';
      std::cout << "- LP solvers: " << join(LPSolverFactory::available_solvers, ", ") << '\n';
      std::cout << "- Linear solvers: " << join(linear_solvers, ", ") << '\n';
      std::cout << "- Presets: auto, filtersqp, filterslp, funnelsqp, ipopt\n";
   }

   const std::string& Uno::get_method_description() const {
      return this->method_description;
   }

   // if the functions cannot be evaluated at the initial point, retry from deterministic perturbations of increasing
   // magnitude (relative 1e-8, 1e-6, 1e-4, ...) of the initial point
   std::optional<OptimizationStatus> Uno::initialize(Statistics& statistics, const Model& model, Iterate& current_iterate,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) {
      const size_t max_attempts = options.get_unsigned_int("initial_point_perturbation_attempts");
      const std::vector<OptionOverride> initial_option_overrides = option_overrides;
      double relative_magnitude = 1e-8;
      for (size_t attempt = 0;; ++attempt) {
         const std::optional<OptimizationStatus> status = this->initialize_once(statistics, model, current_iterate,
            evaluation_cache, options, option_overrides);
         if (status != OptimizationStatus::EVALUATION_ERROR || attempt == max_attempts) {
            return status;
         }
         // the ingredients were discarded and the iterate was reset to the (projected) initial point: perturb it
         perturb_point(current_iterate.primals, model.get_variables_lower_bounds(), model.get_variables_upper_bounds(),
            relative_magnitude);
         DISCRETE << "Retrying from a perturbation (relative magnitude " << relative_magnitude << ") of the initial point\n";
         relative_magnitude *= 100.;
         option_overrides = initial_option_overrides;
      }
   }

   std::optional<OptimizationStatus> Uno::initialize_once(Statistics& statistics, const Model& model, Iterate& current_iterate,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) {
      try {
         statistics.start_new_line();
         statistics.set("Iter", 0);
         statistics.set("Status", "initial point");

         model.project_onto_variable_bounds(current_iterate.primals);

         // set the ingredients based on the user-defined options
         this->globalization_mechanism = GlobalizationMechanismFactory::create(model, options, option_overrides);
         if (this->globalization_mechanism == nullptr) {
            throw std::runtime_error("The ingredients could not be initialized");
         }
         this->globalization_mechanism->initialize(statistics, model, current_iterate, evaluation_cache, options,
            option_overrides);
         this->method_description = this->globalization_mechanism->get_name();

         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) {
            statistics.print_header();
            statistics.print_current_line();
         }
         return std::nullopt;
      }
      // a user callback requested the termination during the initialization
      catch (const UserTermination& e) {
         DISCRETE << e.what() << '\n';
         this->discard_ingredients(model, current_iterate, evaluation_cache);
         return OptimizationStatus::USER_TERMINATION;
      }
      // the time limit was reached (or an interruption requested) during the initialization
      catch (const SolveInterruption& e) {
         DISCRETE << e.what() << '\n';
         this->discard_ingredients(model, current_iterate, evaluation_cache);
         return e.status;
      }
      // the functions could not be evaluated at the initial iterate
      catch (const EvaluationError& e) {
         DISCRETE << "An evaluation error occurred at the initial iterate: " << e.what() << '\n';
         this->discard_ingredients(model, current_iterate, evaluation_cache);
         return OptimizationStatus::EVALUATION_ERROR;
      }
      // the ingredients could not be created or initialized (invalid option, unavailable solver, ...)
      catch (const std::exception& e) {
         DISCRETE << "An error occurred during the initialization: " << e.what() << '\n';
         this->discard_ingredients(model, current_iterate, evaluation_cache);
         return OptimizationStatus::ALGORITHMIC_ERROR;
      }
   }

   // after a failed initialization, the ingredients may be partially constructed (e.g. a constraint relaxation strategy
   // without inequality handling method) and the iterate may have been reformulated (slacks, fixed variables, ...):
   // discard both, so that the result is the projected initial point of the model
   void Uno::discard_ingredients(const Model& model, Iterate& current_iterate, EvaluationCache& evaluation_cache) {
      this->globalization_mechanism.reset();
      this->method_description = "strategy combination not initialized";
      current_iterate = Iterate(model.number_variables, model.number_constraints);
      model.initial_primal_point(current_iterate.primals);
      model.project_onto_variable_bounds(current_iterate.primals);
      model.initial_dual_point(current_iterate.multipliers.constraints);
      evaluation_cache.current_evaluations.reset();
      evaluation_cache.trial_evaluations.reset();
   }

   Statistics Uno::create_statistics(const Model& model, bool print_extended_statistics) {
      Statistics statistics{print_extended_statistics};
      statistics.add_column("Iter", Statistics::int_width + 1, 3);
      statistics.add_column("||Step||", Statistics::double_width + 1, 2, /* is_extended = */ true);
      statistics.add_column("Objective", Statistics::double_width + 3, 4);
      if (model.is_constrained()) {
         statistics.add_column("Infeas", Statistics::double_width, 2);
      }
      statistics.add_column("Statio", Statistics::double_width + 1, 3);
      statistics.add_column("Compl", Statistics::double_width + 1, 3);
      statistics.add_column("Status", Statistics::string_width, 3);
      statistics.add_column("Time", Statistics::int_width + 2, 3);
      return statistics;
   }

   bool Uno::check_termination(const Iterate& trial_iterate, size_t iteration, size_t max_iterations, double current_time,
         double time_limit, bool user_interruption, OptimizationStatus& optimization_status, UserCallbacks& user_callbacks) {
      if (trial_iterate.status != SolutionStatus::NOT_OPTIMAL) {
         // a small step (stagnation) does not certify a solution
         if (trial_iterate.status == SolutionStatus::FEASIBLE_SMALL_STEP ||
               trial_iterate.status == SolutionStatus::INFEASIBLE_SMALL_STEP) {
            optimization_status = OptimizationStatus::STAGNATION;
         }
         return true;
      }
      else if (max_iterations <= iteration) {
         optimization_status = OptimizationStatus::ITERATION_LIMIT;
         return true;
      }
      else if (time_limit <= current_time) {
         optimization_status = OptimizationStatus::TIME_LIMIT;
         return true;
      }
      else if (user_callbacks.termination(trial_iterate.primals, trial_iterate.multipliers, trial_iterate.objective_multiplier,
            trial_iterate.scaled_residuals.primal_infeasibility, trial_iterate.scaled_residuals.stationarity,
            trial_iterate.scaled_residuals.complementarity)) {
         optimization_status = OptimizationStatus::USER_TERMINATION;
         return true;
      }
      else if (user_interruption) {
         optimization_status = OptimizationStatus::USER_INTERRUPTION;
         return true;
      }
      return false;
   }

   // returns false if the objective or the constraints could not be evaluated at the final iterate. In that case, the
   // corresponding values are set to NaN, so that stale or partially written values are never returned. If
   // call_user_functions is false (after a termination request), the values that are not cached are not evaluated
   bool Uno::postprocess_solution(const Model& user_model, const Model& model, Iterate& iterate, Evaluations& evaluations,
         bool call_user_functions) const {
      // 1. primal-dual postprocessing only (unscaling of the multipliers, removal of slacks, expansion of the reduced
      // model, ...). Without ingredients (e.g. max_iterations = 0), the iterate lives in the space of the model. After a
      // termination request, the postprocessing must not call the user functions either
      evaluations.may_call_user_functions = call_user_functions;
      if (this->globalization_mechanism != nullptr) {
         this->globalization_mechanism->postprocess_solution(iterate, evaluations);
      }
      else {
         model.postprocess_solution(iterate, evaluations);
      }
      // 2. function values of the original model at the final primals. The postprocessing chain has either converted
      // the cached values to the units of the original model (ScaledModel) or invalidated them (e.g. snapped fixed
      // variables): only the invalidated values are evaluated, so that the user functions are not called again needlessly
      // a termination request during the postprocessing
      call_user_functions = call_user_functions && evaluations.may_call_user_functions;
      // multipliers that could not be recovered (e.g. those of the fixed variables) are unavailable (NaN): the solution
      // cannot be certified
      bool valid_evaluations = are_multipliers_finite(iterate.multipliers);
      const auto invalidate_objective = [&]() {
         evaluations.objective = std::numeric_limits<double>::quiet_NaN();
         evaluations.is_objective_computed = false;
         valid_evaluations = false;
      };
      const auto invalidate_constraints = [&]() {
         // the constraint vector may be stale or partially written
         evaluations.constraints.fill(std::numeric_limits<double>::quiet_NaN());
         evaluations.are_constraints_computed = false;
         valid_evaluations = false;
      };
      if (!call_user_functions) {
         if (!evaluations.is_objective_computed) {
            invalidate_objective();
         }
         if (!evaluations.are_constraints_computed && 0 < user_model.number_constraints) {
            invalidate_constraints();
         }
      }
      else {
         try {
            evaluations.evaluate_objective(user_model, iterate.primals);
         }
         // the run is over: a termination request only means that the value is not available
         catch (const UserTermination& e) {
            DISCRETE  << "The objective could not be evaluated at the final iterate: " << e.what()  << '\n';
            invalidate_objective();
         }
         catch (const std::exception& e) {
            DISCRETE  << "The objective could not be evaluated at the final iterate: " << e.what()  << '\n';
            invalidate_objective();
         }
         try {
            evaluations.evaluate_constraints(user_model, iterate.primals);
         }
         catch (const UserTermination& e) {
            DISCRETE  << "The constraints could not be evaluated at the final iterate: " << e.what()  << '\n';
            invalidate_constraints();
         }
         catch (const std::exception& e) {
            DISCRETE  << "The constraints could not be evaluated at the final iterate: " << e.what()  << '\n';
            invalidate_constraints();
         }
      }
      DEBUG2 << "Final iterate:\n" << iterate;
      return valid_evaluations;
   }

   Result Uno::create_result(const Model& model, OptimizationStatus optimization_status, Iterate&& solution,
         Evaluations&& evaluations, size_t major_iterations, const Timers& timers, std::vector<OptionOverride>&& option_overrides) const {
      const size_t number_subproblems_solved = (this->globalization_mechanism != nullptr) ?
         this->globalization_mechanism->get_number_subproblems_solved() : 0;
      return {model.number_variables, model.number_constraints, model.base_indexing, optimization_status, solution.status,
         evaluations.objective, solution.scaled_residuals.primal_infeasibility, solution.scaled_residuals.stationarity,
         solution.scaled_residuals.complementarity, std::move(solution.primals), std::move(solution.multipliers.constraints),
         std::move(solution.multipliers.lower_bounds), std::move(solution.multipliers.upper_bounds),
         std::move(evaluations.constraints), major_iterations, timers, model.number_model_objective_evaluations(),
         model.number_model_constraints_evaluations(), model.number_model_objective_gradient_evaluations(),
         model.number_model_jacobian_evaluations(), model.number_model_hessian_evaluations(), number_subproblems_solved,
         std::move(option_overrides)};
   }

   // flip the signs of the multipliers, depending on what the sign convention of the Lagrangian is, and whether
   // we maximize
   void Uno::postprocess_multipliers_signs(const Model& model, Result& result) {
      if (model.has_opposite_multiplier_signs()) {
         result.constraint_dual_solution.scale(-1.);
         result.lower_bound_dual_solution.scale(-1.);
         result.upper_bound_dual_solution.scale(-1.);
      }
      result.solution_objective *= model.optimization_sense;
   }

   void Uno::print_optimization_summary(const Result& result, bool print_solution) const {
      DISCRETE << "\nUno " << current_version() << " (" << this->method_description << ")\n";
      DISCRETE << Timer::get_current_date() << "\n\n";
      result.print(print_solution);
   }
} // namespace
