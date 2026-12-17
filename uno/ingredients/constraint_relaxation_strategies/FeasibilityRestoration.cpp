// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cassert>
#include <functional>
#include <utility>
#include "FeasibilityRestoration.hpp"
#include "TrialBoundRelaxations.hpp"
#include "tools/Infinity.hpp"
#include "tools/Symbols.hpp"
#include "relaxed_problems/l1RelaxedProblem.hpp"
#include "ingredients/globalization_strategies/GlobalizationStrategy.hpp"
#include "ingredients/globalization_strategies/GlobalizationStrategyFactory.hpp"
#include "ingredients/hessian_models/HessianModel.hpp"
#include "ingredients/inequality_handling_methods/InequalityHandlingMethod.hpp"
#include "ingredients/inequality_handling_methods/InequalityHandlingMethodFactory.hpp"
#include "linear_algebra/View.hpp"
#include "model/Model.hpp"
#include "optimization/Direction.hpp"
#include "optimization/EvaluationCache.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "options/Options.hpp"
#include "symbolic/ScalarMultiple.hpp"
#include "symbolic/Sum.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"
#include "tools/UserCallbacks.hpp"

namespace uno {
   FeasibilityRestoration::FeasibilityRestoration(const Model& model, bool use_trust_region, const Options& options,
      std::vector<OptionOverride>& option_overrides) :
         ConstraintRelaxationStrategy(options),
         optimality("optimality", "OPT", model, options.get_double("residual_scaling_threshold")),
         // relax nonlinear constraints + linear constraints in the presence of a trust region
         feasibility("feasibility", "FEAS", model, 0., options.get_double("l1_constraint_violation_coefficient"),
            use_trust_region, options.get_bool("use_proximal_term"), options.get_double("residual_scaling_threshold")),
         linear_feasibility_tolerance(options.get_double("primal_tolerance")),
         switch_to_optimality_requires_linearized_feasibility(options.get_bool("switch_to_optimality_requires_linearized_feasibility")),
         least_squares_multipliers_max_norm(options.get_double("least_squares_multipliers_max_norm")),
         bound_multiplier_max_norm(options.get_double("bound_multiplier_max_norm")),
         soft_restoration_error_reduction_factor(options.get_double("LS_soft_restoration_error_reduction_factor")),
         constraints_buffer(model.number_constraints) {
      this->optimality.globalization_strategy = GlobalizationStrategyFactory::create(model, options, option_overrides);
      this->feasibility.globalization_strategy = GlobalizationStrategyFactory::create(model,
         FeasibilityRestoration::restoration_globalization_options(options), option_overrides);
   }

   // the restoration phase does not raise the infeasibility upper bound of its filter: the elastic variables absorb the
   // violation of the relaxed constraints, so that a step limited by the upper bound does not signal a too tight bound,
   // but a step that would increase the residuals of the restoration problem by orders of magnitude. Raising it lets the
   // restoration iterates run away (CUTE polak3, preset ipopt)
   Options FeasibilityRestoration::restoration_globalization_options(const Options& options) {
      Options restoration_options = options;
      restoration_options.set_integer("filter_ubd_raise_trigger", 0);
      return restoration_options;
   }

   FeasibilityRestoration::~FeasibilityRestoration() = default;

   void FeasibilityRestoration::initialize(Statistics& statistics, Iterate& initial_iterate, bool uses_trust_region,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) {
      this->initial_point.resize(this->optimality.problem.number_variables);

      // reformulation of the original problem and the feasibility problem
      INFO << "- Allocating optimality (original) method: ";
      this->optimality.inequality_handling_method = InequalityHandlingMethodFactory::create(this->optimality.problem,
         uses_trust_region, 1., options, option_overrides);
      this->optimality.inequality_handling_method->initialize_memory();
      INFO << "- Allocating feasibility method: ";
      this->feasibility.inequality_handling_method = InequalityHandlingMethodFactory::create(this->feasibility.problem,
         uses_trust_region, 0., options, option_overrides);
      INFO << '\n';

      // initial iterate
      this->optimality.inequality_handling_method->create_initial_iterate(initial_iterate, evaluation_cache.current_evaluations,
         this->least_squares_multipliers_max_norm);
      const auto& reformulated_problem = this->optimality.inequality_handling_method->reformulated_problem();
      reformulated_problem.evaluate_progress_measures(initial_iterate, evaluation_cache.current_evaluations, this->progress_norm);
      compute_residuals(reformulated_problem, initial_iterate, evaluation_cache.current_evaluations);
      this->optimality.globalization_strategy->initialize(statistics, initial_iterate);

      this->pre_restoration_primals.resize(reformulated_problem.number_variables);
      this->feasibility.problem.set_proximal_center(this->pre_restoration_primals.view());

      // statistics
      this->optimality.inequality_handling_method->initialize_statistics(statistics);
      this->feasibility.inequality_handling_method->initialize_statistics(statistics);
      statistics.add_column("Phase", Statistics::int_width, 3);
      statistics.set("Phase", "OPT");
   }

   void FeasibilityRestoration::postprocess_solution(Iterate& iterate, Evaluations& evaluations) const {
      const auto& reformulated_problem = this->current().inequality_handling_method.reformulated_problem();
      reformulated_problem.postprocess_solution(iterate, evaluations);
   }

   const Direction& FeasibilityRestoration::compute_direction(Statistics& statistics, Iterate& current_iterate,
         double trust_region_radius, Evaluations& current_evaluations, WarmstartInformation& warmstart_information) {
      // solve the current problem (OPTIMALITY or FEASIBILITY_RESTORATION)
      const auto current_ingredients = this->current();
      DEBUG << "Solving the " << current_ingredients.problem_name << " problem\n";
      statistics.set("Phase", current_ingredients.phase_label);
      return this->solve_subproblem(statistics, current_ingredients.inequality_handling_method,
         current_ingredients.globalization_strategy, current_iterate, trust_region_radius, current_evaluations,
         warmstart_information);
   }

   bool FeasibilityRestoration::solving_feasibility_problem() const {
      return (this->current_phase == Phase::FEASIBILITY_RESTORATION);
   }

   // precondition: this->current_phase == Phase::OPTIMALITY
   void FeasibilityRestoration::switch_to_feasibility_problem(Statistics& statistics, Iterate& current_iterate,
         Evaluations& current_evaluations, WarmstartInformation& warmstart_information) {
      DEBUG << "\nSwitching from optimality to restoration phase\n";
      this->current_phase = Phase::FEASIBILITY_RESTORATION;
      // if the restoration phase is entered from the soft restoration phase, the iterate at which the latter started
      // is already in the filter (IPOPT). The current iterate is then not in the filter: the exit test checks the
      // acceptability wrt the current iterate explicitly (IPOPT, RestoFilterConvergenceCheck::TestOrigProgress)
      if (this->soft_restoration_iterate_in_filter) {
         this->restoration_reference_progress = current_iterate.progress;
      }
      else {
         this->optimality.globalization_strategy->avoid_cycling_back_to(current_iterate.progress);
         this->restoration_reference_progress.reset();
      }
      this->soft_restoration_iterate_in_filter = false;

      const auto& reformulated_problem = this->optimality.inequality_handling_method->reformulated_problem();
      const auto& reformulated_feasibility_problem = this->feasibility.inequality_handling_method->reformulated_problem();

      // layouts: optimality (x, s) = [0, n) [n, n + s); restoration (x, p/n, s) = [0, n) [n, n + e) [n + e, n + e + s)
      const size_t first_restoration_slack = this->feasibility.problem.number_variables; // n + e
      const size_t number_slacks = reformulated_problem.number_variables - this->optimality.problem.number_variables; // s

      // save the current point (infeasibility and primals) upon switching
      this->reference_infeasibility = this->optimality.inequality_handling_method->compute_reformulation_infeasibility(current_iterate,
         current_evaluations);
      this->pre_restoration_primals = view(current_iterate.primals, 0, reformulated_problem.number_variables);
      this->feasibility.problem.set_proximal_center(this->pre_restoration_primals.view());

      // prepare the iterate for restoration (resize + set primal-dual values)
      current_iterate.set_dimensions(reformulated_feasibility_problem.number_variables, reformulated_feasibility_problem.number_constraints);
      // move the slacks [n, n + s) -> [n + e, n + e + s). The destination lies after the source:
      // copy backward so that the copy is correct even if the ranges overlap (e < s)
      for (size_t index = number_slacks; index-- > 0;) {
         current_iterate.primals[first_restoration_slack + index] =
            current_iterate.primals[this->optimality.problem.number_variables + index];
      }
      if (this->first_switch_to_feasibility) {
         this->other_phase_multipliers.resize(reformulated_feasibility_problem.number_variables,
            reformulated_feasibility_problem.number_constraints);
         this->feasibility.inequality_handling_method->initialize_memory();
         this->first_switch_to_feasibility = false;
      }
      std::swap(current_iterate.multipliers, this->other_phase_multipliers);
      // carry the optimality bound multipliers over to restoration (separate storage, no overlap)
      // the elastic multipliers are initialized by set_elastic_variable_values
      auto& restoration_multipliers = current_iterate.multipliers;
      const auto& optimality_multipliers = this->other_phase_multipliers;
      view(restoration_multipliers.lower_bounds, 0, this->optimality.problem.number_variables) =
         view(optimality_multipliers.lower_bounds, 0, this->optimality.problem.number_variables);
      view(restoration_multipliers.upper_bounds, 0, this->optimality.problem.number_variables) =
         view(optimality_multipliers.upper_bounds, 0, this->optimality.problem.number_variables);
      view(restoration_multipliers.lower_bounds, first_restoration_slack, reformulated_feasibility_problem.number_variables) =
         view(optimality_multipliers.lower_bounds, this->optimality.problem.number_variables, reformulated_problem.number_variables);
      view(restoration_multipliers.upper_bounds, first_restoration_slack, reformulated_feasibility_problem.number_variables) =
         view(optimality_multipliers.upper_bounds, this->optimality.problem.number_variables, reformulated_problem.number_variables);
      current_iterate.multipliers.constraints.fill(0.);

      // initialize the feasibility inequality handling method
      const PhaseHandoff handoff = this->optimality.inequality_handling_method->export_handoff();
      this->feasibility.inequality_handling_method->import_handoff(handoff, current_iterate);
      const double proximal_coefficient = this->feasibility.inequality_handling_method->proximal_coefficient();
      this->feasibility.problem.set_proximal_coefficient(proximal_coefficient);
      DEBUG << "Proximal coefficient set to " << proximal_coefficient << '\n';
      this->feasibility.inequality_handling_method->set_elastic_variable_values(this->feasibility.problem, current_iterate,
         current_evaluations);
      // the bounds of the two phases are relaxed independently: make the restoration bounds contain the incoming iterate
      this->feasibility.inequality_handling_method->relax_bounds_around(current_iterate);

      // re-evaluate the progress measures at the current iterate
      reformulated_feasibility_problem.evaluate_progress_measures(current_iterate, current_evaluations, this->progress_norm);
      this->feasibility.globalization_strategy->initialize(statistics, current_iterate);
      compute_residuals(reformulated_feasibility_problem, current_iterate, current_evaluations);

      this->initial_point.resize(this->feasibility.problem.number_variables);
      DEBUG2 << "\nCurrent iterate to start feasibility restoration:\n" << current_iterate << '\n';

      statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
      if (Logger::level() == INFO) {
         statistics.print_current_line();
      }
      warmstart_information.whole_problem_changed();
      this->acceptable_consecutive_iterations = 0;
      this->acceptable_infeasible_iterate.reset();
   }

   bool FeasibilityRestoration::has_second_order_corrections() const {
      return this->current().inequality_handling_method.has_second_order_corrections();
   }

   void FeasibilityRestoration::initialize_second_order_corrections(const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      this->current().inequality_handling_method.initialize_second_order_corrections(current_iterate, trial_iterate,
            current_evaluations, trial_evaluations);
   }

   const Direction& FeasibilityRestoration::compute_second_order_correction(Statistics& statistics, Iterate& current_iterate) {
      return this->current().inequality_handling_method.compute_second_order_correction(statistics, current_iterate);
   }

   void FeasibilityRestoration::update_second_order_corrections(const Iterate& trial_iterate, Evaluations& trial_evaluations) {
      return this->current().inequality_handling_method.update_second_order_corrections(trial_iterate, trial_evaluations);
   }

   void FeasibilityRestoration::notify_hessian_model(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      this->current().inequality_handling_method.notify_trial_iterate(statistics, current_iterate, trial_iterate, current_evaluations, trial_evaluations);
   }

   PhaseIngredientsView FeasibilityRestoration::current() const {
      return (this->current_phase == Phase::OPTIMALITY) ? this->optimality.view() : this->feasibility.view();
   }

   const Direction& FeasibilityRestoration::solve_subproblem(Statistics& statistics, InequalityHandlingMethod& inequality_handling_method,
         GlobalizationStrategy& globalization_strategy, Iterate& current_iterate, double trust_region_radius,
         Evaluations& current_evaluations, const WarmstartInformation& warmstart_information) {
      // if the problem definition changed, reset the globalization strategy and recompute the current auxiliary measure
      if (inequality_handling_method.update_parameterization(statistics, current_iterate, current_evaluations)) {
         refresh_after_parameterization_update(inequality_handling_method, globalization_strategy, current_iterate);
      }
      this->initial_point.fill(0.);
      const Direction& direction = inequality_handling_method.solve(statistics, current_iterate, trust_region_radius,
         this->initial_point, current_evaluations, warmstart_information);
      ++this->number_subproblems_solved;
      this->initial_point.fill(0.);
      DEBUG3 << direction << '\n';
      return direction;
   }

   bool FeasibilityRestoration::can_switch_to_optimality_phase(const Model& model, Iterate& trial_iterate,
         const Direction& direction, double step_length, Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      const auto& reformulated_problem = this->optimality.inequality_handling_method->reformulated_problem();
      const auto& reformulated_feasibility_problem = this->feasibility.inequality_handling_method->reformulated_problem();

      // allocate a buffer iterate if this is the first time we enter this function
      if (this->first_test_of_switch_back) {
         this->iterate_buffer = Iterate(reformulated_problem.number_variables, reformulated_problem.number_constraints);
         this->first_test_of_switch_back = false;
      }
      // copy the trial iterate into the buffer iterate, and evaluate the progress measures and primal infeasibility wrt
      // the original problem
      view(this->iterate_buffer.primals, 0, this->optimality.problem.number_variables) = view(trial_iterate.primals, 0, this->optimality.problem.number_variables);
      view(this->iterate_buffer.primals, this->optimality.problem.number_variables, reformulated_problem.number_variables) =
         view(trial_iterate.primals, this->feasibility.problem.number_variables, reformulated_feasibility_problem.number_variables);
      trial_evaluations.evaluate_constraints(model, this->iterate_buffer.primals);
      // the restoration bounds may have been relaxed beyond the optimality bounds: relax the latter (otherwise the
      // barrier measure is infinite and restoration may never terminate when a variable sits at its relaxed bound)
      this->optimality.inequality_handling_method->relax_bounds_around(this->iterate_buffer);
      reformulated_problem.evaluate_progress_measures(this->iterate_buffer, trial_evaluations, this->progress_norm);
      // same measure as the reference infeasibility (primal infeasibility of the optimality reformulation)
      this->iterate_buffer.scaled_residuals.primal_infeasibility =
         this->optimality.inequality_handling_method->compute_reformulation_infeasibility(this->iterate_buffer, trial_evaluations);

      if (this->optimality.globalization_strategy->is_infeasibility_sufficiently_reduced(this->iterate_buffer, this->reference_infeasibility) &&
            (!this->restoration_reference_progress.has_value() || this->optimality.globalization_strategy->is_acceptable_wrt_reference_iterate(
               *this->restoration_reference_progress, this->iterate_buffer.progress))) {
         if (!this->switch_to_optimality_requires_linearized_feasibility) {
            return true;
         }
         // compute the linearized constraint violation
         this->constraints_buffer.fill(0.);
         current_evaluations.add_jacobian_vector_product(model, view(direction.primals, 0, model.number_variables),
            this->constraints_buffer.view());
         const double trial_linearized_constraint_violation = model.constraint_violation(current_evaluations.constraints +
            step_length * this->constraints_buffer, this->residual_norm);
         return (trial_linearized_constraint_violation <= this->linear_feasibility_tolerance);
      }
      return false;
   }

   void FeasibilityRestoration::switch_back_to_optimality_phase(Iterate& trial_iterate, Evaluations& trial_evaluations) {
      DEBUG << "\nSwitching from restoration back to optimality phase\n";
      this->current_phase = Phase::OPTIMALITY;
      const auto& reformulated_problem = this->optimality.inequality_handling_method->reformulated_problem();

      const size_t first_restoration_slack = this->feasibility.problem.number_variables; // n + e
      const size_t number_slacks = reformulated_problem.number_variables - this->optimality.problem.number_variables;

      // move the slacks [n + e, n + e + s) -> [n, n + s) BEFORE shrinking. The destination lies before
      // the source: a forward copy is correct even if the ranges overlap
      for (size_t index = 0; index < number_slacks; ++index) {
         trial_iterate.primals[this->optimality.problem.number_variables + index] = trial_iterate.primals[first_restoration_slack + index];
      }

      // swap the iterate's multipliers and the optimality multipliers maintained by the class
      std::swap(trial_iterate.multipliers, this->other_phase_multipliers);
      trial_iterate.set_dimensions(reformulated_problem.number_variables, reformulated_problem.number_constraints);
      trial_iterate.multipliers.constraints.fill(0.);

      // compute the bound duals using the linearized complementarity, pretending that restoration was a single step
      Vector<double> primal_restoration_direction(view(trial_iterate.primals, 0, reformulated_problem.number_variables)
         - this->pre_restoration_primals);
      Multipliers direction_multipliers(reformulated_problem.number_variables, 0);
      double step_length = 1.;
      this->optimality.inequality_handling_method->compute_bound_dual_direction(this->pre_restoration_primals, trial_iterate.multipliers,
         primal_restoration_direction, direction_multipliers, step_length);
      trial_iterate.multipliers.lower_bounds += step_length * direction_multipliers.lower_bounds;
      trial_iterate.multipliers.upper_bounds += step_length * direction_multipliers.upper_bounds;
      // discard the multipliers if their magnitude exceeds a threshold
      // note: this assumes that the infinite bounds get a 0 multiplier (which Uno satisfies)
      if (norm_inf(trial_iterate.multipliers.lower_bounds, trial_iterate.multipliers.upper_bounds) > this->bound_multiplier_max_norm) {
         for (size_t variable_index: Range(reformulated_problem.number_variables)) {
            if (trial_iterate.multipliers.lower_bounds[variable_index] > 0.) {
               trial_iterate.multipliers.lower_bounds[variable_index] = 1.;
            }
            if (trial_iterate.multipliers.upper_bounds[variable_index] < 0.) {
               trial_iterate.multipliers.upper_bounds[variable_index] = -1.;
            }
         }
      }
      trial_iterate.objective_multiplier = 1.;
      this->optimality.inequality_handling_method->relax_bounds_around(trial_iterate);
      reformulated_problem.evaluate_progress_measures(trial_iterate, trial_evaluations, this->progress_norm);

      this->initial_point.resize(this->optimality.problem.number_variables);
      this->acceptable_consecutive_iterations = 0;
      this->previous_objective.reset();
   }

   void FeasibilityRestoration::refresh_after_parameterization_update(const InequalityHandlingMethod& inequality_handling_method,
         GlobalizationStrategy& globalization_strategy, Iterate& current_iterate) {
      ++this->number_parameterization_updates;
      globalization_strategy.reset();
      // the filter was reset: the iterate at which the soft restoration phase started is no longer in it
      if (this->current_phase == Phase::OPTIMALITY) {
         this->soft_restoration_iterate_in_filter = false;
      }
      if (this->current_phase == Phase::FEASIBILITY_RESTORATION) {
         const double proximal_coefficient = inequality_handling_method.proximal_coefficient();
         this->feasibility.problem.set_proximal_coefficient(proximal_coefficient);
         DEBUG << "Proximal coefficient set to " << proximal_coefficient << '\n';
      }
      // after the proximal update: the auxiliary measure must use the new coefficient and center
      const auto& reformulated_problem = inequality_handling_method.reformulated_problem();
      reformulated_problem.set_auxiliary_measure(current_iterate);
   }

   PredictedReductionModels FeasibilityRestoration::build_predicted_reduction_models(const Iterate& current_iterate,
         const Direction& direction, Evaluations& current_evaluations) const {
      return this->current().inequality_handling_method.build_predicted_reduction_models(current_iterate, direction,
            current_evaluations);
   }

   Decision FeasibilityRestoration::is_iterate_acceptable(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, double step_length, bool uses_trust_region, Evaluations& current_evaluations,
         Evaluations& trial_evaluations, const ProgressMeasures& predicted_reductions, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) {
      const auto current_ingredients = this->current();
      // determine acceptability, depending on the current phase
      this->trial_globalization_strategy = &current_ingredients.globalization_strategy;
      const auto& reformulated_problem = current_ingredients.inequality_handling_method.reformulated_problem();
      // the bounds relaxed during the test (postprocessing of the trial iterate, test of the switch back to the optimality
      // phase) are kept only if the trial iterate is definitely accepted
      TrialBoundRelaxations trial_bound_relaxations(current_ingredients.inequality_handling_method,
         *this->optimality.inequality_handling_method, reformulated_problem, current_iterate);
      // the progress measures of the trial iterate are evaluated after its postprocessing
      const Decision decision = is_iterate_acceptable(statistics, current_ingredients.globalization_strategy,
         reformulated_problem, current_iterate, trial_iterate, direction, trial_evaluations, predicted_reductions);
      // the trial iterate may still be rejected: the test of the switch back to the optimality phase may evaluate the
      // functions of the original problem for the first time (an exception is thrown upon evaluation failure)
      const bool switch_to_optimality_phase = decision.accepted && this->switches_to_optimality_phase(model, trial_iterate,
         direction, step_length, current_evaluations, trial_evaluations);

      if (decision.accepted) {
         // the trial iterate is definitely accepted: nothing below rejects it. Update the ingredients of the phase in
         // which it was tested
         trial_bound_relaxations.commit();
         current_ingredients.globalization_strategy.register_accepted_iterate(statistics, current_iterate.progress,
            trial_iterate.progress, predicted_reductions, reformulated_problem.get_objective_multiplier(), decision);
      }
      if (this->notifies_hessian_model(decision.accepted, uses_trust_region)) {
         current_ingredients.inequality_handling_method.notify_trial_iterate(statistics, current_iterate, trial_iterate,
            current_evaluations, trial_evaluations);
      }
      if (decision.accepted) {
         this->finalize_accepted_iterate(trial_iterate, switch_to_optimality_phase, trial_evaluations, warmstart_information,
            user_callbacks);
      }
      else {
         warmstart_information.no_changes();
      }
      return decision;
   }

   void FeasibilityRestoration::notify_step_limited_by(RejectionReason sole_rejection_reason) {
      if (this->trial_globalization_strategy != nullptr) {
         this->trial_globalization_strategy->notify_step_limited_by(sole_rejection_reason);
      }
   }

   bool FeasibilityRestoration::accept_iterate_unconditionally(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, double step_length, bool force_parameterization_update,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) {
      const auto current_ingredients = this->current();
      // update the parameterization first: the progress measures and the postprocessing of the trial iterate depend on it
      const bool parameterization_updated = force_parameterization_update &&
         current_ingredients.inequality_handling_method.force_parameterization_update(statistics);
      if (parameterization_updated) {
         refresh_after_parameterization_update(current_ingredients.inequality_handling_method,
            current_ingredients.globalization_strategy, current_iterate);
      }
      const auto& reformulated_problem = current_ingredients.inequality_handling_method.reformulated_problem();
      // the trial iterate may still be rejected (evaluation failure, see is_iterate_acceptable)
      TrialBoundRelaxations trial_bound_relaxations(current_ingredients.inequality_handling_method,
         *this->optimality.inequality_handling_method, reformulated_problem, current_iterate);
      accept_iterate_unconditionally(reformulated_problem, trial_iterate, trial_evaluations);
      reformulated_problem.evaluate_progress_measures(trial_iterate, trial_evaluations, this->progress_norm);
      const bool switch_to_optimality_phase = this->switches_to_optimality_phase(model, trial_iterate, direction, step_length,
         current_evaluations, trial_evaluations);
      // the trial iterate is definitely accepted
      trial_bound_relaxations.commit();
      current_ingredients.inequality_handling_method.notify_trial_iterate(statistics, current_iterate, trial_iterate,
         current_evaluations, trial_evaluations);
      this->finalize_accepted_iterate(trial_iterate, switch_to_optimality_phase, trial_evaluations, warmstart_information,
         user_callbacks);
      return parameterization_updated;
   }

   bool FeasibilityRestoration::terminate_at_line_search_failure(const Iterate& current_iterate, Iterate& trial_iterate,
         const Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      if (this->current_phase != Phase::OPTIMALITY) {
         return this->fall_back_to_infeasible_stationary_point(this->feasibility.problem, current_iterate, trial_iterate,
            current_evaluations, trial_evaluations);
      }
      return this->fall_back_after_line_search_failure(this->optimality.problem, current_iterate, trial_iterate,
         current_evaluations, trial_evaluations);
   }

   // second-level restoration (IPOPT, RestoRestorationPhase): the line search failed in the restoration phase. Keep the
   // primals (x, s) and reset the elastic variables (and their duals) to their closed-form values at x, which reduces the
   // infeasibility of the restoration problem, e.g. when the elastics were frozen by a large primal regularization.
   // The current iterate is first added to the restoration filter, as when entering a restoration phase
   bool FeasibilityRestoration::reset_elastic_variables(Statistics& statistics, Iterate& current_iterate, Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) {
      if (this->current_phase != Phase::FEASIBILITY_RESTORATION) {
         return false;
      }
      trial_iterate = current_iterate;
      trial_evaluations = current_evaluations;
      this->feasibility.inequality_handling_method->set_elastic_variable_values(this->feasibility.problem, trial_iterate,
         trial_evaluations);
      const auto& reformulated_problem = this->feasibility.inequality_handling_method->reformulated_problem();
      reformulated_problem.evaluate_progress_measures(trial_iterate, trial_evaluations, this->progress_norm);
      DEBUG << "Second-level restoration: the infeasibility of the restoration problem goes from " <<
         current_iterate.progress.infeasibility << " to " << trial_iterate.progress.infeasibility << '\n';
      // the reset must make progress, otherwise the line search would fail again from the same iterate
      if (!(trial_iterate.progress.infeasibility < current_iterate.progress.infeasibility)) {
         return false;
      }
      this->feasibility.globalization_strategy->avoid_cycling_back_to(current_iterate.progress);
      statistics.set("Status", "elastic reset");
      // the primals are unchanged: the iterate cannot leave the restoration phase. Compute the residuals and check termination
      warmstart_information.iterate_changed();
      compute_residuals(reformulated_problem, trial_iterate, trial_evaluations);
      trial_iterate.status = this->check_termination(this->feasibility.problem, trial_iterate, trial_evaluations);
      user_callbacks.notify_acceptable_iterate(trial_iterate.primals, trial_iterate.multipliers,
         this->feasibility.problem.get_objective_multiplier(), trial_iterate.scaled_residuals.primal_infeasibility,
         trial_iterate.scaled_residuals.stationarity, trial_iterate.scaled_residuals.complementarity);
      return true;
   }

   // Uno restriction: the soft restoration phase only exists in the optimality phase (IPOPT also uses it within its
   // restoration phase, before the second-level restoration)
   bool FeasibilityRestoration::supports_soft_restoration() const {
      return (this->current_phase == Phase::OPTIMALITY) &&
         this->optimality.inequality_handling_method->provides_primal_dual_system_error();
   }

   void FeasibilityRestoration::start_soft_restoration(const Iterate& current_iterate) {
      DEBUG << "Starting the soft restoration phase\n";
      this->optimality.globalization_strategy->avoid_cycling_back_to(current_iterate.progress);
      this->soft_restoration_iterate_in_filter = true;
   }

   void FeasibilityRestoration::end_soft_restoration() {
      this->soft_restoration_iterate_in_filter = false;
   }

   // IPOPT (BacktrackingLineSearch::TrySoftRestoStep): the trial iterate is accepted if it is acceptable to the filter
   // (without predicted reduction: h-type test), or if it sufficiently reduces the primal-dual error of the barrier
   // problem at the current barrier parameter: E_mu(trial) <= kappa_soft E_mu(current)
   SoftRestorationStep FeasibilityRestoration::take_soft_restoration_step(Statistics& statistics, const Model& model,
         Iterate& current_iterate, Iterate& trial_iterate, const Direction& /*direction*/, double /*step_length*/,
         Evaluations& current_evaluations, Evaluations& trial_evaluations, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) {
      assert(this->current_phase == Phase::OPTIMALITY && "The soft restoration phase only exists in the optimality phase");
      auto& inequality_handling_method = *this->optimality.inequality_handling_method;
      const auto& reformulated_problem = inequality_handling_method.reformulated_problem();
      // same measures as the regular acceptance test: the trial iterate is measured after its postprocessing. The
      // primal-dual error is evaluated with the multipliers before their kappa_sigma correction (IPOPT corrects them
      // once the trial iterate is accepted)
      Multipliers uncorrected_multipliers = trial_iterate.multipliers;
      // the bounds relaxed by the postprocessing are kept only if the trial iterate is accepted
      TrialBoundRelaxations trial_bound_relaxations(inequality_handling_method, reformulated_problem, current_iterate);
      reformulated_problem.postprocess_iterate(trial_iterate, trial_evaluations);
      reformulated_problem.evaluate_progress_measures(trial_iterate, trial_evaluations, this->progress_norm);
      reformulated_problem.set_auxiliary_measure(current_iterate);
      trial_iterate.objective_multiplier = reformulated_problem.get_objective_multiplier();
      if (is_infinite(trial_iterate.progress.auxiliary)) {
         statistics.set("Status", "soft resto: inf auxiliary");
         return SoftRestorationStep::REJECTED;
      }
      // the next subproblem must be well defined, and the primal-dual error requires the derivatives (an exception is
      // thrown upon evaluation failure)
      trial_evaluations.evaluate_objective_gradient(model, trial_iterate.primals);
      trial_evaluations.evaluate_jacobian(model, trial_iterate.primals);

      SoftRestorationStep outcome;
      if (this->optimality.globalization_strategy->is_acceptable_without_predicted_reduction(current_iterate.progress,
            trial_iterate.progress)) {
         DEBUG << "Soft restoration step acceptable to the globalization strategy\n";
         statistics.set("Status", std::string(symbols::check) + " (soft resto, filter)");
         outcome = SoftRestorationStep::ACCEPTED_BY_GLOBALIZATION_STRATEGY;
      }
      else {
         const double current_error = inequality_handling_method.primal_dual_system_error(current_iterate, current_evaluations);
         std::swap(trial_iterate.multipliers, uncorrected_multipliers);
         const double trial_error = inequality_handling_method.primal_dual_system_error(trial_iterate, trial_evaluations);
         std::swap(trial_iterate.multipliers, uncorrected_multipliers);
         DEBUG << "Soft restoration: primal-dual error " << current_error << " -> " << trial_error << '\n';
         if (!(trial_error <= this->soft_restoration_error_reduction_factor * current_error)) {
            statistics.set("Status", std::string(symbols::fail) + " (soft resto)");
            return SoftRestorationStep::REJECTED;
         }
         statistics.set("Status", std::string(symbols::check) + " (soft resto)");
         outcome = SoftRestorationStep::ACCEPTED;
      }
      // the trial iterate is definitely accepted (optimality phase: no switch)
      trial_bound_relaxations.commit();
      inequality_handling_method.notify_trial_iterate(statistics, current_iterate, trial_iterate, current_evaluations,
         trial_evaluations);
      this->finalize_accepted_iterate(trial_iterate, /* switch_to_optimality_phase = */ false, trial_evaluations,
         warmstart_information, user_callbacks);
      return outcome;
   }

   // whether the accepted trial iterate of the restoration phase is handed back to the optimality phase. May throw upon
   // evaluation failure (the functions of the original problem are evaluated): the trial iterate is then rejected
   bool FeasibilityRestoration::switches_to_optimality_phase(const Model& model, Iterate& trial_iterate,
         const Direction& direction, double step_length, Evaluations& current_evaluations, Evaluations& trial_evaluations) {
      return this->current_phase == Phase::FEASIBILITY_RESTORATION && this->can_switch_to_optimality_phase(model,
         trial_iterate, direction, step_length, current_evaluations, trial_evaluations);
   }

   // possibly switch back to the optimality phase, then compute the residuals and check termination. Called once the
   // trial iterate is definitely accepted: does not throw upon evaluation failure
   void FeasibilityRestoration::finalize_accepted_iterate(Iterate& trial_iterate, bool switch_to_optimality_phase,
         Evaluations& trial_evaluations, WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks) {
      // possibly go from restoration phase to optimality phase
      if (switch_to_optimality_phase) {
         this->switch_back_to_optimality_phase(trial_iterate, trial_evaluations);
         // set a cold start in the subproblem solver
         warmstart_information.whole_problem_changed();
      }
      else {
         warmstart_information.no_changes();
      }

      // check termination
      if (this->current_phase == Phase::OPTIMALITY) {
         this->optimality.inequality_handling_method->update_multipliers_of_square_problem(trial_iterate, trial_evaluations,
            this->least_squares_multipliers_max_norm);
      }
      const auto current_ingredients = this->current();
      const auto& reformulated_problem = current_ingredients.inequality_handling_method.reformulated_problem();
      compute_residuals(reformulated_problem, trial_iterate, trial_evaluations);
      trial_iterate.status = this->check_termination(current_ingredients.problem, trial_iterate, trial_evaluations);
      user_callbacks.notify_acceptable_iterate(trial_iterate.primals, trial_iterate.multipliers,
         current_ingredients.problem.get_objective_multiplier(), trial_iterate.scaled_residuals.primal_infeasibility,
         trial_iterate.scaled_residuals.stationarity, trial_iterate.scaled_residuals.complementarity);
   }

   bool FeasibilityRestoration::reset_hessian_approximation() {
      return this->current().inequality_handling_method.reset_hessian_approximation();
   }

   // FLT treat the restoration phase as a black box: the step-length bound of h-type iterates only applies to the
   // optimality phase (in the restoration phase, the infeasibility of the relaxed constraints is about zero)
   void FeasibilityRestoration::set_h_type_iterates_allowed(bool allowed) {
      this->optimality.globalization_strategy->set_h_type_iterates_allowed(allowed);
   }

   double FeasibilityRestoration::optimality_h_type_reference_infeasibility() const {
      return this->optimality.globalization_strategy->h_type_reference_infeasibility();
   }

   double FeasibilityRestoration::optimality_small_infeasibility_threshold() const {
      return this->optimality.globalization_strategy->small_infeasibility_threshold();
   }

   double FeasibilityRestoration::small_infeasibility_threshold() const {
      return this->current().globalization_strategy.small_infeasibility_threshold();
   }

   std::string FeasibilityRestoration::get_name() const {
      return this->optimality.globalization_strategy->get_name() + " restoration " + this->optimality.inequality_handling_method->get_name();
   }
} // namespace