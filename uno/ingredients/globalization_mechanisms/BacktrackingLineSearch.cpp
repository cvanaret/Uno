// Copyright (c) 2018-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include "BacktrackingLineSearch.hpp"
#include "RejectionHistory.hpp"
#include "ingredients/constraint_relaxation_strategies/ConstraintRelaxationStrategy.hpp"
#include "ingredients/globalization_strategies/PredictedReductionModels.hpp"
#include "ingredients/inertia_correction_strategies/UnstableInertiaCorrection.hpp"
#include "model/Model.hpp"
#include "optimization/Direction.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/WarmstartInformation.hpp"
#include "symbolic/Range.hpp"
#include "ingredients/subproblem_solvers/SubproblemStatus.hpp"
#include "optimization/EvaluationCache.hpp"
#include "tools/Logger.hpp"
#include "options/Options.hpp"
#include "tools/Statistics.hpp"
#include "tools/Symbols.hpp"
#include "tools/SolveDeadline.hpp"

namespace uno {
   BacktrackingLineSearch::BacktrackingLineSearch(const Model& model, const Options& options,
      std::vector<OptionOverride>& option_overrides):
         GlobalizationMechanism(model, false, options, option_overrides),
         backtracking_ratio(options.get_double("LS_backtracking_ratio")),
         scale_duals_with_step_length(options.get_bool("LS_scale_duals_with_step_length")),
         delta(options.get_double("switching_delta")),
         min_step_length_safety_factor(options.get_double("LS_min_step_length_safety_factor")),
         gamma_theta(1. - options.get_double("filter_beta")),
         gamma_phi(options.get_double("filter_gamma")),
         s_theta(options.get_double("switching_infeasibility_exponent")),
         s_phi(options.get_double("switching_merit_exponent")),
         SOC_max_iterations(options.get_unsigned_int("SOC_max_iterations")),
         SOC_infeasibility_fraction(options.get_double("SOC_infeasibility_fraction")),
         tiny_step_factor(options.get_double("barrier_small_direction_factor")),
         print_minor_iterations(options.get_bool("print_minor_iterations")),
         watchdog_shortened_iterations_trigger(options.get_unsigned_int("LS_watchdog_shortened_iterations_trigger")),
         watchdog_max_trial_iterations(options.get_unsigned_int("LS_watchdog_max_trial_iterations")),
         // as in IPOPT, a zero reduction factor disables the soft restoration phase
         soft_restoration(options.get_bool("LS_soft_restoration") &&
            0. < options.get_double("LS_soft_restoration_error_reduction_factor")),
         soft_restoration_max_iterations(options.get_unsigned_int("LS_soft_restoration_max_iterations")) {
      if (this->backtracking_ratio <= 0. || this->backtracking_ratio >= 1.) {
         throw std::runtime_error("The LS backtracking ratio should be in (0, 1)");
      }
   }

   void BacktrackingLineSearch::initialize(Statistics& statistics, const Model& model, Iterate& current_iterate,
         EvaluationCache& evaluation_cache, const Options& options, std::vector<OptionOverride>& option_overrides) {
      this->constraint_relaxation_strategy->initialize(statistics, current_iterate, false, evaluation_cache, options,
         option_overrides);
      statistics.add_column("LS", Statistics::int_width, 3, /* is_extended = */ true);
      statistics.add_column("Steplength", Statistics::double_width + 2, 2, /* is_extended = */ true);
      set_primal_statistics(statistics, model, current_iterate, evaluation_cache.current_evaluations);
      set_dual_residuals_statistics(statistics, current_iterate);
   }

   void BacktrackingLineSearch::compute_next_iterate(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, EvaluationCache& evaluation_cache, WarmstartInformation& warmstart_information,
         UserCallbacks& user_callbacks) {
      DEBUG2 << "Current iterate\n" << current_iterate << '\n';

      // compute a feasible direction
      bool direction_failed = false;
      // direction along which the line search failed (if any), for the soft restoration phase
      const Direction* failed_direction = nullptr;
      try {
         const Direction& direction = this->constraint_relaxation_strategy->compute_direction(statistics, current_iterate,
            Inf, evaluation_cache.current_evaluations, warmstart_information);
         if (direction.status == SubproblemStatus::INFEASIBLE) {
            statistics.set("Status", std::string("infeasible"));
            DEBUG << "/!\\ The subproblem is infeasible\n";
            direction_failed = true;
            // switch to the feasibility problem (below)
         }
         else if (direction.status == SubproblemStatus::ERROR) {
            statistics.set("Status", std::string("solver error"));
            DEBUG << "/!\\ The subproblem solver failed\n";
            direction_failed = true;
            // switch to the feasibility problem (below)
         }
         else {
            check_unboundedness(direction);
            // the parameterization (barrier parameter) changed: leave the soft restoration phase (IPOPT resets the line
            // search, and the filter was reset)
            if (this->in_soft_restoration && (!this->constraint_relaxation_strategy->supports_soft_restoration() ||
                  this->constraint_relaxation_strategy->get_number_parameterization_updates() !=
                     this->soft_restoration_parameterization_updates)) {
               DEBUG << "Leaving the soft restoration phase: the parameterization changed\n";
               this->leave_soft_restoration();
            }
            if (this->in_soft_restoration) {
               // a tiny direction is accepted unchecked, also in the soft restoration phase (IPOPT)
               if (this->try_tiny_step(statistics, model, current_iterate, trial_iterate, direction, evaluation_cache,
                     warmstart_information, user_callbacks)) {
                  return;
               }
               ++this->number_soft_restoration_iterations;
               if (this->number_soft_restoration_iterations <= this->soft_restoration_max_iterations &&
                     this->take_soft_restoration_step(statistics, model, current_iterate, trial_iterate, direction,
                        evaluation_cache, warmstart_information, user_callbacks)) {
                  return;
               }
               DEBUG << "The soft restoration phase failed\n";
               // enter the restoration phase (below), without line search
            }
            else {
               this->update_watchdog_state(current_iterate, direction, evaluation_cache.current_evaluations);
               bool skip_full_step = false;
               if (this->in_watchdog) {
                  if (this->take_watchdog_step(statistics, model, current_iterate, trial_iterate, direction, evaluation_cache,
                        warmstart_information, user_callbacks)) {
                     return;
                  }
                  // the watchdog failed: the current iterate was reverted to the watchdog iterate. Backtrack along the
                  // watchdog direction, skipping the full step (already rejected)
                  skip_full_step = true;
               }
               const Direction& line_search_direction = skip_full_step ? this->watchdog_direction : direction;
               const PredictedReductionModels predicted_reduction_models =
                  this->constraint_relaxation_strategy->build_predicted_reduction_models(current_iterate, line_search_direction,
                  evaluation_cache.current_evaluations);
               const double minimum_step_length = this->compute_minimum_step_length(predicted_reduction_models, current_iterate);
               const bool backtracking_success = this->backtrack_along_direction(statistics, model, current_iterate, trial_iterate,
                  line_search_direction, evaluation_cache, predicted_reduction_models, minimum_step_length, warmstart_information,
                  user_callbacks, skip_full_step);
               if (backtracking_success) {
                  // count the consecutive shortened steps (watchdog trigger)
                  this->number_shortened_iterations = this->last_step_was_shortened ? this->number_shortened_iterations + 1 : 0;
                  return;
               }
               failed_direction = &line_search_direction;
               // if backtracking failed, switch to the feasibility problem (below)
            }
         }
      }
      // if the inertia correction failed, switch to solving the feasibility problem
      catch (const UnstableInertiaCorrection&) {
         statistics.set("Status", "inertia correction");
         direction_failed = true;
         // switch to the feasibility problem (below)
      }

      // the direction could not be computed at a watchdog trial iterate (accepted without globalization test): do not
      // switch to the feasibility problem from there. Instead, revert to the watchdog iterate and backtrack along the
      // watchdog direction, skipping the full step (already rejected) (IPOPT)
      if (direction_failed && this->in_watchdog) {
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) {
            statistics.print_current_line();
         }
         this->revert_to_watchdog_iterate(current_iterate, evaluation_cache);
         warmstart_information.iterate_changed();
         const PredictedReductionModels predicted_reduction_models =
            this->constraint_relaxation_strategy->build_predicted_reduction_models(current_iterate, this->watchdog_direction,
            evaluation_cache.current_evaluations);
         const double minimum_step_length = this->compute_minimum_step_length(predicted_reduction_models, current_iterate);
         if (this->backtrack_along_direction(statistics, model, current_iterate, trial_iterate, this->watchdog_direction,
               evaluation_cache, predicted_reduction_models, minimum_step_length, warmstart_information, user_callbacks,
               /* skip_full_step = */ true)) {
            this->number_shortened_iterations = this->last_step_was_shortened ? this->number_shortened_iterations + 1 : 0;
            return;
         }
         failed_direction = &this->watchdog_direction;
         // if backtracking failed, switch to the feasibility problem from the watchdog iterate (below)
      }

      // the line search failed along a direction computed with a quasi-Newton approximation: the approximation may be poor
      // (e.g. built from pairs collected far away, or ill-conditioned). If the iterate is (almost) feasible, the
      // feasibility problem cannot help (the algorithm would fail): discard the memory and compute a new direction from
      // the same iterate (once per iteration). At an infeasible iterate, the soft restoration and the feasibility problem
      // are tried as usual
      const bool feasibility_problem_cannot_help = (model.number_constraints == 0) ||
         current_iterate.scaled_residuals.primal_infeasibility <= this->primal_tolerance;
      if (failed_direction != nullptr && !this->in_watchdog && !this->hessian_reset_attempted &&
            feasibility_problem_cannot_help && this->constraint_relaxation_strategy->reset_hessian_approximation()) {
         DEBUG << "The line search failed: the Hessian approximation was reset, computing a new direction\n";
         statistics.set("Status", "Hessian reset");
         if (Logger::level() == INFO) {
            statistics.print_current_line();
            statistics.start_new_line();
         }
         this->hessian_reset_attempted = true;
         warmstart_information.whole_problem_changed();
         this->compute_next_iterate(statistics, model, current_iterate, trial_iterate, evaluation_cache, warmstart_information,
            user_callbacks);
         this->hessian_reset_attempted = false;
         return;
      }

      // the line search failed: try the soft restoration phase first (IPOPT)
      if (failed_direction != nullptr && this->soft_restoration && !this->in_soft_restoration &&
            this->constraint_relaxation_strategy->supports_soft_restoration()) {
         DEBUG << "Starting the soft restoration phase\n";
         this->stop_watchdog();
         this->constraint_relaxation_strategy->start_soft_restoration(current_iterate);
         if (Logger::level() == INFO) {
            statistics.print_current_line();
            statistics.start_new_line();
         }
         if (this->take_soft_restoration_step(statistics, model, current_iterate, trial_iterate, *failed_direction,
               evaluation_cache, warmstart_information, user_callbacks)) {
            return;
         }
      }

      // if the line search failed, terminate at an acceptable iterate if possible
      if (this->constraint_relaxation_strategy->terminate_at_line_search_failure(current_iterate, trial_iterate,
               evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations)) {
         statistics.set("Status", "acceptable");
         set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
         set_dual_residuals_statistics(statistics, trial_iterate);
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) {
            statistics.print_current_line();
         }
         return;
      }
      // in the feasibility problem: second-level restoration (reset the elastic variables), if it makes progress
      if (this->constraint_relaxation_strategy->solving_feasibility_problem() &&
            this->constraint_relaxation_strategy->reset_elastic_variables(statistics, current_iterate, trial_iterate,
               evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations, warmstart_information, user_callbacks)) {
         this->stop_watchdog();
         set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
         set_dual_residuals_statistics(statistics, trial_iterate);
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if (Logger::level() == INFO) {
            statistics.print_current_line();
         }
         return;
      }
      // otherwise, switch to solving the feasibility problem (test first if we can)
      if (model.number_constraints == 0 || this->constraint_relaxation_strategy->solving_feasibility_problem()) {
         throw std::runtime_error("Line search failed");
      }

      // switch to solving the feasibility problem
      this->stop_watchdog();
      // the restoration phase is entered (possibly from the soft restoration phase)
      this->in_soft_restoration = false;
      this->number_soft_restoration_iterations = 0;
      this->constraint_relaxation_strategy->switch_to_feasibility_problem(statistics, current_iterate,
         evaluation_cache.current_evaluations, warmstart_information);
      assert(this->constraint_relaxation_strategy->solving_feasibility_problem());
      this->previous_tiny_step_with_small_dual_direction = false;
      const Direction& direction = this->constraint_relaxation_strategy->compute_direction(statistics, current_iterate,
         Inf, evaluation_cache.current_evaluations, warmstart_information);
      // the feasibility subproblem cannot be relaxed further: any failure is fatal
      if (direction.status == SubproblemStatus::INFEASIBLE) {
         throw std::runtime_error("The feasibility subproblem is infeasible");
      }
      else if (direction.status == SubproblemStatus::ERROR) {
         throw std::runtime_error("The subproblem solver failed on the feasibility subproblem");
      }
      check_unboundedness(direction);
      const PredictedReductionModels predicted_reduction_models =
         this->constraint_relaxation_strategy->build_predicted_reduction_models(current_iterate, direction,
         evaluation_cache.current_evaluations);
      const double minimum_step_length = this->compute_minimum_step_length(predicted_reduction_models, current_iterate);
      const bool backtracking_success = this->backtrack_along_direction(statistics, model, current_iterate,
         trial_iterate, direction, evaluation_cache, predicted_reduction_models, minimum_step_length, warmstart_information,
         user_callbacks);
      if (!backtracking_success) {
         throw std::runtime_error("The line search failed");
      }
   }

   void BacktrackingLineSearch::postprocess_solution(Iterate& iterate, Evaluations& evaluations) const {
      this->constraint_relaxation_strategy->postprocess_solution(iterate, evaluations);
   }

   std::string BacktrackingLineSearch::get_name() const {
      return "LS " + this->constraint_relaxation_strategy->get_name();
   }

   // protected member functions

   void BacktrackingLineSearch::assemble_trial_iterate(Iterate& current_iterate, Iterate& trial_iterate,
         const Direction& direction, double step_length) const {
      GlobalizationMechanism::assemble_trial_iterate(current_iterate, trial_iterate, direction,
         // primal step length
         step_length * direction.primal_dual_step_length,
         // constraint dual step length: scale or not with the LS step length
         (this->scale_duals_with_step_length ? step_length : 1.) * direction.primal_dual_step_length,
         // bound dual step length
         direction.bound_dual_step_length);
   }

   double BacktrackingLineSearch::compute_minimum_step_length(const PredictedReductionModels& predicted_reduction_models,
         const Iterate& current_iterate) const {
      /*
      pred        = -∇φᵀd
      curr_theta = θ(x)            (constraint violation)

      alpha_min = γ_θ
      if pred > 0:
          alpha_min = min( γ_θ , γ_φ · θ / pred)
          if θ ≤ θ_min:
              alpha_min = min( alpha_min , δ · θ^{s_θ} / pred^{s_φ} )
      return γ_α · alpha_min
      */
      // objective multiplier of the current phase
      const double objective_multiplier = this->constraint_relaxation_strategy->solving_feasibility_problem() ? 0. : 1.;
      const double predicted_optimality_reduction = predicted_reduction_models.optimality_first_order_reduction(objective_multiplier);
      const double theta = current_iterate.progress.infeasibility;
      // same theta_min as the switching rule of the globalization strategy (of the current phase)
      const double theta_min = this->constraint_relaxation_strategy->small_infeasibility_threshold();
      double alpha_min = this->gamma_theta;
      if (predicted_optimality_reduction > 0.) {
         alpha_min = std::min(alpha_min, this->gamma_phi * theta / predicted_optimality_reduction);
         if (theta <= theta_min) {
            alpha_min = std::min(alpha_min, this->delta * std::pow(theta, this->s_theta) /
               std::pow(predicted_optimality_reduction, this->s_phi));
         }
      }
      return this->min_step_length_safety_factor * alpha_min;
   }

   // go a fraction along the direction by finding an acceptable step length
   // returns true upon success, false upon failure
   bool BacktrackingLineSearch::backtrack_along_direction(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         const PredictedReductionModels& predicted_reduction_models, double minimum_step_length,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks, bool skip_full_step) {
      // tiny direction: accept the full step without globalization test (Section 3.9 in IPOPT paper)
      if (!skip_full_step && this->try_tiny_step(statistics, model, current_iterate, trial_iterate, direction, evaluation_cache,
            warmstart_information, user_callbacks)) {
         this->last_step_was_shortened = false;
         return true;
      }

      // a non-finite direction or step length cannot be backtracked along (NaN never satisfies the termination test)
      if (!direction.is_finite() || !std::isfinite(direction.primal_dual_step_length) || std::isnan(minimum_step_length)) {
         DEBUG << "The line search failed: the direction or the step length is not finite\n";
         statistics.set("Status", "non-finite step");
         return false;
      }

      // skip the first trial step (e.g. after the watchdog failed, the full step has already been rejected)
      double step_length = skip_full_step ? this->backtracking_ratio : 1.;
      bool termination = false;
      bool success = false;
      size_t number_iterations = 0;
      RejectionHistory rejection_history;
      DEBUG << "\nLine search: minimum step length set to " << minimum_step_length << '\n';

      while (!termination) {
         // a retry (after a rejected trial point): the time limit and the interruptions are checked
         if (0 < number_iterations) {
            SolveDeadline::check();
         }
         ++number_iterations;
         DEBUG << "\n\tLine-search iteration " << number_iterations << ", step_length " << step_length << '\n';
         if (this->print_minor_iterations && 1 < number_iterations && Logger::level() == INFO) {
            statistics.start_new_line();
            // the soft restoration step belongs to the current outer iteration
            statistics.set("Iter", statistics.iteration);
            statistics.set("Phase", "OPT");
         }
         statistics.set("Steplength", step_length);
         // the total step length is the step length scaled by the direction's step length
         const double total_step_length = step_length * direction.primal_dual_step_length;
         // the switching condition and the Armijo condition use the first-order models (IPOPT)
         const ProgressMeasures predicted_reductions = predicted_reduction_models(total_step_length,
            /* use_curvature_information = */ false);

         bool is_acceptable = false;
         try {
            // take a step as a fraction of the direction
            assemble_trial_iterate(current_iterate, trial_iterate, direction, step_length);
            if (BacktrackingLineSearch::coincide(current_iterate.primals, trial_iterate.primals)) {
               // the step is below the resolution of the primals: the trial iterate is the current iterate, whose
               // evaluations are reused. Backtracking goes on: the acceptance test still depends on the step length
               // through the predicted reductions (Wächter & Biegler, Remark 1: at a feasible iterate, a step is
               // eventually accepted)
               evaluation_cache.trial_evaluations = evaluation_cache.current_evaluations;
            }
            else {
               evaluation_cache.trial_evaluations.reset();
            }
            statistics.set("||Step||", total_step_length * direction.norm);

            const Decision decision = this->constraint_relaxation_strategy->is_iterate_acceptable(statistics, model,
               current_iterate, trial_iterate, direction, total_step_length, false, evaluation_cache.current_evaluations,
               evaluation_cache.trial_evaluations, predicted_reductions, warmstart_information, user_callbacks);
            rejection_history.record(decision);
            is_acceptable = decision.accepted;

            // try second-order corrections if the full step was rejected
            if (!is_acceptable && number_iterations == 1 && !skip_full_step &&
                  this->constraint_relaxation_strategy->has_second_order_corrections() &&
                  this->SOC_max_iterations >= 1 && trial_iterate.progress.infeasibility >= current_iterate.progress.infeasibility) {
               assert(step_length == 1.);
               is_acceptable = this->compute_second_order_directions(statistics, model, current_iterate, trial_iterate, direction,
                  evaluation_cache, predicted_reductions, warmstart_information, user_callbacks, rejection_history);
            }
         }
         catch (const EvaluationError&) {
            statistics.set("Status", "eval. error");
            DEBUG << "An evaluation error occurred, reducing the step length further\n";
         }
         statistics.set("LS", number_iterations);

         if (is_acceptable) {
            termination = true;
            success = true;
            // statistics of the accepted iterate (possibly a second-order correction)
            set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
            set_dual_residuals_statistics(statistics, trial_iterate);
            this->last_step_was_shortened = (step_length < 1.);
         }
         else if (evaluation_cache.trial_evaluations.is_objective_computed) {
            // the residuals of a rejected trial iterate are not computed
            statistics.set("Objective", evaluation_cache.trial_evaluations.objective);
         }
         statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
         if ((is_acceptable || this->print_minor_iterations) && Logger::level() == INFO) {
            statistics.print_current_line();
         }
         // the trial iterate is rejected: decrease the step length
         if (!is_acceptable) {
            step_length *= this->backtracking_ratio;
            // note: if minimum_step_length = 0 and step_length reaches 0 by successive divisions, this inequality
            // protects from an endless loop. It is written so that a NaN also terminates the loop
            if (!(minimum_step_length < step_length * direction.primal_dual_step_length) || step_length == 0.) {
               // minimum step length reached
               DEBUG << "The line search failed with a step length <= " << minimum_step_length << '\n';
               // switch to solving the feasibility problem
               statistics.set("Status", "small step length");
               termination = true;
            }
            // otherwise, keep going
         }
      } // end while loop
      this->constraint_relaxation_strategy->notify_step_limited_by(rejection_history.sole_reason());
      return success;
   }

   // soft restoration step (IPOPT, BacktrackingLineSearch::TrySoftRestoStep): the same step length (the largest one
   // that satisfies the fraction-to-the-boundary rule for the primal and the dual variables) for all the variables.
   // Returns true if the step was accepted
   bool BacktrackingLineSearch::take_soft_restoration_step(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks) {
      const double step_length = std::min(direction.primal_dual_step_length, direction.bound_dual_step_length);
      SoftRestorationStep outcome = SoftRestorationStep::REJECTED;
      if (direction.is_finite() && std::isfinite(step_length) && 0. < step_length) {
         try {
            GlobalizationMechanism::assemble_trial_iterate(current_iterate, trial_iterate, direction, step_length, step_length,
               step_length);
            evaluation_cache.trial_evaluations.reset();
            statistics.set("Steplength", step_length / direction.primal_dual_step_length);
            statistics.set("||Step||", step_length * direction.norm);
            statistics.set("LS", 1);
            outcome = this->constraint_relaxation_strategy->take_soft_restoration_step(statistics, model, current_iterate,
               trial_iterate, direction, step_length, evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations,
               warmstart_information, user_callbacks);
         }
         catch (const EvaluationError&) {
            DEBUG << "An evaluation error occurred at the soft restoration step\n";
            statistics.set("Status", "soft resto: eval. error");
         }
      }
      if (outcome == SoftRestorationStep::REJECTED) {
         return false;
      }
      if (outcome == SoftRestorationStep::ACCEPTED_BY_GLOBALIZATION_STRATEGY) {
         DEBUG << "Leaving the soft restoration phase: the step is acceptable to the globalization strategy\n";
         this->leave_soft_restoration();
      }
      else if (!this->in_soft_restoration) {
         this->in_soft_restoration = true;
         this->number_soft_restoration_iterations = 0;
         this->soft_restoration_parameterization_updates = this->constraint_relaxation_strategy->get_number_parameterization_updates();
      }
      this->previous_tiny_step_with_small_dual_direction = false;
      this->number_shortened_iterations = 0;
      this->last_step_was_shortened = false;
      set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
      set_dual_residuals_statistics(statistics, trial_iterate);
      statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
      if (Logger::level() == INFO) {
         statistics.print_current_line();
      }
      return true;
   }

   void BacktrackingLineSearch::leave_soft_restoration() {
      this->in_soft_restoration = false;
      this->number_soft_restoration_iterations = 0;
      this->constraint_relaxation_strategy->end_soft_restoration();
   }

   // returns true if the direction is tiny and the full step was accepted
   // IPOPT (BacktrackingLineSearch::FindAcceptableTrialPoint and MonotoneMuUpdate): a tiny step is accepted without
   // globalization test. After two consecutive tiny steps whose constraint dual directions are small, the
   // parameterization (e.g. the barrier parameter) is updated; if it cannot be updated anymore, the problem is solved to
   // the best possible numerical accuracy (STOP_AT_TINY_STEP)
   bool BacktrackingLineSearch::try_tiny_step(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks) {
      if (!this->is_tiny_direction(current_iterate, direction)) {
         this->previous_tiny_step_with_small_dual_direction = false;
         return false;
      }
      DEBUG << "Tiny direction detected, accepting the full step unchecked\n";
      const bool force_parameterization_update = this->previous_tiny_step_with_small_dual_direction;
      bool parameterization_updated;
      try {
         // full step (the fraction-to-boundary rule is accounted for in the direction's step length)
         assemble_trial_iterate(current_iterate, trial_iterate, direction, 1.);
         evaluation_cache.trial_evaluations.reset();
         parameterization_updated = this->constraint_relaxation_strategy->accept_iterate_unconditionally(statistics, model, current_iterate,
            trial_iterate, direction, direction.primal_dual_step_length, force_parameterization_update,
            evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations, warmstart_information, user_callbacks);
      }
      catch (const EvaluationError&) {
         DEBUG << "An evaluation error occurred at the tiny step, falling back to the line search\n";
         this->previous_tiny_step_with_small_dual_direction = false;
         return false;
      }
      this->previous_tiny_step_with_small_dual_direction =
         (norm_inf(direction.multipliers.constraints) < BacktrackingLineSearch::tiny_step_dual_tolerance);
      statistics.set("Steplength", 1.);
      statistics.set("||Step||", direction.primal_dual_step_length * direction.norm);
      statistics.set("LS", 1);
      statistics.set("Status", std::string(symbols::check) + " (tiny)");

      if (force_parameterization_update && !parameterization_updated && trial_iterate.status == SolutionStatus::NOT_OPTIMAL) {
         DEBUG << "Tiny steps and the parameterization cannot be updated: terminating\n";
         trial_iterate.status = this->small_step_status(model, trial_iterate, evaluation_cache.trial_evaluations);
      }
      set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
      set_dual_residuals_statistics(statistics, trial_iterate);
      statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
      if (Logger::level() == INFO) {
         statistics.print_current_line();
      }
      return true;
   }

   bool BacktrackingLineSearch::is_tiny_direction(const Iterate& current_iterate, const Direction& direction) const {
      constexpr double macheps = std::numeric_limits<double>::epsilon();
      for (size_t variable_index: Range(current_iterate.number_variables)) {
         if (std::abs(direction.primals[variable_index]) / (1. + std::abs(current_iterate.primals[variable_index])) >=
               this->tiny_step_factor * macheps) {
            return false;
         }
      }
      // large infeasibility: the starting point may be a local minimizer of the infeasibility.
      // IPOPT (DetectTinyStep) tests the constraint violation of the reformulation (theta), not the termination residual
      if (current_iterate.progress.infeasibility > BacktrackingLineSearch::tiny_step_infeasibility_threshold) {
         return false;
      }
      return true;
   }

   // watchdog bookkeeping, performed once the direction at the current iterate is known
   void BacktrackingLineSearch::update_watchdog_state(const Iterate& current_iterate, const Direction& direction,
         const Evaluations& current_evaluations) {
      if (this->watchdog_shortened_iterations_trigger == 0) {
         return;
      }
      // the watchdog is active in the optimality phase only
      if (this->constraint_relaxation_strategy->solving_feasibility_problem()) {
         this->stop_watchdog();
         return;
      }
      // if the parameterization (e.g. the barrier parameter) changed, the reference values are meaningless (IPOPT)
      const size_t number_parameterization_updates = this->constraint_relaxation_strategy->get_number_parameterization_updates();
      if (number_parameterization_updates != this->last_number_parameterization_updates) {
         this->last_number_parameterization_updates = number_parameterization_updates;
         this->stop_watchdog();
      }
      // start the watchdog: store the reference iterate, its evaluations and its direction
      if (!this->in_watchdog && this->watchdog_shortened_iterations_trigger <= this->number_shortened_iterations) {
         DEBUG << "Starting the watchdog after " << this->number_shortened_iterations << " shortened steps\n";
         this->in_watchdog = true;
         this->watchdog_trial_iterations = 0;
         this->watchdog_iterate = current_iterate;
         this->watchdog_evaluations = current_evaluations;
         this->watchdog_direction = direction;
      }
   }

   // in the watchdog: try the full step. Returns true if a trial iterate was produced: either it is acceptable wrt the
   // watchdog iterate (the watchdog succeeded) or it is accepted without globalization test (within the watchdog trial
   // budget). Returns false if the watchdog failed: the current iterate is then reverted to the watchdog iterate
   bool BacktrackingLineSearch::take_watchdog_step(Statistics& statistics, const Model& model, Iterate& current_iterate,
         Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks) {
      assert(this->in_watchdog && this->watchdog_iterate.has_value() && this->watchdog_evaluations.has_value());
      // a tiny step in the watchdog: go back to the watchdog iterate (IPOPT)
      if (!this->is_tiny_direction(current_iterate, direction)) {
         try {
            // full step (the fraction-to-boundary rule is accounted for in the direction's step length)
            assemble_trial_iterate(current_iterate, trial_iterate, direction, 1.);
            evaluation_cache.trial_evaluations.reset();
            statistics.set("Steplength", 1.);
            statistics.set("||Step||", direction.primal_dual_step_length * direction.norm);
            statistics.set("LS", 1);

            // acceptance wrt the watchdog iterate: reference progress measures and predicted reductions (IPOPT)
            const PredictedReductionModels reference_models =
               this->constraint_relaxation_strategy->build_predicted_reduction_models(*this->watchdog_iterate,
                  this->watchdog_direction, *this->watchdog_evaluations);
            const double reference_step_length = this->watchdog_direction.primal_dual_step_length;
            const ProgressMeasures reference_predicted_reductions = reference_models(reference_step_length,
               /* use_curvature_information = */ false);
            const bool is_acceptable = this->constraint_relaxation_strategy->is_iterate_acceptable(statistics, model,
               *this->watchdog_iterate, trial_iterate, this->watchdog_direction, reference_step_length, false,
               *this->watchdog_evaluations, evaluation_cache.trial_evaluations, reference_predicted_reductions,
               warmstart_information, user_callbacks).accepted;
            bool trial_iterate_accepted = true;
            if (is_acceptable) {
               DEBUG << "Watchdog: the trial iterate is acceptable wrt the watchdog iterate\n";
               this->stop_watchdog();
               this->last_step_was_shortened = false;
            }
            else if (++this->watchdog_trial_iterations <= this->watchdog_max_trial_iterations) {
               // accept the full step without globalization test (the filter is not augmented)
               DEBUG << "Watchdog: accepting the full step unconditionally (trial " << this->watchdog_trial_iterations << ")\n";
               (void) this->constraint_relaxation_strategy->accept_iterate_unconditionally(statistics, model, current_iterate,
                  trial_iterate, direction, direction.primal_dual_step_length, /* force_parameterization_update = */ false,
                  evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations, warmstart_information,
                  user_callbacks);
               statistics.set("Status", "watchdog");
            }
            else {
               // the watchdog trial budget is exhausted: revert (below)
               trial_iterate_accepted = false;
            }
            if (trial_iterate_accepted) {
               set_primal_statistics(statistics, model, trial_iterate, evaluation_cache.trial_evaluations);
               set_dual_residuals_statistics(statistics, trial_iterate);
               statistics.set("Time", Timer::format_to_seconds(statistics.timers.solve.get_elapsed_time()));
               if (Logger::level() == INFO) {
                  statistics.print_current_line();
               }
               return true;
            }
         }
         catch (const EvaluationError&) {
            DEBUG << "Watchdog: an evaluation error occurred\n";
         }
      }
      // the watchdog failed: revert to the watchdog iterate
      DEBUG << "Watchdog failed: reverting to the watchdog iterate\n";
      if (this->print_minor_iterations && Logger::level() == INFO) {
         statistics.set("Status", "watchdog failed");
         statistics.print_current_line();
         statistics.start_new_line();
      }
      this->revert_to_watchdog_iterate(current_iterate, evaluation_cache);
      return false;
   }

   void BacktrackingLineSearch::revert_to_watchdog_iterate(Iterate& current_iterate, EvaluationCache& evaluation_cache) {
      assert(this->in_watchdog && this->watchdog_iterate.has_value() && this->watchdog_evaluations.has_value());
      current_iterate = *this->watchdog_iterate;
      evaluation_cache.current_evaluations = *this->watchdog_evaluations;
      this->stop_watchdog();
   }

   void BacktrackingLineSearch::stop_watchdog() {
      this->in_watchdog = false;
      this->watchdog_trial_iterations = 0;
      this->number_shortened_iterations = 0;
   }

   bool BacktrackingLineSearch::compute_second_order_directions(Statistics& statistics, const Model& model,
         Iterate& current_iterate, Iterate& trial_iterate, const Direction& direction, EvaluationCache& evaluation_cache,
         const ProgressMeasures& predicted_reductions, WarmstartInformation& warmstart_information, UserCallbacks& user_callbacks,
         RejectionHistory& rejection_history) const {
      // enter second-order corrections
      DEBUG << "\nEntering second-order corrections\n";

      bool SOC_termination = false;
      bool is_acceptable = false;
      try {
         this->constraint_relaxation_strategy->initialize_second_order_corrections(current_iterate, trial_iterate,
            evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations);
         double old_infeasibility_SOC = trial_iterate.progress.infeasibility;
         size_t SOC_iteration = 1;

         while (!SOC_termination) {
            DEBUG << "\n\tSOC iteration " << SOC_iteration << '\n';

            const Direction& direction_SOC = this->constraint_relaxation_strategy->compute_second_order_correction(statistics,
               current_iterate);
            if (direction_SOC.status == SubproblemStatus::ERROR || !direction_SOC.is_finite()) {
               // terminate the SOCs and keep backtracking
               DEBUG << "The SOC direction could not be computed, resume backtracking\n";
               break;
            }
            assemble_trial_iterate(current_iterate, trial_iterate, direction_SOC, 1.);
            evaluation_cache.trial_evaluations.reset();

            const Decision decision = this->constraint_relaxation_strategy->is_iterate_acceptable(statistics, model,
               current_iterate, trial_iterate, direction /* this is correct, see IPOPT paper */, direction.primal_dual_step_length,
               false, evaluation_cache.current_evaluations, evaluation_cache.trial_evaluations, predicted_reductions,
               warmstart_information, user_callbacks);
            rejection_history.record(decision);
            is_acceptable = decision.accepted;

            if (is_acceptable) {
               // terminate the SOCs and the backtracking
               SOC_termination = true;
               DEBUG << "SOC direction acceptable " << '\n';
            }
            else if (SOC_iteration >= this->SOC_max_iterations ||
                  trial_iterate.progress.infeasibility > this->SOC_infeasibility_fraction * old_infeasibility_SOC) {
               // terminate the SOCs and keep backtracking
               SOC_termination = true;
               DEBUG << "SOC done, resume backtracking " << '\n';
            }
            else {
               // continue the SOCs
               this->constraint_relaxation_strategy->update_second_order_corrections(trial_iterate, evaluation_cache.trial_evaluations);
               old_infeasibility_SOC = trial_iterate.progress.infeasibility;
               ++SOC_iteration;
               DEBUG << "SOC direction rejected, continue SOCs" << '\n';
            }
         }
      }
      catch (const EvaluationError&) {
         // the try block wraps the whole SOC loop: an evaluation error terminates the SOCs (the last trial iterate is
         // rejected, since is_acceptable was not set), and the backtracking resumes
         DEBUG << "Evaluation error in the SOCs, resume backtracking\n";
      }
      return is_acceptable;
   }

   bool BacktrackingLineSearch::coincide(const Vector<double>& current_primals, const Vector<double>& trial_primals) {
      for (size_t variable_index: Range(current_primals.size())) {
         if (trial_primals[variable_index] != current_primals[variable_index]) {
            return false;
         }
      }
      return true;
   }

   void BacktrackingLineSearch::check_unboundedness(const Direction& direction) {
      if (direction.status == SubproblemStatus::UNBOUNDED_PROBLEM) {
         throw std::runtime_error("The subproblem is unbounded, this should not happen. If the subproblem has curvature,"
            "use regularization. If not, use a trust-region method.\n");
      }
   }
} // namespace