// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cmath>
#include "WaechterFilterMethod.hpp"
#include "Filter.hpp"
#include "ingredients/globalization_strategies/ProgressMeasures.hpp"
#include "optimization/Iterate.hpp"
#include "tools/Logger.hpp"
#include "options/Options.hpp"
#include "tools/Statistics.hpp"
#include "tools/Symbols.hpp"

namespace uno {
   WaechterFilterMethod::WaechterFilterMethod(const Options& options):
         FilterMethod(options),
         sufficient_infeasibility_decrease_factor(options.get_double("filter_sufficient_infeasibility_decrease_factor")),
         primal_tolerance(options.get_double("primal_tolerance")),
         filter_reset_iteration_threshold(options.get_unsigned_int("filter_reset_iteration_threshold")),
         max_number_filter_resets(options.get_unsigned_int("max_number_filter_resets")),
         upper_bound_raise_trigger(options.get_unsigned_int("filter_ubd_raise_trigger")),
         merit_max_increase(options.get_double("filter_merit_max_increase")),
         upper_bound_raise_factor(options.get_double("filter_ubd_raise_factor")),
         max_number_upper_bound_raises(options.get_unsigned_int("filter_ubd_max_raises")) {
   }

   void WaechterFilterMethod::initialize(Statistics& statistics, const Iterate& initial_iterate) {
      this->initial_infeasibility = initial_iterate.progress.infeasibility;
      FilterMethod::initialize(statistics, initial_iterate);
      // the upper bound was (re)initialized: restart the adaptive mechanism
      this->number_upper_bound_raises = 0;
      this->upper_bound_limited_step_streak = 0;
   }

   Decision WaechterFilterMethod::is_iterate_acceptable(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reductions, double /*objective_multiplier*/) {
      // in filter methods, we construct an unconstrained measure by ignoring infeasibility and scaling the objective measure by 1
      const double current_merit = unconstrained_merit_function(current_progress);
      const double trial_merit = unconstrained_merit_function(trial_progress);
      const double merit_predicted_reduction = unconstrained_merit_function(predicted_reductions);
      DEBUG << "Current (infeasibility, objective + auxiliary) = (" << current_progress.infeasibility << ", " << current_merit << ")\n";
      DEBUG << "Trial   (infeasibility, objective + auxiliary) = (" << trial_progress.infeasibility << ", " << trial_merit << ")\n";
      DEBUG << "Current filter:\n" << this->filter;
      DEBUG << "Unconstrained predicted reduction = " << merit_predicted_reduction << '\n';

      if (!this->filter.acceptable_wrt_infeasibility_upper_bound(trial_progress.infeasibility)) {
         DEBUG << "Trial iterate not acceptable wrt infeasibility upper bound\n";
         statistics.set("Status", std::string(symbols::fail) + " (upper bound)");
         return Decision::reject(RejectionReason::INFEASIBILITY_UPPER_BOUND);
      }
      // now acceptable wrt infeasibility upper bound

      const double actual_merit_reduction = this->compute_actual_reduction(current_merit, trial_merit);
      DEBUG << "Unconstrained actual reduction = " << actual_merit_reduction << '\n';

      const bool small_infeasibility = current_progress.infeasibility <= this->small_infeasibility_threshold();
      const bool switching = (0. < merit_predicted_reduction) && this->switching_condition(merit_predicted_reduction,
         predicted_reductions.step_length, current_progress.infeasibility);
      const bool sufficient_decrease = this->armijo_sufficient_decrease(merit_predicted_reduction, actual_merit_reduction);

      // switching condition: the unconstrained predicted reduction is sufficiently positive
      if (switching && small_infeasibility) {
         DEBUG << "Switching condition satisfied\n";
         // unconstrained Armijo sufficient decrease condition: predicted reduction should be positive (f-type)
         if (sufficient_decrease) {
            DEBUG << "Trial iterate (f-type) was accepted by satisfying Armijo condition\n";
            statistics.set("Status", std::string(symbols::check) + " (f-type)");
         }
         else {
            DEBUG << "Armijo condition not satisfied\n";
            statistics.set("Status", std::string(symbols::fail) + " (Armijo)");
            this->last_rejection_due_to_filter = false;
            return Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
         }
      }
      else if (!SwitchingMethod::allows_h_type_iterate(current_progress.infeasibility)) {
         DEBUG << "Trial iterate rejected: nonpositive predicted reduction at a feasible iterate\n";
         statistics.set("Status", std::string(symbols::fail) + " (h-type at h=0)");
         this->last_rejection_due_to_filter = false;
         return Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
      }
      else {
         DEBUG << "Switching condition violated\n";
         // IPOPT (obj_max_inc): reject a merit that increases by too many orders of magnitude, otherwise a reduction of
         // the infeasibility can be traded for an astronomical increase of the objective
         if (current_merit < trial_merit) {
            const double magnitude = (10. < std::abs(current_merit)) ? std::log10(std::abs(current_merit)) : 1.;
            if (this->merit_max_increase + magnitude < std::log10(trial_merit - current_merit)) {
               DEBUG << "Trial iterate (h-type) rejected: the merit increases too rapidly\n";
               statistics.set("Status", std::string(symbols::fail) + " (merit increase)");
               this->last_rejection_due_to_filter = false;
               return Decision::reject(RejectionReason::CURRENT_ITERATE);
            }
         }
         if (this->filter.acceptable_wrt_current_iterate(current_progress.infeasibility, current_merit,
               trial_progress.infeasibility, trial_merit)) {
            DEBUG << "Trial iterate (h-type) acceptable with respect to current point\n";
            statistics.set("Status", std::string(symbols::check) + " (h-type)");
         }
         else {
            DEBUG << "Trial iterate (h-type) not acceptable with respect to current point\n";
            statistics.set("Status", std::string(symbols::fail) + " (current)");
            this->last_rejection_due_to_filter = false;
            return Decision::reject(RejectionReason::CURRENT_ITERATE);
         }
      }

      // check acceptability wrt filter
      if (!this->filter.filter_acceptable(trial_progress.infeasibility, trial_merit)) {
         DEBUG << "Trial iterate not filter acceptable\n";
         statistics.set("Status", std::string(symbols::fail) + " (filter)");
         this->last_rejection_due_to_filter = true;
         return Decision::reject(RejectionReason::FILTER);
      }
      // now filter acceptable

      // trust region: an h-type step (switching condition violated, as in FLT) must be short wrt the infeasibility. Steps
      // that satisfy the switching condition at a non-small infeasibility are not concerned: FLT's argument only involves
      // infeasibilities h -> 0, which are eventually small
      if (!switching && !this->h_type_iterates_allowed) {
         DEBUG << "Trial iterate rejected: h-type step too long wrt the infeasibility\n";
         statistics.set("Status", std::string(symbols::fail) + " (h-type, long step)");
         this->last_rejection_due_to_filter = false;
         return Decision::reject(RejectionReason::H_TYPE_STEP_TOO_LONG);
      }

      // the filter is augmented unless the switching and Armijo conditions hold (Wächter & Biegler, eq. (19) and (20)),
      // even when the infeasibility is not small (the trial iterate was then tested as an h-type iterate)
      return Decision::accept((switching && sufficient_decrease) ? AcceptanceType::F_TYPE : AcceptanceType::H_TYPE);
   }

   void WaechterFilterMethod::register_accepted_iterate(Statistics& /*statistics*/, const ProgressMeasures& current_progress,
         const ProgressMeasures& /*trial_progress*/, const ProgressMeasures& /*predicted_reductions*/,
         double /*objective_multiplier*/, const Decision& decision) {
      if (decision.type == AcceptanceType::NONE) {
         return;
      }
      // filter reset heuristic
      if (this->number_filter_resets < this->max_number_filter_resets) {
         if (this->last_rejection_due_to_filter) {
            ++this->number_successive_filter_rejections;
            if (this->number_successive_filter_rejections >= this->filter_reset_iteration_threshold) {
               DEBUG << "Resetting the filter\n";
               this->filter.reset();
               ++this->number_filter_resets;
               this->number_successive_filter_rejections = 0;
            }
         }
         else {
            this->number_successive_filter_rejections = 0;
         }
      }
      else {
         DEBUG << "The filter cannot be reset (max number of resets exceeded)\n";
      }
      this->last_rejection_due_to_filter = false;

      // possibly augment the filter
      if (decision.type == AcceptanceType::H_TYPE) {
         DEBUG << "Adding current iterate to the filter\n";
         this->filter.add(current_progress.infeasibility, unconstrained_merit_function(current_progress));
      }
   }

   // IPOPT (FilterLSAcceptor::CheckAcceptabilityOfTrialPoint with alpha_primal_test = 0): with zero predicted reduction,
   // the switching condition does not hold and the h-type tests apply. The filter and the reset heuristic are left
   // untouched (no rejection bookkeeping either, unlike is_iterate_acceptable)
   bool WaechterFilterMethod::is_acceptable_without_predicted_reduction(const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress) const {
      // as in the regular test, no h-type iterate at a feasible current iterate (the merit must decrease sufficiently)
      if (!SwitchingMethod::allows_h_type_iterate(current_progress.infeasibility)) {
         return false;
      }
      const double current_merit = unconstrained_merit_function(current_progress);
      const double trial_merit = unconstrained_merit_function(trial_progress);
      if (!this->filter.acceptable_wrt_infeasibility_upper_bound(trial_progress.infeasibility)) {
         return false;
      }
      // IPOPT (obj_max_inc)
      if (current_merit < trial_merit) {
         const double magnitude = (10. < std::abs(current_merit)) ? std::log10(std::abs(current_merit)) : 1.;
         if (this->merit_max_increase + magnitude < std::log10(trial_merit - current_merit)) {
            return false;
         }
      }
      return this->filter.acceptable_wrt_current_iterate(current_progress.infeasibility, current_merit,
            trial_progress.infeasibility, trial_merit) &&
         this->filter.filter_acceptable(trial_progress.infeasibility, trial_merit);
   }

   bool WaechterFilterMethod::is_acceptable_wrt_reference_iterate(const ProgressMeasures& reference_progress,
         const ProgressMeasures& trial_progress) const {
      return this->filter.acceptable_wrt_current_iterate(reference_progress.infeasibility,
         unconstrained_merit_function(reference_progress), trial_progress.infeasibility,
         unconstrained_merit_function(trial_progress));
   }

   // a step limited by the upper bound only: its trial iterates were all rejected by the upper bound, except possibly
   // the last one (the accepted step is shorter only because of the upper bound)
   void WaechterFilterMethod::notify_step_limited_by(RejectionReason sole_rejection_reason) {
      if (sole_rejection_reason != RejectionReason::INFEASIBILITY_UPPER_BOUND) {
         this->upper_bound_limited_step_streak = 0;
         return;
      }
      ++this->upper_bound_limited_step_streak;
      if (0 < this->upper_bound_raise_trigger && this->upper_bound_raise_trigger <= this->upper_bound_limited_step_streak) {
         this->raise_infeasibility_upper_bound();
      }
   }

   void WaechterFilterMethod::raise_infeasibility_upper_bound() {
      if (this->max_number_upper_bound_raises <= this->number_upper_bound_raises || this->upper_bound_raise_factor <= 1.) {
         return;
      }
      const double old_upper_bound = this->filter.get_infeasibility_upper_bound();
      const double new_upper_bound = this->upper_bound_raise_factor * old_upper_bound;
      if (!is_finite(new_upper_bound)) {
         return;
      }
      // the raised value is also the one restored upon filter reset
      this->filter.set_infeasibility_upper_bound(new_upper_bound);
      ++this->number_upper_bound_raises;
      this->upper_bound_limited_step_streak = 0;
      INFO << "Filter: infeasibility upper bound raised from " << old_upper_bound << " to " << new_upper_bound << " (raise " <<
         this->number_upper_bound_raises << " of " << this->max_number_upper_bound_raises << "): " << this->upper_bound_raise_trigger <<
         " consecutive steps limited by the upper bound\n";
   }

   // the restoration iterate is handed back to the optimality phase if
   // - its primal infeasibility (residual norm, the same measure as the reference infeasibility) is sufficiently reduced,
   //   or below the primal tolerance: inf_pr <= max(kappa_resto inf_pr_ref, min(tol, constr_viol_tol)) (IPOPT,
   //   RestoConvergenceCheck; kappa_resto = 0 disables the test);
   // - its infeasibility does not exceed theta_max: in the theory (Wächter & Biegler), the initial filter is
   //   F_0 = {theta >= theta_max} and the new iterate must lie outside the filter. IPOPT does not test theta_max here;
   // - it is acceptable to the optimality filter (IPOPT, RestoFilterConvergenceCheck)
   bool WaechterFilterMethod::is_infeasibility_sufficiently_reduced(const Iterate& trial_iterate, double reference_infeasibility) const {
      const double maximum_infeasibility = (this->sufficient_infeasibility_decrease_factor == 0.) ? 0. :
         std::max(this->sufficient_infeasibility_decrease_factor * reference_infeasibility, this->primal_tolerance);
      DEBUG << "Testing whether " << trial_iterate.scaled_residuals.primal_infeasibility << " <= max(" <<
         this->sufficient_infeasibility_decrease_factor << "*" << reference_infeasibility << ", " << this->primal_tolerance <<
         ") = " << maximum_infeasibility << '\n';
      return trial_iterate.scaled_residuals.primal_infeasibility <= maximum_infeasibility &&
         this->filter.acceptable_wrt_infeasibility_upper_bound(trial_iterate.progress.infeasibility) &&
         this->filter.filter_acceptable(trial_iterate.progress.infeasibility, unconstrained_merit_function(trial_iterate.progress));
   }

   // IPOPT: theta_min = theta_min_fact * max(1, theta(x_0)), where x_0 is the point at which this filter was initialized
   // (the initial point, or the first restoration iterate for the restoration filter)
   double WaechterFilterMethod::small_infeasibility_threshold() const {
      return this->small_infeasibility_factor * std::max(1., this->initial_infeasibility);
   }

   std::string WaechterFilterMethod::get_name() const {
      return "Waechter-filter";
   }
} // namespace
