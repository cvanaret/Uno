// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "FletcherFilterMethod.hpp"
#include "Filter.hpp"
#include "ingredients/globalization_strategies/ProgressMeasures.hpp"
#include "optimization/Iterate.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"
#include "tools/Symbols.hpp"

namespace uno {
   FletcherFilterMethod::FletcherFilterMethod(const Options& options):
         FilterMethod(options),
         sufficient_infeasibility_decrease_factor(options.get_double("filter_sufficient_infeasibility_decrease_factor")),
         switch_back_infeasibility_threshold(options.get_double("filter_switch_back_infeasibility_threshold")),
         filter_reset_iteration_threshold(options.get_unsigned_int("filter_reset_iteration_threshold")),
         max_number_filter_resets(options.get_unsigned_int("fletcher_filter_max_number_resets")) {
   }

   // filter reset heuristic (as in the Waechter filter method, IPOPT): old entries of the filter may block the progress of
   // the iterates. When trial iterates were rejected by the filter in filter_reset_iteration_threshold consecutive
   // iterations, the filter is emptied. The number of resets is bounded (max_number_filter_resets): from the last reset on,
   // the filter is monotone and the global convergence theory (FLT) applies to the tail of the sequence
   void FletcherFilterMethod::possibly_reset_filter() {
      if (this->number_filter_resets < this->max_number_filter_resets) {
         if (this->last_rejection_due_to_filter) {
            ++this->number_successive_filter_rejections;
            if (this->filter_reset_iteration_threshold <= this->number_successive_filter_rejections) {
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
      this->last_rejection_due_to_filter = false;
   }

   Decision FletcherFilterMethod::is_iterate_acceptable(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reductions, double /*objective_multiplier*/) {
      // in filter methods, we construct an unconstrained measure by ignoring infeasibility and scaling the objective measure by 1
      const double current_merit = unconstrained_merit_function(current_progress);
      const double trial_merit = unconstrained_merit_function(trial_progress);
      const double merit_predicted_reduction = unconstrained_merit_function(predicted_reductions);
      DEBUG << "Current: (infeasibility, objective + auxiliary) = (" << current_progress.infeasibility << ", " << current_merit << ")\n";
      DEBUG << "Trial:   (infeasibility, objective + auxiliary) = (" << trial_progress.infeasibility << ", " << trial_merit << ")\n";
      DEBUG << "Current filter:\n" << this->filter << '\n';
      DEBUG << "Unconstrained predicted reduction = " << merit_predicted_reduction << '\n';

      std::string scenario;
      Decision decision{};
      if (!this->filter.acceptable_wrt_infeasibility_upper_bound(trial_progress.infeasibility)) {
         DEBUG << "Trial iterate not acceptable wrt infeasibility upper bound\n";
         scenario = "upper bound";
         decision = Decision::reject(RejectionReason::INFEASIBILITY_UPPER_BOUND);
      }
      // now acceptable wrt infeasibility upper bound
      else if (!this->filter.filter_acceptable(trial_progress.infeasibility, trial_merit)) {
         DEBUG << "Trial iterate not filter acceptable\n";
         scenario = "filter";
         decision = Decision::reject(RejectionReason::FILTER);
      }
      // now filter acceptable
      else if (!this->filter.acceptable_wrt_current_iterate(current_progress.infeasibility, current_merit,
         trial_progress.infeasibility, trial_merit)) {
         DEBUG << "Trial iterate not acceptable with respect to current point\n";
         scenario = "current";
         decision = Decision::reject(RejectionReason::CURRENT_ITERATE);
      }
      // now acceptable wrt current iterate
      // switching condition: check whether the unconstrained predicted reduction is sufficiently positive
      else if (this->switching_condition(merit_predicted_reduction, predicted_reductions.step_length, current_progress.infeasibility)) {
         // unconstrained Armijo sufficient decrease condition: predicted reduction should be positive (f-type)
         const double actual_merit_reduction = this->compute_actual_reduction(current_merit, trial_merit);
         DEBUG << "Unconstrained actual reduction = " << actual_merit_reduction << '\n';
         if (this->armijo_sufficient_decrease(merit_predicted_reduction, actual_merit_reduction)) {
            DEBUG << "Trial iterate (f-type) was accepted by satisfying the Armijo condition\n";
            decision = Decision::accept(AcceptanceType::F_TYPE);
         }
         else { // switching condition holds, but not Armijo condition
            DEBUG << "Trial iterate (f-type) was rejected by violating the Armijo condition\n";
            decision = Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
         }
         scenario = "f-type";
      }
      // switching condition violated at a feasible iterate: the predicted reduction is nonpositive
      else if (!SwitchingMethod::allows_h_type_iterate(current_progress.infeasibility)) {
         DEBUG << "Trial iterate rejected: nonpositive predicted reduction at a feasible iterate\n";
         scenario = "h-type at h=0";
         decision = Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
      }
      else if (!this->h_type_iterates_allowed) {
         DEBUG << "Trial iterate rejected: h-type step too long wrt the infeasibility\n";
         scenario = "h-type, long step";
         decision = Decision::reject(RejectionReason::H_TYPE_STEP_TOO_LONG);
      }
      // switching condition violated: predicted reduction is not promising (h-type)
      else {
         DEBUG << "Trial iterate (h-type) was accepted by violating the switching condition\n";
         decision = Decision::accept(AcceptanceType::H_TYPE);
         scenario = "h-type";
      }
      if (!decision.accepted) {
         this->last_rejection_due_to_filter = (decision.reason == RejectionReason::FILTER);
      }
      statistics.set("Status", std::string(decision.accepted ? symbols::check : symbols::fail) + " (" + scenario + ")");
      return decision;
   }

   void FletcherFilterMethod::register_accepted_iterate(Statistics& /*statistics*/, const ProgressMeasures& current_progress,
         const ProgressMeasures& /*trial_progress*/, const ProgressMeasures& /*predicted_reductions*/,
         double /*objective_multiplier*/, const Decision& decision) {
      if (decision.type == AcceptanceType::H_TYPE) {
         this->filter.add(current_progress.infeasibility, unconstrained_merit_function(current_progress));
         DEBUG << "Current iterate was added to the filter\n";
      }
   }

   bool FletcherFilterMethod::is_infeasibility_sufficiently_reduced(const Iterate& trial_iterate,
         double reference_infeasibility) const {
      if (this->sufficient_infeasibility_decrease_factor * reference_infeasibility < trial_iterate.scaled_residuals.primal_infeasibility) {
         return false;
      }
      // the trial infeasibility improves upon the best known infeasibility. This test is stronger than FLT's (acceptable
      // to the filter) and avoids switching phases too often
      const double trial_infeasibility = trial_iterate.progress.infeasibility;
      if (this->filter.infeasibility_sufficient_reduction(this->filter.get_smallest_infeasibility(), trial_infeasibility)) {
         return true;
      }
      // the smallest infeasibility of the filter may be at roundoff level: once the trial iterate is essentially feasible,
      // acceptability to the filter (FLT) suffices
      return trial_infeasibility <= this->switch_back_infeasibility_threshold &&
         this->filter.acceptable_wrt_infeasibility_upper_bound(trial_infeasibility) &&
         this->filter.filter_acceptable(trial_infeasibility, unconstrained_merit_function(trial_iterate.progress));
   }

   std::string FletcherFilterMethod::get_name() const {
      return "Fletcher-filter";
   }
} // namespace