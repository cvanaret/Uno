// Copyright (c) 2024 David Kiessling, Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include "FunnelMethod.hpp"
#include "../../ProgressMeasures.hpp"
#include "optimization/Iterate.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"
#include "tools/Symbols.hpp"

namespace uno {
   FunnelMethod::FunnelMethod(const Options& options) :
         SwitchingMethod(options),
         funnel(options),
         parameters({
            options.get_double("funnel_ubd"),
            options.get_double("funnel_fact"),
            options.get_double("funnel_beta"),
            options.get_double("funnel_gamma"),
         }),
         require_acceptance_wrt_current_iterate(options.get_bool("funnel_require_acceptance_wrt_current_iterate")) {
   }

   void FunnelMethod::initialize(Statistics& statistics, const Iterate& initial_iterate) {
      const double upper_bound = std::max(this->parameters.initial_upper_bound, this->parameters.infeasibility_factor * initial_iterate.progress.infeasibility);
      this->funnel.set_infeasibility_upper_bound(upper_bound);
      DEBUG << "Current funnel width: " << this->funnel.current_width() << '\n';

      statistics.add_column("Funnel", Statistics::double_width, 2, /* is_extended = */ true);
      statistics.set("Funnel", this->funnel.current_width());
   }

   Decision FunnelMethod::is_iterate_acceptable(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& predicted_reduction, double /*objective_multiplier*/) {
      statistics.set("Funnel", this->funnel.current_width());
      // in filter and funnel methods, we construct an unconstrained measure by ignoring infeasibility and scaling the objective measure by 1
      const double current_merit = unconstrained_merit_function(current_progress);
      const double trial_merit = unconstrained_merit_function(trial_progress);
      const double merit_predicted_reduction = unconstrained_merit_function(predicted_reduction);
      DEBUG << "Current: (infeasibility, objective + auxiliary) = (" << current_progress.infeasibility << ", " << current_merit << ")\n";
      DEBUG << "Trial:   (infeasibility, objective + auxiliary) = (" << trial_progress.infeasibility << ", " << trial_merit << ")\n";
      DEBUG << "Unconstrained predicted reduction = " << merit_predicted_reduction << '\n';

      std::string scenario;
      Decision decision{};
      if (this->funnel.acceptable(trial_progress.infeasibility)) {
         // IF require_acceptance_wrt_current_iterate == false, then condition always fulfilled, we never check
         // If true, then first part is false, and we always check wrt current iterate
         if (!this->require_acceptance_wrt_current_iterate ||
             this->acceptable_wrt_current_iterate(current_progress.infeasibility, current_merit, trial_progress.infeasibility, trial_merit)) {
            // f-type step
            if (this->switching_condition(merit_predicted_reduction, predicted_reduction.step_length, current_progress.infeasibility)) {
               DEBUG << "Trial iterate satisfies switching condition\n";
               // unconstrained Armijo sufficient decrease condition (predicted reduction should be positive)
               const double objective_actual_reduction = this->compute_actual_reduction(current_merit, trial_merit);
               DEBUG << "Unconstrained actual reduction = " << objective_actual_reduction << '\n';
               if (this->armijo_sufficient_decrease(merit_predicted_reduction, objective_actual_reduction)) {
                  DEBUG << "Trial iterate (f-type) was ACCEPTED by satisfying Armijo condition\n";
                  decision = Decision::accept(AcceptanceType::F_TYPE);
               }
               else { // switching condition holds, but not Armijo condition
                  DEBUG << "Trial iterate (f-type) was REJECTED by violating the Armijo condition\n";
                  decision = Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
               }
               scenario = "f-type";
            }
            // switching condition violated at a feasible iterate: the predicted reduction is nonpositive
            else if (!SwitchingMethod::allows_h_type_iterate(current_progress.infeasibility)) {
               DEBUG << "\t\tTrial iterate rejected: nonpositive predicted reduction at a feasible iterate\n";
               scenario = "h-type at h=0";
               decision = Decision::reject(RejectionReason::SUFFICIENT_DECREASE);
            }
            // h-type step
            else if (this->funnel.sufficient_decrease_condition(trial_progress.infeasibility)) {
               // trust region: the h-type step must be short wrt the infeasibility
               if (!this->h_type_iterates_allowed) {
                  DEBUG << "\t\tTrial iterate REJECTED: h-type step too long wrt the infeasibility\n";
                  scenario = "h-type, long step";
                  decision = Decision::reject(RejectionReason::H_TYPE_STEP_TOO_LONG);
               }
               else {
                  DEBUG << "\t\tTrial iterate  (h-type) ACCEPTED by violating the switching condition ...\n";
                  decision = Decision::accept(AcceptanceType::H_TYPE);
                  scenario = "h-type";
               }
            }
            else {
               DEBUG << "\t\tTrial iterate REJECTED by violating switching and funnel sufficient decrease condition\n";
               scenario = "funnel";
               decision = Decision::reject(RejectionReason::FUNNEL);
            }
         }
         else {
            DEBUG << "Trial iterate not acceptable with respect to current point\n";
            scenario = "current";
            decision = Decision::reject(RejectionReason::CURRENT_ITERATE);
         }
      }
      else {
         DEBUG << "\t\tTrial iterate REJECTED. Not in funnel\n";
         scenario = "funnel";
         decision = Decision::reject(RejectionReason::FUNNEL);
      }

      statistics.set("Status", std::string(decision.accepted ? symbols::check : symbols::fail) + " (" + scenario + ")");
      return decision;
   }

   void FunnelMethod::register_accepted_iterate(Statistics& statistics, const ProgressMeasures& current_progress,
         const ProgressMeasures& trial_progress, const ProgressMeasures& /*predicted_reductions*/,
         double /*objective_multiplier*/, const Decision& decision) {
      if (decision.type == AcceptanceType::NONE) {
         return;
      }
      if (decision.type == AcceptanceType::H_TYPE) {
         DEBUG << "\t\tEntering funnel reduction mechanism\n";
         this->funnel.update(current_progress.infeasibility, trial_progress.infeasibility);
         statistics.set("Funnel", this->funnel.current_width());
      }
      this->funnel.print();
   }

   bool FunnelMethod::is_infeasibility_sufficiently_reduced(const Iterate& trial_iterate, double reference_infeasibility) const {
      return this->funnel.acceptable(trial_iterate.progress.infeasibility) &&
         trial_iterate.scaled_residuals.primal_infeasibility <= this->parameters.beta * reference_infeasibility;
   }

   void FunnelMethod::reset() {
      // do nothing
   }

   // the width of the funnel plays the role of FLT's tau (trial iterates satisfy h <= width)
   double FunnelMethod::h_type_reference_infeasibility() const {
      return this->funnel.current_width();
   }

   void FunnelMethod::avoid_cycling_back_to(const ProgressMeasures& current_progress_measures) {
      DEBUG << "Funnel is reduced\n";
      this->funnel.update_restoration(current_progress_measures.infeasibility);
   }

   // check acceptability wrt current point
   bool FunnelMethod::acceptable_wrt_current_iterate(double current_infeasibility, double current_objective, double trial_infeasibility,
         double trial_objective) const {
      return this->infeasibility_sufficient_reduction(current_infeasibility, trial_infeasibility) ||
         this->objective_sufficient_reduction(current_objective, trial_objective, trial_infeasibility);
   }

   bool FunnelMethod::infeasibility_sufficient_reduction(double current_infeasibility, double trial_infeasibility) const {
      return (trial_infeasibility < this->parameters.beta * current_infeasibility);
   }

   bool FunnelMethod::objective_sufficient_reduction(double current_objective, double trial_objective, double trial_infeasibility) const {
      return (trial_objective <= current_objective - this->parameters.gamma * trial_infeasibility);
   }

   std::string FunnelMethod::get_name() const {
      return "funnel";
   }
} // namespace