// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_INEQUALITYHANDLINGMETHOD_H
#define UNO_INEQUALITYHANDLINGMETHOD_H

#include <optional>
#include <stdexcept>
#include <string>
#include "ingredients/globalization_strategies/PredictedReductionModels.hpp"
#include "linear_algebra/Norm.hpp"

namespace uno {
   // forward declarations
   class Direction;
   class Evaluations;
   class Iterate;
   class l1RelaxedProblem;
   class Multipliers;
   class OptimizationProblem;
   class Options;
   class Statistics;
   template <typename T>
   class Vector;
   class WarmstartInformation;

   // the PhaseHandoff class is an object that is exchanged between phases. It is exported from the optimality
   // InequalityHandlingMethod and imported by the restoration InequalityHandlingMethod in FeasibilityRestoration
   struct PhaseHandoff {
      std::optional<double> barrier_parameter; // set by barrier methods only
   };
   
   class InequalityHandlingMethod {
   public:
      InequalityHandlingMethod(const OptimizationProblem& problem, const Options& options);
      virtual ~InequalityHandlingMethod() = default;

      virtual void initialize_memory() = 0;
      virtual void initialize_statistics(Statistics& statistics) = 0;
      virtual void create_initial_iterate(Iterate& iterate, Evaluations& evaluations, double multipliers_threshold) const = 0;

      [[nodiscard]] virtual const OptimizationProblem& reformulated_problem() const = 0;
      [[nodiscard]] virtual bool update_parameterization(Statistics& statistics, const Iterate& current_iterate,
         Evaluations& evaluations) = 0;
      // unconditional update of the parameterization (e.g. after tiny steps). Returns true if it changed
      [[nodiscard]] virtual bool force_parameterization_update(Statistics& statistics) = 0;
      [[nodiscard]] virtual const Direction& solve(Statistics& statistics, const Iterate& current_iterate,
         double trust_region_radius, const Vector<double>& initial_point, Evaluations& current_evaluations,
         const WarmstartInformation& warmstart_information) = 0;

      virtual void import_handoff(const PhaseHandoff& handoff, Iterate& current_iterate) = 0;
      [[nodiscard]] virtual PhaseHandoff export_handoff() const = 0;
      // upon a phase switch, the incoming iterate may lie outside the (dynamically relaxed) bounds of this phase:
      // methods that maintain internal bounds relax them to strictly contain the iterate. No-op by default
      virtual void relax_bounds_around(const Iterate& /*iterate*/) const { }
      // the bound relaxations made while a trial iterate is tested are provisional: they are kept if the trial iterate is
      // definitely accepted, and undone otherwise (see TrialBoundRelaxations). No-op by default
      virtual void begin_trial_bound_relaxations() const { }
      virtual void commit_trial_bound_relaxations() const { }
      // returns true if relaxed bounds were restored
      virtual bool discard_trial_bound_relaxations() const { return false; }
      virtual void set_elastic_variable_values(const l1RelaxedProblem& problem, Iterate& current_iterate, Evaluations& evaluations) = 0;
      [[nodiscard]] virtual double proximal_coefficient() const = 0;

      [[nodiscard]] virtual bool has_second_order_corrections() const = 0;
      virtual void initialize_second_order_corrections(const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) = 0;
      [[nodiscard]] virtual const Direction& compute_second_order_correction(Statistics& statistics, const Iterate& current_iterate) = 0;
      virtual void update_second_order_corrections(const Iterate& trial_iterate, Evaluations& trial_evaluations) = 0;

      virtual void compute_bound_dual_direction(const Vector<double>& current_primals, const Multipliers& current_multipliers,
         const Vector<double>& direction_primals, Multipliers& direction_multipliers, double& bound_dual_step_length) const = 0;

      [[nodiscard]] virtual PredictedReductionModels build_predicted_reduction_models(const Iterate& current_iterate,
         const Direction& direction, Evaluations& current_evaluations) const = 0;
      virtual void notify_trial_iterate(Statistics& statistics, const Iterate& current_iterate, const Iterate& trial_iterate,
         Evaluations& current_evaluations, Evaluations& trial_evaluations) = 0;

      // square problem (as many free variables as equality constraints, IPOPT's IsSquareProblem): the constraint
      // multipliers are recomputed as least-squares estimates at each accepted iterate (IPOPT's ComputeFeasibilityMultipliers)
      virtual void update_multipliers_of_square_problem(Iterate& /*iterate*/, Evaluations& /*evaluations*/,
         double /*multipliers_threshold*/) { }
      // primal infeasibility of the reformulated problem, as used in the restoration switching test
      [[nodiscard]] virtual double compute_reformulation_infeasibility(const Iterate& iterate, Evaluations& evaluations) const = 0;
      // primal-dual error of the reformulated problem, as used by the soft restoration phase of the line search (IPOPT).
      // Only methods that provide it support the soft restoration phase
      [[nodiscard]] virtual bool provides_primal_dual_system_error() const { return false; }
      [[nodiscard]] virtual double primal_dual_system_error(const Iterate& /*iterate*/, Evaluations& /*evaluations*/) const {
         throw std::runtime_error("The inequality handling method does not provide a primal-dual error");
      }

      [[nodiscard]] virtual std::string get_name() const = 0;
      // reset the Hessian approximation (quasi-Newton). Returns true if it changed
      virtual bool reset_hessian_approximation() { return false; }

   protected:
      const OptimizationProblem& problem;
      const Norm progress_norm;
      const Norm residual_norm;
   };
} // namespace

#endif // UNO_INEQUALITYHANDLINGMETHOD_H