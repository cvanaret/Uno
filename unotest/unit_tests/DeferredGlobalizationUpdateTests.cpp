// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Bug: the filter, the funnel and the penalty parameter were updated within the acceptance test. An accepted trial
// iterate may still be rejected afterwards (e.g. the derivatives cannot be evaluated there), in which case the strategy
// was updated with respect to a trial iterate that was never accepted. The acceptance test (is_iterate_acceptable) now
// has no effect on the filter, the funnel or the merit function; the updates are made by register_accepted_iterate once
// the trial iterate is definitely accepted

#include <gtest/gtest.h>
#include "ingredients/globalization_strategies/MeritFunction.hpp"
#include "ingredients/globalization_strategies/ProgressMeasures.hpp"
#include "ingredients/globalization_strategies/switching_methods/filter_methods/FletcherFilterMethod.hpp"
#include "ingredients/globalization_strategies/switching_methods/filter_methods/WaechterFilterMethod.hpp"
#include "ingredients/globalization_strategies/switching_methods/funnel_methods/FunnelMethod.hpp"
#include "optimization/Iterate.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "tools/Statistics.hpp"

using namespace uno;

namespace {
   ProgressMeasures progress(double infeasibility, double objective, double step_length = 1.) {
      return {infeasibility, [=](double) { return objective; }, 0., step_length};
   }

   Options default_options() {
      Options options;
      DefaultOptions::load(options);
      return options;
   }

   Statistics make_statistics() {
      Statistics statistics{};
      statistics.add_column("Status", Statistics::string_width, 0);
      return statistics;
   }

   template <typename Strategy>
   void initialize(Strategy& strategy, Statistics& statistics, double initial_infeasibility) {
      Iterate initial_iterate(1, 1);
      initial_iterate.progress = progress(initial_infeasibility, 0.);
      strategy.initialize(statistics, initial_iterate);
   }
} // namespace

// h-type trial iterate (zero predicted reduction): the current iterate enters the filter only upon registration
TEST(DeferredGlobalizationUpdate, WaechterFilterAugmentedOnlyUponRegistration) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   WaechterFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(1., 0.);
   const ProgressMeasures trial = progress(0.5, 0.);
   const ProgressMeasures predicted = progress(0., 0.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::H_TYPE);
   // the acceptance test does not modify the filter
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);
   EXPECT_TRUE(method.is_acceptable_without_predicted_reduction(progress(0.6, 1.), progress(1., 0.)));
   // the same trial iterate tested again (e.g. after a failed derivative evaluation) gets the same decision
   EXPECT_TRUE(method.is_iterate_acceptable(statistics, current, trial, progress(0., 0.), 1.).accepted);

   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), 1.);
   // (1, 0) is now in the filter
   EXPECT_FALSE(method.is_acceptable_without_predicted_reduction(progress(0.6, 1.), progress(1., 0.)));
}

// f-type trial iterate (switching and Armijo conditions): the filter is not augmented
TEST(DeferredGlobalizationUpdate, WaechterFilterNotAugmentedByFTypeIterate) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   WaechterFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();

   // feasible current iterate (small infeasibility), descent
   const ProgressMeasures current = progress(0., 1.);
   const ProgressMeasures trial = progress(0., 0.5);
   const ProgressMeasures predicted = progress(0., 0.5);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::F_TYPE);
   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);
}

// the switching and Armijo conditions hold at a non-small infeasibility: the trial iterate is tested as an h-type
// iterate, but the filter is not augmented (Wächter & Biegler, eq. (19) and (20)). Unchanged behavior
TEST(DeferredGlobalizationUpdate, WaechterSwitchingAndArmijoAtLargeInfeasibility) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   WaechterFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(1., 1.);
   const ProgressMeasures trial = progress(0.5, 0.);
   const ProgressMeasures predicted = progress(0., 10.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::F_TYPE);
   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);
}

// the filter reset heuristic (successive filter rejections) is triggered upon registration, not by the acceptance test
TEST(DeferredGlobalizationUpdate, WaechterFilterResetOnlyUponRegistration) {
   Options options = default_options();
   options.set_integer("filter_reset_iteration_threshold", 1);
   options.set_integer("max_number_filter_resets", 1);
   Statistics statistics = make_statistics();
   WaechterFilterMethod method(options);
   initialize(method, statistics, 10.);

   // iteration 1: h-type iterate, (1, 0) enters the filter
   {
      const Decision decision = method.is_iterate_acceptable(statistics, progress(1., 0.), progress(0.5, 0.), progress(0., 0.), 1.);
      ASSERT_TRUE(decision.accepted);
      method.register_accepted_iterate(statistics, progress(1., 0.), progress(0.5, 0.), progress(0., 0.), 1., decision);
      ASSERT_DOUBLE_EQ(method.h_type_reference_infeasibility(), 1.);
   }
   // iteration 2: a trial iterate rejected by the filter, then an accepted h-type trial iterate
   const ProgressMeasures current = progress(3., 5.);
   const Decision rejection = method.is_iterate_acceptable(statistics, current, progress(1.2, 0.5), progress(0., 0.), 1.);
   ASSERT_FALSE(rejection.accepted);
   ASSERT_EQ(rejection.reason, RejectionReason::FILTER);
   const ProgressMeasures trial = progress(0.5, 0.5);
   const ProgressMeasures predicted = progress(0., 0.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   ASSERT_EQ(decision.type, AcceptanceType::H_TYPE);
   // not reset yet
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), 1.);
   // registration: the filter is reset (threshold 1), then the current iterate (3, 5) enters the filter
   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), 3.);
}

TEST(DeferredGlobalizationUpdate, FletcherFilterAugmentedOnlyUponRegistration) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   FletcherFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(1., 0.);
   const ProgressMeasures trial = progress(0.5, 0.);
   const ProgressMeasures predicted = progress(0., 0.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::H_TYPE);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);

   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), 1.);
}

TEST(DeferredGlobalizationUpdate, FletcherFilterNotAugmentedByFTypeIterate) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   FletcherFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(0., 1.);
   const ProgressMeasures trial = progress(0., 0.5);
   const ProgressMeasures predicted = progress(0., 0.5);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::F_TYPE);
   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);
}

TEST(DeferredGlobalizationUpdate, FunnelUpdatedOnlyUponRegistration) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   statistics.add_column("Funnel", Statistics::double_width, 2);
   FunnelMethod method(options);
   initialize(method, statistics, 1.);
   const double initial_width = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(1.2, 0.);
   const ProgressMeasures trial = progress(0.4, 0.);
   const ProgressMeasures predicted = progress(0., 0.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::H_TYPE);
   // the acceptance test does not modify the funnel
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), initial_width);

   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_LT(method.h_type_reference_infeasibility(), initial_width);
}

TEST(DeferredGlobalizationUpdate, FunnelNotUpdatedByFTypeIterate) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   statistics.add_column("Funnel", Statistics::double_width, 2);
   FunnelMethod method(options);
   initialize(method, statistics, 1.);
   const double initial_width = method.h_type_reference_infeasibility();

   const ProgressMeasures current = progress(0., 1.);
   const ProgressMeasures trial = progress(0., 0.5);
   const ProgressMeasures predicted = progress(0., 0.5);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_EQ(decision.type, AcceptanceType::F_TYPE);
   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), initial_width);
}

// the smallest known infeasibility of the merit function is updated upon registration only
TEST(DeferredGlobalizationUpdate, MeritFunctionUpdatedOnlyUponRegistration) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   statistics.add_column("Penalty", Statistics::double_width, 2);
   MeritFunction method(options);
   initialize(method, statistics, 1.);

   Iterate reference_iterate(1, 1);
   reference_iterate.progress = progress(0.6, 0.);
   // sufficient_infeasibility_decrease_ratio = 0.9: 0.6 <= 0.9 * 1
   ASSERT_TRUE(method.is_infeasibility_sufficiently_reduced(reference_iterate, 0.));

   const ProgressMeasures current = progress(1., 0.);
   const ProgressMeasures trial = progress(0.5, 0.);
   const ProgressMeasures predicted = progress(0.5, 0.);
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_TRUE(method.is_infeasibility_sufficiently_reduced(reference_iterate, 0.));

   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   // 0.6 > 0.9 * 0.5
   EXPECT_FALSE(method.is_infeasibility_sufficiently_reduced(reference_iterate, 0.));
}

// an acceptance without the globalization strategy (zero step, roundoff-feasible step) does not update it
TEST(DeferredGlobalizationUpdate, AcceptanceWithoutStrategyIsNotRegistered) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   WaechterFilterMethod method(options);
   initialize(method, statistics, 10.);
   const double upper_bound = method.h_type_reference_infeasibility();
   method.register_accepted_iterate(statistics, progress(1., 0.), progress(0.5, 0.), progress(0., 0.), 1.,
      Decision::accept(AcceptanceType::NONE));
   EXPECT_DOUBLE_EQ(method.h_type_reference_infeasibility(), upper_bound);
}

namespace {
   // exposes the inverse penalty parameter
   class MeritFunctionWithPenalty: public MeritFunction {
   public:
      using MeritFunction::MeritFunction;
      [[nodiscard]] double get_inverse_penalty_parameter() const { return this->inverse_penalty_parameter; }
   };

   // objective measure: objective_multiplier * objective
   ProgressMeasures scaled_progress(double infeasibility, double objective) {
      return {infeasibility, [=](double objective_multiplier) { return objective_multiplier * objective; }, 0., 1.};
   }
} // namespace

// the inverse penalty parameter is decreased upon registration only (τ = (1 - 0.1) * 1 / 9 = 0.1)
TEST(DeferredGlobalizationUpdate, PenaltyParameterUpdatedOnlyUponRegistration) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   statistics.add_column("Penalty", Statistics::double_width, 2);
   MeritFunctionWithPenalty method(options);
   initialize(method, statistics, 1.);

   const ProgressMeasures current = scaled_progress(1., 0.);
   const ProgressMeasures trial = scaled_progress(0., 5.);
   const ProgressMeasures predicted = scaled_progress(1., -9.);
   // accepted with the updated value τ = 0.1 (with τ = 1, the merit would increase)
   const Decision decision = method.is_iterate_acceptable(statistics, current, trial, predicted, 1.);
   ASSERT_TRUE(decision.accepted);
   EXPECT_DOUBLE_EQ(method.get_inverse_penalty_parameter(), 1.);
   // the same trial iterate tested again gets the same decision
   EXPECT_TRUE(method.is_iterate_acceptable(statistics, current, trial, predicted, 1.).accepted);

   method.register_accepted_iterate(statistics, current, trial, predicted, 1., decision);
   EXPECT_DOUBLE_EQ(method.get_inverse_penalty_parameter(), 0.1);
}

// a rejected trial iterate does not modify the inverse penalty parameter
TEST(DeferredGlobalizationUpdate, PenaltyParameterUnchangedByRejectedIterate) {
   const Options options = default_options();
   Statistics statistics = make_statistics();
   statistics.add_column("Penalty", Statistics::double_width, 2);
   MeritFunctionWithPenalty method(options);
   initialize(method, statistics, 1.);

   // τ = 0.1: merit 1 -> 0.1 * 50 = 5
   const Decision decision = method.is_iterate_acceptable(statistics, scaled_progress(1., 0.), scaled_progress(0., 50.),
      scaled_progress(1., -9.), 1.);
   ASSERT_FALSE(decision.accepted);
   EXPECT_DOUBLE_EQ(method.get_inverse_penalty_parameter(), 1.);
}
