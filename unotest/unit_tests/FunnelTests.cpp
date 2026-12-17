// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <random>
#include <stdexcept>
#include <string>
#include <gtest/gtest.h>
#include "ingredients/globalization_strategies/switching_methods/funnel_methods/Funnel.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"

using namespace uno;

namespace {
   constexpr double funnel_beta = 0.5;
   constexpr double funnel_kappa = 0.5;

   Options make_funnel_options(const std::string& update_strategy, double beta = funnel_beta, double kappa = funnel_kappa) {
      Options options;
      options.set_double("funnel_beta", beta);
      options.set_double("funnel_kappa", kappa);
      options.set_string("funnel_update_strategy", update_strategy);
      return options;
   }
}

TEST(Funnel, Acceptability) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   EXPECT_TRUE(funnel.acceptable(1.));
   EXPECT_TRUE(funnel.acceptable(0.));
   EXPECT_FALSE(funnel.acceptable(1. + 1e-12));
}

TEST(Funnel, SufficientDecreaseUsesMargin) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   EXPECT_TRUE(funnel.sufficient_decrease_condition(funnel_beta));
   EXPECT_FALSE(funnel.sufficient_decrease_condition(0.75)); // acceptable, but not a sufficient decrease
   EXPECT_TRUE(funnel.acceptable(0.75));
}

// standard strategy, trial <= current: width = max(beta * width, kappa * current + (1 - kappa) * trial)
TEST(Funnel, StandardStrategyConvexCombinationWins) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update(/* current_infeasibility = */ 0.9, /* trial_infeasibility = */ 0.5);
   EXPECT_DOUBLE_EQ(funnel.current_width(), 0.7);
}

TEST(Funnel, StandardStrategyMarginWins) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update(/* current_infeasibility = */ 0.2, /* trial_infeasibility = */ 0.);
   EXPECT_DOUBLE_EQ(funnel.current_width(), funnel_beta);
}

TEST(Funnel, StandardStrategyInfeasibilityIncreaseShrinksByMargin) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update(/* current_infeasibility = */ 0.2, /* trial_infeasibility = */ 0.3);
   EXPECT_DOUBLE_EQ(funnel.current_width(), funnel_beta);
}

TEST(Funnel, RelaxedStrategy) {
   Funnel funnel(make_funnel_options("relaxed"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update(/* current_infeasibility = */ 0.9, /* trial_infeasibility = */ 0.2);
   EXPECT_DOUBLE_EQ(funnel.current_width(), 0.6); // 0.5 * 1 + 0.5 * 0.2
}

TEST(Funnel, MarginStrategy) {
   Funnel funnel(make_funnel_options("margin"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update(/* current_infeasibility = */ 0.9, /* trial_infeasibility = */ 0.2);
   EXPECT_DOUBLE_EQ(funnel.current_width(), funnel_beta);
}

// the update strategy is a string option with enumerated values: an unknown or integer value is rejected when it is set
TEST(Funnel, UnknownStrategyIsRejected) {
   Options options;
   EXPECT_THROW(options.set_string("funnel_update_strategy", "unknown"), InvalidOptionValue);
   EXPECT_THROW(options.set_string("funnel_update_strategy", "1"), InvalidOptionValue);
   EXPECT_THROW(options.set_integer("funnel_update_strategy", 1), OptionWrongType);
   EXPECT_FALSE(options.contains("funnel_update_strategy"));
}

// the strategy of the default options and of the funnelsqp preset
TEST(Funnel, DefaultAndPresetStrategies) {
   Options default_options;
   DefaultOptions::load(default_options);
   EXPECT_EQ(default_options.get_string("funnel_update_strategy"), "standard");
   Options preset_options;
   Presets::set(preset_options, "funnelsqp");
   EXPECT_EQ(preset_options.get_string("funnel_update_strategy"), "relaxed");
}

TEST(Funnel, RestorationUpdate) {
   Funnel funnel(make_funnel_options("standard"));
   funnel.set_infeasibility_upper_bound(1.);
   funnel.update_restoration(/* current_infeasibility = */ 0.4);
   EXPECT_DOUBLE_EQ(funnel.current_width(), 0.7); // 0.5 * 1 + 0.5 * 0.4
}

// without an upper bound, the width is infinite and no update strategy can shrink it
TEST(Funnel, WidthStaysInfiniteWithoutUpperBound) {
   for (const char* strategy: {"standard", "relaxed", "margin"}) {
      Funnel funnel(make_funnel_options(strategy));
      funnel.update(1., 0.5);
      EXPECT_EQ(funnel.current_width(), Inf) << "strategy " << strategy;
   }
}

TEST(Funnel, MarginStrategyShrinksGeometrically) {
   Funnel funnel(make_funnel_options("margin"));
   funnel.set_infeasibility_upper_bound(1.);
   double expected_width = 1.;
   for (size_t iteration = 0; iteration < 100; ++iteration) {
      funnel.update(/* current_infeasibility = */ 0., /* trial_infeasibility = */ 0.);
      expected_width *= funnel_beta;
      ASSERT_DOUBLE_EQ(funnel.current_width(), expected_width);
   }
}

// stress test: for the standard strategy with trial <= current <= width, the new width lies in [max(beta*width, trial), width],
// so the funnel never grows and the accepted trial point remains inside it
TEST(Funnel, StandardStrategyRandomizedInvariants) {
   std::mt19937 generator(12345);
   std::uniform_real_distribution<double> unit(0., 1.);
   for (double beta: {0.1, 0.9, 0.9999}) {
      for (double kappa: {0., 0.5, 1.}) {
         Funnel funnel(make_funnel_options("standard", beta, kappa));
         double width = 1e3;
         funnel.set_infeasibility_upper_bound(width);
         for (size_t iteration = 0; iteration < 1000; ++iteration) {
            const double current = width * unit(generator); // <= width
            const double trial = current * unit(generator); // <= current
            funnel.update(/* current_infeasibility = */ current, /* trial_infeasibility = */ trial);
            const double new_width = funnel.current_width();
            ASSERT_LE(new_width, width);
            ASSERT_GE(new_width, beta * width * (1. - 1e-15));
            ASSERT_TRUE(funnel.acceptable(trial));
            width = new_width;
         }
      }
   }
}