// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.
#include <cmath>
#include <limits>
#include <vector>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/InteriorPointParameters.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/barrier_problems/PrimalDualInteriorPointProblem.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationProblem.hpp"
#include "tools/Infinity.hpp"

using namespace uno;
namespace {
   constexpr int repetitions_exponent=15;
   constexpr size_t repeated_variables=size_t{1}<<repetitions_exponent;
   constexpr double relative_tolerance=8.*std::numeric_limits<double>::epsilon();

   SparseTestProblem repeated_slack_problem(bool upper_only) {
      const double slack=std::exp(-.1);
      SparseTestProblem p;
      p.name=upper_only ? "repeated-upper-slack" : "repeated-lower-slack";
      p.number_variables=repeated_variables;
      p.number_constraints=0;
      p.objective=[](const Vector<double>&){return 0.;};
      p.gradient=[](const Vector<double>&,Vector<double>& out){out.fill(0.);};
      p.constraints=[](const Vector<double>&,Vector<double>&){};
      p.jacobian=[](const Vector<double>&,double*){};
      p.hessian=[](const Vector<double>&,double,const Vector<double>&,double*){};
      p.variables_lower_bounds.assign(repeated_variables,upper_only ? -Inf : 0.);
      p.variables_upper_bounds.assign(repeated_variables,upper_only ? 0. : Inf);
      p.initial_point.assign(repeated_variables,upper_only ? -slack : slack);
      return p;
   }

   struct RepeatedSlackBarrier {
      SparseTestModel model;
      OptimizationProblem problem;
      InteriorPointParameters parameters;
      const double mu{1.504e-4};
      PrimalDualInteriorPointProblem barrier;
      Iterate iterate;
      Vector<double> direction;
      const bool upper_only;
      const double damping;

      RepeatedSlackBarrier(bool upper_only,double damping):
            model(repeated_slack_problem(upper_only)),
            problem(model,100.),
            parameters{.99,1e10,.25,1e-2,1e-2,damping,1.,std::pow(std::numeric_limits<double>::epsilon(),.75)},
            barrier(problem,parameters,mu,100.),
            iterate(repeated_variables,0),
            direction(repeated_variables,.3),
            upper_only(upper_only),damping(damping) {
         model.initial_primal_point(iterate.primals);
      }

      double slack() const {return upper_only ? -iterate.primals[0] : iterate.primals[0];}

      // Repetition by a power of two gives an independent reference without a long sum.
      double auxiliary_reference() const {
         const double one_variable=-std::log(slack())+damping*slack();
         return std::ldexp(one_variable,repetitions_exponent)*mu;
      }

      double prediction_reference() const {
         const double signed_distance=upper_only ? -slack() : slack();
         const double barrier_slope=-mu/signed_distance*direction[0];
         const double damping_slope=(upper_only ? -damping : damping)*mu*direction[0];
         return -std::ldexp(barrier_slope+damping_slope,repetitions_exponent);
      }
   };


}

TEST(BarrierAccumulation, RepeatedIdenticalSlackAuxiliary) {
   for(bool upper_only:{false,true})
   for(double damping:{0.,1e-5}) {
      SCOPED_TRACE((upper_only?"upper":"lower")+std::string(" damping=")+std::to_string(damping));
      RepeatedSlackBarrier scenario(upper_only,damping);
      scenario.barrier.set_auxiliary_measure(scenario.iterate);
      const double actual=scenario.iterate.progress.auxiliary;
      const double reference=scenario.auxiliary_reference();
      EXPECT_NEAR(actual,reference,relative_tolerance*std::abs(reference));
   }
}

TEST(BarrierAccumulation, RepeatedIdenticalSlackPredictedAuxiliaryReduction) {
   for(bool upper_only:{false,true})
   for(double damping:{0.,1e-5}) {
      SCOPED_TRACE((upper_only?"upper":"lower")+std::string(" damping=")+std::to_string(damping));
      RepeatedSlackBarrier scenario(upper_only,damping);
      const auto model=scenario.barrier.build_predicted_auxiliary_reduction(scenario.iterate,scenario.direction);
      const double actual=model(1.);
      const double reference=scenario.prediction_reference();
      EXPECT_NEAR(actual,reference,relative_tolerance*std::abs(reference));
      if(upper_only)EXPECT_LT(actual,0.);
      else EXPECT_GT(actual,0.);
   }
}
