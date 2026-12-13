// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// The update of the barrier parameter, performed at every interior-point iteration, does not allocate memory once its
// work vectors exist (review L3)

#include <cstdlib>
#include <new>
#include <gtest/gtest.h>
#include "../SparseTestModel.hpp"
#include "ingredients/inequality_handling_methods/interior_point_methods/BarrierParameterUpdateStrategy.hpp"
#include "optimization/Evaluations.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/Multipliers.hpp"
#include "options/Options.hpp"

// counting replacement of the global allocation functions: only the allocations of the current thread between
// start_counting() and stop_counting() are counted
namespace {
   thread_local bool is_counting = false;
   thread_local size_t number_allocations = 0;

   void start_counting() {
      number_allocations = 0;
      is_counting = true;
   }

   size_t stop_counting() {
      is_counting = false;
      return number_allocations;
   }
} // namespace

// all the (non-aligned) allocation functions are replaced consistently: the replacement holds for the whole test
// binary, and an allocation by a function that is not replaced (e.g. the nothrow operator new used by
// std::stable_sort in Google Test) released by a replaced one is a mismatch (e.g. for AddressSanitizer). The aligned
// allocation functions are not replaced: they are paired with the default aligned deallocation functions
namespace {
   void* allocate(std::size_t size) noexcept {
      if (is_counting) {
         ++number_allocations;
      }
      return std::malloc(size == 0 ? 1 : size);
   }

   void* allocate_or_throw(std::size_t size) {
      if (void* pointer = allocate(size)) {
         return pointer;
      }
      throw std::bad_alloc();
   }
} // namespace

void* operator new(std::size_t size) {
   return allocate_or_throw(size);
}

void* operator new[](std::size_t size) {
   return allocate_or_throw(size);
}

void* operator new(std::size_t size, const std::nothrow_t& /*tag*/) noexcept {
   return allocate(size);
}

void* operator new[](std::size_t size, const std::nothrow_t& /*tag*/) noexcept {
   return allocate(size);
}

void operator delete(void* pointer) noexcept {
   std::free(pointer);
}

void operator delete[](void* pointer) noexcept {
   std::free(pointer);
}

void operator delete(void* pointer, std::size_t /*size*/) noexcept {
   std::free(pointer);
}

void operator delete[](void* pointer, std::size_t /*size*/) noexcept {
   std::free(pointer);
}

void operator delete(void* pointer, const std::nothrow_t& /*tag*/) noexcept {
   std::free(pointer);
}

void operator delete[](void* pointer, const std::nothrow_t& /*tag*/) noexcept {
   std::free(pointer);
}

using namespace uno;

namespace {
   // barrier problem with 3 variables and 2 constraints, whose functions do not allocate
   struct NonAllocatingBarrierProblem {
      size_t number_variables{3};
      size_t number_constraints{2};

      void evaluate_lagrangian_gradient(const Vector<double>& /*primals*/, const Vector<double>& /*constraint_multipliers*/,
            const Vector<double>& /*lower_bound_multipliers*/, const Vector<double>& /*upper_bound_multipliers*/,
            Evaluations& /*evaluations*/, View<double> lagrangian_gradient) const {
         for (size_t index = 0; index < this->number_variables; ++index) {
            lagrangian_gradient[index] = 1e-3;
         }
      }

      [[nodiscard]] double compute_stationarity_scaling(const Multipliers& /*multipliers*/) const {
         return 1.;
      }

      void evaluate_constraints(const Iterate& /*iterate*/, View<double> constraints, Evaluations& /*evaluations*/) const {
         for (size_t index = 0; index < this->number_constraints; ++index) {
            constraints[index] = 1e-3;
         }
      }

      [[nodiscard]] double compute_complementarity_scaling(const Multipliers& /*multipliers*/) const {
         return 1.;
      }

      [[nodiscard]] double compute_centrality_error(const Vector<double>& /*primals*/, const Multipliers& /*multipliers*/,
            double /*barrier_parameter*/) const {
         return 1e-3;
      }
   };
} // namespace

TEST(BarrierParameterUpdateAllocation, RepeatedUpdatesDoNotAllocate) {
   Options options;
   options.set_double("barrier_initial_parameter", 0.1);
   options.set_double("dual_tolerance", 1e-8);
   options.set_double("barrier_k_mu", 0.2);
   options.set_double("barrier_theta_mu", 1.5);
   options.set_double("barrier_k_epsilon", 10.);
   options.set_double("barrier_update_fraction", 10.);
   options.set_double("tight_unscaled_complementarity_tolerance", 1e-4);
   BarrierParameterUpdateStrategy<NonAllocatingBarrierProblem> strategy(options);
   const NonAllocatingBarrierProblem problem;
   const Iterate iterate(problem.number_variables, problem.number_constraints);
   // the evaluations are not used by the barrier problem above
   SparseTestProblem description;
   description.name = "evaluations";
   description.number_variables = problem.number_variables;
   description.number_constraints = problem.number_constraints;
   description.variables_lower_bounds.assign(problem.number_variables, -1.);
   description.variables_upper_bounds.assign(problem.number_variables, 1.);
   description.constraints_lower_bounds.assign(problem.number_constraints, 0.);
   description.constraints_upper_bounds.assign(problem.number_constraints, 0.);
   const SparseTestModel model(description);
   Evaluations evaluations(model);

   // the first update may size the work vectors
   (void) strategy.update_barrier_parameter(problem, iterate, evaluations);
   start_counting();
   for (size_t update = 0; update < 5; ++update) {
      (void) strategy.update_barrier_parameter(problem, iterate, evaluations);
   }
   EXPECT_EQ(stop_counting(), size_t{0});
}
