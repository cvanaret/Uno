// Copyright (c) 2018-2024 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_BQPDSOLVER_H
#define UNO_BQPDSOLVER_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>
#include "../QPSolver.hpp"
#include "ingredients/subproblem_solvers/SubproblemStatus.hpp"

namespace uno {
   // forward declarations
   class BQPDQuadraticProgram;
   class Multipliers;
   class Options;
   class QuadraticProgram;

   // see bqpd.f
   enum class BQPDStatus {
      OPTIMAL = 0,
      UNBOUNDED_PROBLEM = 1,
      BOUND_INCONSISTENCY = 2,
      INFEASIBLE = 3,
      INCORRECT_PARAMETER = 4,
      LP_INSUFFICIENT_SPACE = 5,
      REDUCED_HESSIAN_INSUFFICIENT_SPACE = 6,
      SPARSE_INSUFFICIENT_SPACE = 7,
      MAX_RESTARTS_REACHED = 8
   };

   enum class BQPDMode {
      COLD_START = 0,
      ACTIVE_SET_EQUALITIES = 1, // cold start
      USER_DEFINED_ACTIVE_SET = 2, // hot start
      UNCHANGED_ACTIVE_SET = 3,
      UNCHANGED_ACTIVE_SET_AND_JACOBIAN = 4,
      UNCHANGED_ACTIVE_SET_AND_REDUCED_HESSIAN = 5,
      UNCHANGED_ACTIVE_SET_AND_JACOBIAN_AND_REDUCED_HESSIAN = 6, // warm start
   };

   class BQPDSolver : public QPSolver {
   public:
      explicit BQPDSolver(const Options& options);
      ~BQPDSolver() override;

      void initialize_memory(const Subproblem& subproblem) override;
      // BQPD uses a Hessian operator, unless the Hessian must be regularized (see BQPDQuadraticProgram)
      [[nodiscard]] bool requires_hessian_matrix(const Subproblem& subproblem) const override;

      [[nodiscard]] QuadraticProgram& get_quadratic_program() override;
      [[nodiscard]] bool supports_second_order_corrections() const override { return true; }

      void solve(Statistics& statistics, const Vector<double>& initial_point, Direction& direction,
         const WarmstartInformation& warmstart_information) override;

      [[nodiscard]] SolverWorkspace& get_workspace() override;

   private:
      // BQPD-native quadratic program (built by IQPSolver before each solve)
      std::unique_ptr<BQPDQuadraticProgram> quadratic_program{};

      int kmax{0};
      int (*pick_kmax)(size_t number_variables, size_t number_constraints);
      int mlp{1000};
      static constexpr size_t max_number_workspace_increases{20};
      size_t nprof{};
      std::array<int, 100> info{};
      std::vector<double> alp{};
      std::vector<int> lp{}, active_set{};
      std::vector<double> w{}, gradient_solution{}, residuals{}, e{};
      size_t mxws{};
      size_t mxlws{};
      std::vector<double> ws{};
      std::vector<int> lws{};
      int k{0};
      // constraint scaling (as in BQPD's cscale): the gradient of each general constraint is scaled to unit l2 norm.
      // BQPD's tolerances assume a well-scaled problem; badly scaled constraint gradients cause near-singular basis
      // updates and repeated restarts (ifail = 8). The scaled data are copies, the original QP is left untouched
      std::vector<double> constraint_scaling{};
      std::vector<double> scaled_gradients{}, scaled_lower_bounds{}, scaled_upper_bounds{};
      int iprint{0}, nout{6};
      double fmin{-1e20};
      int peq_solution{0}, ifail{0};

      const double tolerance;
      double current_tolerance;
      static constexpr double loosest_tolerance{1e-8};
      static constexpr double numerical_infeasibility_threshold{1e-8};
      const bool use_constraint_scaling;
      const bool print_subproblem;
      // whether the last BQPD run was aborted by a failing Hessian-vector product (the next run is a cold start)
      bool previous_run_aborted{false};

      void scale_constraints();
      [[nodiscard]] bool is_null_step_almost_feasible() const;
      [[nodiscard]] size_t compute_mxws() const;
      [[nodiscard]] size_t compute_mxlws() const;
      void display_subproblem(const Vector<double>& initial_point) const;
      // allocate the BQPD algorithm scratch (active set, residuals, ws/lws) for the given problem shape
      void allocate_workspace(size_t number_variables, size_t number_constraints, size_t number_jacobian_nonzeros, bool is_qp);
      void solve_subproblem(const Vector<double>& initial_point, Direction& direction,
         const WarmstartInformation& warmstart_information);
      [[nodiscard]] static BQPDMode determine_mode(const WarmstartInformation& warmstart_information);
      void set_multipliers(size_t number_variables, Multipliers& direction_multipliers) const;
      [[nodiscard]] static BQPDStatus bqpd_status_from_int(int ifail);
      [[nodiscard]] bool check_sufficient_workspace_size(BQPDStatus bqpd_status);
      [[nodiscard]] static SubproblemStatus status_from_bqpd_status(BQPDStatus bqpd_status);
   };

   // number of entries of lws (BQPD integer workspace) occupied by a hidden pointer
   constexpr size_t hidden_pointer_size_in_lws = (sizeof(std::intptr_t) + sizeof(int) - 1) / sizeof(int);

   // hide a pointer to an arbitrary object at a given position of lws (BQPD integer workspace)
   template <typename T>
   void hide_pointer(size_t position_in_lws, int lws[], const T& object) {
      std::intptr_t pointer_to_object = reinterpret_cast<std::intptr_t>(&object);
      std::copy(reinterpret_cast<const char *>(&pointer_to_object),
         reinterpret_cast<const char *>(&pointer_to_object) + sizeof(std::intptr_t),
         reinterpret_cast<char *>(lws) + position_in_lws*sizeof(std::intptr_t));
   }

   // retrieve a pointer to an arbitrary object at a given position of lws (BQPD integer workspace)
   template <typename T>
   T* retrieve_pointer(size_t position_in_lws, const int lws[]) {
      std::intptr_t pointer_to_object;
      std::copy(reinterpret_cast<const char *>(lws) + position_in_lws*sizeof(std::intptr_t),
         reinterpret_cast<const char *>(lws) + (position_in_lws+1)*sizeof(std::intptr_t),
         reinterpret_cast<char *>(&pointer_to_object));
      T* object = reinterpret_cast<T*>(pointer_to_object);
      return object;
   }
} // namespace

#endif // UNO_BQPDSOLVER_H
