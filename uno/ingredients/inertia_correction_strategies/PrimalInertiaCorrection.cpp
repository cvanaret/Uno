// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <cmath>
#include "PrimalInertiaCorrection.hpp"
#include "UnstableInertiaCorrection.hpp"
#include "ingredients/subproblem/Subproblem.hpp"
#include "ingredients/subproblem_solvers/LinearSystem.hpp"
#include "ingredients/subproblem_solvers/DirectSymmetricIndefiniteLinearSolver.hpp"
#include "ingredients/subproblem_solvers/SymmetricIndefiniteLinearSolverFactory.hpp"
#include "options/Options.hpp"
#include "tools/Logger.hpp"
#include "tools/Statistics.hpp"
#include "tools/SolveDeadline.hpp"

namespace uno {
   PrimalInertiaCorrection::PrimalInertiaCorrection(const Options& options):
         InertiaCorrectionStrategy(),
         options(options),
         regularization_initial_factor(options.get_double("primal_regularization_initial_factor")),
         regularization_increase_factor(options.get_double("regularization_increase_factor")),
         regularization_failure_threshold(options.get_double("regularization_failure_threshold")) {
   }

   void PrimalInertiaCorrection::initialize_statistics(Statistics& statistics) {
      statistics.add_column("Prim reg", Statistics::double_width + 1, 2, /* is_extended = */ true);
   }

   // Nocedal and Wright, p51
   void PrimalInertiaCorrection::regularize_hessian(Statistics& statistics, const Subproblem& subproblem,
         const Inertia& expected_inertia, View<double> hessian_values) {
      // pick the member linear solver
      if (this->optional_linear_solver == nullptr) {
         this->optional_linear_solver = SymmetricIndefiniteLinearSolverFactory::create(this->options, /* allow_scaling = */ false); // inertia only
         this->optional_linear_solver->get_linear_system().initialize_hessian(subproblem);
         this->optional_linear_solver->initialize_memory();
         this->optional_linear_solver->set_expected_inertia(expected_inertia);
         this->optional_linear_solver->do_symbolic_analysis();
      }
      // copy the Hessian into the linear system
      double* matrix = this->optional_linear_solver->get_linear_system().matrix_values.data();
      const size_t number_hessian_nonzeros = subproblem.number_hessian_nonzeros();
      for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
         matrix[nonzero_index] = hessian_values[nonzero_index];
      }
      // figure out where to set the regularization terms in the linear system
      View<double> primal_regularization_values(matrix + number_hessian_nonzeros, subproblem.number_primal_inertia_correction_nonzeros());
      // regularize the Hessian
      this->regularize_hessian(statistics, subproblem, expected_inertia, *this->optional_linear_solver, primal_regularization_values);
      // copy the regularization terms back into the Hessian
      for (size_t index: Range(subproblem.get_primal_regularization_variables().size())) {
         hessian_values[number_hessian_nonzeros + index] = primal_regularization_values[index];
      }
   }

   void PrimalInertiaCorrection::regularize_hessian(Statistics& statistics, const Subproblem& subproblem,
         const Inertia& expected_inertia, DirectSymmetricIndefiniteLinearSolver<double>& linear_solver,
         View<double> primal_regularization_values) {
      View<double> hessian(linear_solver.get_linear_system().matrix_values.data(), subproblem.number_hessian_nonzeros());
      this->regularize_augmented_matrix(statistics, subproblem, 0., expected_inertia, linear_solver,
         {hessian, primal_regularization_values, {}, {}}, subproblem.get_primal_regularization_variables());
   }

   void PrimalInertiaCorrection::regularize_augmented_matrix(Statistics& statistics, const Subproblem& subproblem,
         double /*dual_regularization_parameter*/, const Inertia& expected_inertia, DirectSymmetricIndefiniteLinearSolver<double>& linear_solver,
         BlockAugmentedMatrix block_augmented_matrix, Range<> /*primal_regularization_variables*/) {
      linear_solver.set_expected_inertia(expected_inertia);
      block_augmented_matrix.dual_inertia_correction.fill(0.);
      this->regularization_factor = 0.;
      bool good_inertia = false;
      bool first_attempt = true;
      while (!good_inertia) {
         // each new factorization: the time limit and the interruptions are checked
         if (!first_attempt) {
            SolveDeadline::check();
         }
         first_attempt = false;
         DEBUG << "Testing factorization with regularization factor " << this->regularization_factor << '\n';
         block_augmented_matrix.primal_inertia_correction.fill(this->regularization_factor);
         DEBUG << '\n';

         // perform factorization to get an estimate of the inertia
         const bool is_matrix_positive_definite = subproblem.is_hessian_positive_definite();
         linear_solver.do_numerical_factorization(is_matrix_positive_definite);

         // check inertia
         const Inertia estimated_inertia = block_augmented_matrix.evaluate_inertia(subproblem, linear_solver);
         DEBUG << "Expected inertia: " << expected_inertia << '\n';
         DEBUG << "Estimated inertia: " << estimated_inertia << '\n';
         if (estimated_inertia == expected_inertia) {
            good_inertia = true;
            DEBUG << "Factorization was a success\n";
         }
         else {
            const double previous_factor = this->regularization_factor;
            this->regularization_factor = (this->regularization_factor == 0.) ? this->regularization_initial_factor :
               this->regularization_increase_factor * this->regularization_factor;
            // the factor must increase (positive initial factor, increase factor > 1): otherwise the loop never ends
            if (!(previous_factor < this->regularization_factor) || !std::isfinite(this->regularization_factor)) {
               throw UnstableInertiaCorrection();
            }
            if (this->regularization_factor > this->regularization_failure_threshold) {
               // last resort (at most once per solve): switch on the linear system scaling and restart
               if (linear_solver.activate_scaling()) {
                  DEBUG << "The inertia correction failed: retrying with the linear system scaling\n";
                  this->regularization_factor = 0.;
                  continue;
               }
               throw UnstableInertiaCorrection();
            }
         }
      }
      statistics.set("Prim reg", this->regularization_factor);
   }

   bool PrimalInertiaCorrection::performs_primal_regularization() const {
      return true;
   }

   bool PrimalInertiaCorrection::performs_dual_regularization() const {
      return false;
   }

   double PrimalInertiaCorrection::get_primal_regularization_factor() const {
      return this->regularization_factor;
   }

   std::string PrimalInertiaCorrection::get_name() const {
      return "primal";
   }
} // namespace