// Copyright (c) 2025 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <cassert>
#include <functional>
#include <memory>
#include "PythonModel.hpp"
#include "linear_algebra/View.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "symbolic/Concatenation.hpp"
#include "Uno.hpp"
#include "tools/Infinity.hpp"

namespace uno {
   namespace {
      // the Python object of an evaluation context: its state, shared with Python (the same Python object for all the
      // evaluations in the context). The model receives only the contexts it created
      py::object python_context(EvaluationContext& context) {
         assert(dynamic_cast<PythonEvaluationContext*>(&context) != nullptr);
         return py::cast(static_cast<PythonEvaluationContext&>(context).get_state());
      }
   } // namespace

   PythonModel::PythonModel(const PythonUserModel& user_model, std::exception_ptr& callback_error):
      Model(user_model.name.empty() ? "Python model" : user_model.name,
         static_cast<size_t>(user_model.number_variables), static_cast<size_t>(user_model.number_constraints),
         static_cast<double>(user_model.optimization_sense), static_cast<double>(user_model.lagrangian_sign_convention), 0),
         user_model(user_model),
         jacobian_sparsity(this->user_model.jacobian_row_indices, this->user_model.jacobian_column_indices,
            static_cast<size_t>(this->user_model.number_jacobian_nonzeros)),
         user_jacobian_values(this->jacobian_sparsity.has_duplicates() ?
            static_cast<size_t>(this->user_model.number_jacobian_nonzeros) : 0),
         nonlinear_constraints(this->number_constraints),
         variables_lower_bounds(normalize_infinite_bounds(user_model.variables_lower_bounds)),
         variables_upper_bounds(normalize_infinite_bounds(user_model.variables_upper_bounds)),
         constraints_lower_bounds(normalize_infinite_bounds(user_model.constraints_lower_bounds)),
         constraints_upper_bounds(normalize_infinite_bounds(user_model.constraints_upper_bounds)),
         user_multipliers(user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE ? this->number_constraints : 0),
         callback_error(callback_error) {
      // partition equality/inequality constraints
      this->partition_constraints(this->equality_constraints, this->inequality_constraints);
   }

   ProblemType PythonModel::get_problem_type() const {
      return this->user_model.problem_type;
   }

   std::unique_ptr<EvaluationContext> PythonModel::create_evaluation_context() const {
      return std::make_unique<PythonEvaluationContext>();
   }

   bool PythonModel::has_jacobian_operator() const {
      return this->user_model.jacobian_operator.has_value();
   }

   bool PythonModel::has_jacobian_transposed_operator() const {
      return this->user_model.jacobian_transposed_operator.has_value();
   }

   bool PythonModel::has_hessian_operator() const {
      return this->user_model.lagrangian_hessian_operator.has_value();
   }

   bool PythonModel::has_hessian_matrix() const {
      return this->user_model.lagrangian_hessian.has_value();
   }

   double PythonModel::evaluate_objective(const Vector<double>& x, EvaluationContext& context) const {
      double objective_value = 0.;
      if (this->user_model.objective_function.has_value()) {
         const auto x_py = input_array(x.data(), this->number_variables);

         // evaluate objective
         try {
            objective_value = (*this->user_model.objective_function)(x_py, python_context(context));
            objective_value *= this->optimization_sense;
            ++this->number_model_evaluations.objective;
         }
         catch (...) {
            this->handle_callback_exception<FunctionEvaluationError>();
         }
      }
      return objective_value;
   }

   void PythonModel::evaluate_constraints(const Vector<double>& x, Vector<double>& constraints, EvaluationContext& context) const {
      if (this->user_model.constraint_functions.has_value()) {
         const auto x_py = input_array(x.data(), this->number_variables);
         auto constraints_py = output_array(constraints.data(), this->number_constraints);

         // evaluate constraints
         try {
            (*this->user_model.constraint_functions)(x_py, constraints_py, python_context(context));
            copy_output(constraints_py, constraints.data(), this->number_constraints);
            ++this->number_model_evaluations.constraints;
         }
         catch (...) {
            this->handle_callback_exception<FunctionEvaluationError>();
         }
      }
   }

   void PythonModel::evaluate_objective_gradient(const Vector<double>& x, Vector<double>& gradient, EvaluationContext& context) const {
      if (this->user_model.objective_gradient.has_value()) {
         const auto x_py = input_array(x.data(), this->number_variables);
         auto gradient_py = output_array(gradient.data(), this->number_variables);

         // evaluate objective gradient
         try {
            (*this->user_model.objective_gradient)(x_py, gradient_py, python_context(context));
            copy_output(gradient_py, gradient.data(), this->number_variables);
            view(gradient, 0, this->number_variables).scale(this->optimization_sense);
            ++this->number_model_evaluations.objective_gradient;
         }
         catch (...) {
            this->handle_callback_exception<GradientEvaluationError>();
         }
      }
   }

   // the duplicate entries of the user Jacobian are merged
   View<const uno_int> PythonModel::get_jacobian_row_indices() const {
      return view(this->jacobian_sparsity.row_indices.data(), 0, this->number_jacobian_nonzeros());
   }

   View<const uno_int> PythonModel::get_jacobian_column_indices() const {
      return view(this->jacobian_sparsity.column_indices.data(), 0, this->number_jacobian_nonzeros());
   }

   void PythonModel::compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const {
      // copy the indices of the user sparsity patterns to the Uno vectors
      const size_t number_hessian_nonzeros = this->number_hessian_nonzeros();
      std::copy_n(this->user_model.hessian_row_indices.data(), number_hessian_nonzeros, row_indices.data());
      std::copy_n(this->user_model.hessian_column_indices.data(), number_hessian_nonzeros, column_indices.data());

      // handle the solver indexing
      if (this->user_model.base_indexing != solver_indexing) {
         const int indexing_difference = solver_indexing - this->user_model.base_indexing;
         for (size_t index: Range(number_hessian_nonzeros)) {
            row_indices[index] += indexing_difference;
            column_indices[index] += indexing_difference;
         }
      }
   }

   void PythonModel::evaluate_jacobian(const Vector<double>& x, double* jacobian_values, EvaluationContext& context) const {
      if (this->user_model.jacobian.has_value()) {
         const auto x_py = input_array(x.data(), this->number_variables);
         // the user callback fills one value per declared entry (duplicates included)
         const bool has_duplicates = this->jacobian_sparsity.has_duplicates();
         const size_t number_user_entries = static_cast<size_t>(this->user_model.number_jacobian_nonzeros);
         double* user_values = has_duplicates ? this->user_jacobian_values.data() : jacobian_values;
         auto jacobian_py = output_array(user_values, number_user_entries);

         // evaluate Jacobian
         try {
            (*this->user_model.jacobian)(x_py, jacobian_py, python_context(context));
            copy_output(jacobian_py, user_values, number_user_entries);
            if (has_duplicates) {
               this->jacobian_sparsity.merge(user_values, jacobian_values);
            }
            ++this->number_model_evaluations.jacobian;
         }
         catch (...) {
            this->handle_callback_exception<JacobianEvaluationError>();
         }
      }
   }

   void PythonModel::evaluate_lagrangian_hessian(const Vector<double>& x, double objective_multiplier, const Vector<double>& multipliers,
         View<double> hessian_values, EvaluationContext& context) const {
      if (this->user_model.lagrangian_hessian.has_value()) {
         objective_multiplier *= this->optimization_sense;
         const auto x_py = input_array(x.data(), this->number_variables);
         const auto multipliers_py = input_array(this->to_user_sign_convention(multipliers), this->number_constraints);
         auto hessian_py = output_array(hessian_values.data(), this->number_hessian_nonzeros());

         // evaluate Lagrangian Hessian
         try {
            (*this->user_model.lagrangian_hessian)(x_py, objective_multiplier, multipliers_py, hessian_py, python_context(context));
            copy_output(hessian_py, hessian_values.data(), this->number_hessian_nonzeros());
            ++this->number_model_evaluations.hessian;
         }
         catch (...) {
            this->handle_callback_exception<HessianEvaluationError>();
         }
      }
      else {
         throw std::runtime_error("evaluate_lagrangian_hessian not implemented");
      }
   }

   void PythonModel::compute_jacobian_vector_product(const double* x, const double* vector, double* result,
         EvaluationContext& context) const {
      if (this->user_model.jacobian_operator.has_value()) {
         const auto x_py = input_array(x, this->number_variables);
         const auto vector_py = input_array(vector, this->number_variables);
         auto result_py = output_array(result, this->number_constraints);

         // evaluate Jacobian-vector product
         try {
            (*this->user_model.jacobian_operator)(x_py, vector_py, result_py, python_context(context));
            copy_output(result_py, result, this->number_constraints);
         }
         catch (...) {
            this->handle_callback_exception<JacobianEvaluationError>();
         }
      }
      else {
         throw std::runtime_error("compute_jacobian_vector_product not implemented");
      }
   }

   void PythonModel::compute_jacobian_transposed_vector_product(const double* x, const double* vector, double* result,
         EvaluationContext& context) const {
      if (this->user_model.jacobian_transposed_operator.has_value()) {
         const auto x_py = input_array(x, this->number_variables);
         const auto vector_py = input_array(vector, this->number_constraints);
         auto result_py = output_array(result, this->number_variables);

         // evaluate Jacobian^T-vector product
         try {
            (*this->user_model.jacobian_transposed_operator)(x_py, vector_py, result_py, python_context(context));
            copy_output(result_py, result, this->number_variables);
         }
         catch (...) {
            this->handle_callback_exception<JacobianEvaluationError>();
         }
      }
      else {
         throw std::runtime_error("compute_jacobian_transposed_vector_product not implemented");
      }
   }

   void PythonModel::compute_hessian_vector_product(View<const double> x, View<const double> vector, double objective_multiplier,
         const Vector<double>& multipliers, View<double> result, EvaluationContext& context) const {
      if (this->user_model.lagrangian_hessian_operator.has_value()) {
         objective_multiplier *= this->optimization_sense;
         const auto x_py = input_array(x.data(), this->number_variables);
         const auto multipliers_py = input_array(this->to_user_sign_convention(multipliers), this->number_constraints);
         const auto vector_py = input_array(vector.data(), this->number_variables);
         auto result_py = output_array(result.data(), this->number_variables);

         // evaluate Hessian-vector product
         try {
            (*this->user_model.lagrangian_hessian_operator)(x_py, objective_multiplier, multipliers_py, vector_py,
               result_py, python_context(context));
            copy_output(result_py, result.data(), this->number_variables);
         }
         catch (...) {
            this->handle_callback_exception<HessianEvaluationError>();
         }
      }
      else {
         throw std::runtime_error("compute_hessian_vector_product not implemented");
      }
   }

   // an exception raised by a callback is an evaluation error (Uno recovers) or stops the optimization: in the latter case,
   // it is kept to be raised by optimize
   template <typename Error>
   void PythonModel::handle_callback_exception() const {
      try {
         throw;
      }
      catch (const py::error_already_set& error) {
         if (is_evaluation_error(error)) {
            throw Error();
         }
         this->keep_callback_error();
         throw UserTermination();
      }
      catch (const UserTermination&) {
         throw;
      }
      // e.g. a conversion error of the value returned by the callback
      catch (...) {
         this->keep_callback_error();
         throw UserTermination();
      }
   }

   // keeps the first exception that stops the optimization
   void PythonModel::keep_callback_error() const {
      if (!this->callback_error) {
         this->callback_error = std::current_exception();
      }
   }

   // returns the multipliers in the user's sign convention: Uno's multipliers if the conventions agree, otherwise a
   // negated copy (Uno's multipliers are left untouched)
   const double* PythonModel::to_user_sign_convention(const Vector<double>& multipliers) const {
      if (this->user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE) {
         for (size_t constraint_index: Range(this->number_constraints)) {
            this->user_multipliers[constraint_index] = -multipliers[constraint_index];
         }
         return this->user_multipliers.data();
      }
      return multipliers.data();
   }

   const std::vector<double>& PythonModel::get_variables_lower_bounds() const {
      return this->variables_lower_bounds;
   }

   const std::vector<double>& PythonModel::get_variables_upper_bounds() const {
      return this->variables_upper_bounds;
   }

   const std::vector<double>& PythonModel::get_constraints_lower_bounds() const {
      return this->constraints_lower_bounds;
   }

   const std::vector<double>& PythonModel::get_constraints_upper_bounds() const {
      return this->constraints_upper_bounds;
   }

   const std::vector<size_t>& PythonModel::get_equality_constraints() const {
      return this->equality_constraints;
   }

   const std::vector<size_t>& PythonModel::get_inequality_constraints() const {
      return this->inequality_constraints;
   }

   const Collection<size_t>& PythonModel::get_linear_constraints() const {
      return this->linear_constraints;
   }

   const Collection<size_t>& PythonModel::get_nonlinear_constraints() const {
      return this->nonlinear_constraints;
   }

   void PythonModel::initial_primal_point(Vector<double>& x) const {
      std::copy_n(this->user_model.initial_primal_iterate.begin(), this->user_model.number_variables, x.begin());
   }

   void PythonModel::initial_dual_point(Vector<double>& multipliers) const {
      // the initial dual point is given in the user's conventions (as the multipliers of the result)
      std::copy_n(this->user_model.initial_dual_iterate.begin(), this->user_model.number_constraints, multipliers.begin());
      if (this->has_opposite_multiplier_signs()) {
         multipliers.scale(-1.);
      }
   }

   void PythonModel::postprocess_solution(Iterate& /*iterate*/, Evaluations& /*evaluations*/) const {
      // do nothing
   }

   size_t PythonModel::number_jacobian_nonzeros() const {
      return this->jacobian_sparsity.number_unique_entries();
   }

   size_t PythonModel::number_hessian_nonzeros() const {
      if (this->user_model.number_hessian_nonzeros.has_value()) {
         return static_cast<size_t>(*this->user_model.number_hessian_nonzeros);
      }
      else {
         throw std::runtime_error("The number of Hessian nonzeros is not available in UnoModel");
      }
   }

   size_t PythonModel::number_model_objective_evaluations() const {
      return this->number_model_evaluations.objective;
   }

   size_t PythonModel::number_model_constraints_evaluations() const {
      return this->number_model_evaluations.constraints;
   }

   size_t PythonModel::number_model_objective_gradient_evaluations() const {
      return this->number_model_evaluations.objective_gradient;
   }

   size_t PythonModel::number_model_jacobian_evaluations() const {
      return this->number_model_evaluations.jacobian;
   }

   size_t PythonModel::number_model_hessian_evaluations() const {
      return this->number_model_evaluations.hessian;
   }

   void PythonModel::reset_number_evaluations() const {
      this->number_model_evaluations.reset();
   }
} // namespace
