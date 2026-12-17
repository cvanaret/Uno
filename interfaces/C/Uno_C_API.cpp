// Copyright (c) 2025 Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#include <algorithm>
#include <cassert>
#include <array>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <new>
#include <optional>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>
#include "Uno_C_API.h"
#include "../UserModel.hpp"
#include "Uno.hpp"
#include "linear_algebra/Vector.hpp"
#include "model/Model.hpp"
#include "options/DefaultOptions.hpp"
#include "options/Options.hpp"
#include "options/Presets.hpp"
#include "optimization/EvaluationErrors.hpp"
#include "optimization/Iterate.hpp"
#include "optimization/OptimizationStatus.hpp"
#include "optimization/ProblemType.hpp"
#include "optimization/SolutionStatus.hpp"
#include "optimization/UserTermination.hpp"
#include "symbolic/IntegerRange.hpp"
#include "symbolic/Range.hpp"
#include "tools/Infinity.hpp"
#include "tools/Logger.hpp"
#include "tools/NumberModelEvaluations.hpp"
#include "tools/UserCallbacks.hpp"

using namespace uno;

// the statuses of the result are converted to uno_int by value: the C constants must match the enumerations
static_assert(UNO_OPTIMIZATION_SUCCESS == static_cast<uno_int>(OptimizationStatus::SUCCESS));
static_assert(UNO_OPTIMIZATION_ITERATION_LIMIT == static_cast<uno_int>(OptimizationStatus::ITERATION_LIMIT));
static_assert(UNO_OPTIMIZATION_TIME_LIMIT == static_cast<uno_int>(OptimizationStatus::TIME_LIMIT));
static_assert(UNO_OPTIMIZATION_EVALUATION_ERROR == static_cast<uno_int>(OptimizationStatus::EVALUATION_ERROR));
static_assert(UNO_OPTIMIZATION_ALGORITHMIC_ERROR == static_cast<uno_int>(OptimizationStatus::ALGORITHMIC_ERROR));
static_assert(UNO_OPTIMIZATION_USER_TERMINATION == static_cast<uno_int>(OptimizationStatus::USER_TERMINATION));
static_assert(UNO_OPTIMIZATION_USER_INTERRUPTION == static_cast<uno_int>(OptimizationStatus::USER_INTERRUPTION));
static_assert(UNO_OPTIMIZATION_STAGNATION == static_cast<uno_int>(OptimizationStatus::STAGNATION));
static_assert(UNO_SOLUTION_NOT_OPTIMAL == static_cast<uno_int>(SolutionStatus::NOT_OPTIMAL));
static_assert(UNO_SOLUTION_FEASIBLE_KKT_POINT == static_cast<uno_int>(SolutionStatus::FEASIBLE_KKT_POINT));
static_assert(UNO_SOLUTION_FEASIBLE_FJ_POINT == static_cast<uno_int>(SolutionStatus::FEASIBLE_FJ_POINT));
static_assert(UNO_SOLUTION_INFEASIBLE_STATIONARY_POINT == static_cast<uno_int>(SolutionStatus::INFEASIBLE_STATIONARY_POINT));
static_assert(UNO_SOLUTION_FEASIBLE_SMALL_STEP == static_cast<uno_int>(SolutionStatus::FEASIBLE_SMALL_STEP));
static_assert(UNO_SOLUTION_INFEASIBLE_SMALL_STEP == static_cast<uno_int>(SolutionStatus::INFEASIBLE_SMALL_STEP));
static_assert(UNO_SOLUTION_DIVERGING_ITERATE == static_cast<uno_int>(SolutionStatus::DIVERGING_ITERATE));
static_assert(UNO_SOLUTION_UNBOUNDED_OBJECTIVE == static_cast<uno_int>(SolutionStatus::UNBOUNDED_OBJECTIVE));

static_assert(UNO_PROBLEM_LINEAR == static_cast<uno_int>(ProblemType::LINEAR));
static_assert(UNO_PROBLEM_QUADRATIC == static_cast<uno_int>(ProblemType::QUADRATIC));
static_assert(UNO_PROBLEM_NONLINEAR == static_cast<uno_int>(ProblemType::NONLINEAR));
static_assert(UNO_INFINITY == infinite_bound_threshold, "UNO_INFINITY and infinite_bound_threshold must match");
static_assert(static_cast<size_t>(UNO_MAX_STRING_LENGTH) == Options::max_string_length,
   "UNO_MAX_STRING_LENGTH and Options::max_string_length must match");

using CUserModel = UserModel<uno_objective_callback, uno_objective_gradient_callback, uno_constraints_callback,
   uno_constraints_jacobian_callback, uno_constraints_jacobian_operator_callback, uno_constraints_jacobian_transposed_operator_callback,
   uno_lagrangian_hessian_callback, uno_lagrangian_hessian_operator_callback, std::vector<double>, void*>;

// the opaque model handle of the C API
struct uno_model: CUserModel {
   using CUserModel::CUserModel;

   // destructor of the workspaces attached to the evaluation contexts (optional)
   uno_evaluation_workspace_destructor workspace_destructor{nullptr};
};

// the opaque evaluation context handle of the C API: an evaluation context of Uno, to which the user attaches a workspace
struct uno_evaluation_context final: EvaluationContext {
   uno_evaluation_context(uno_evaluation_workspace_destructor workspace_destructor, void* user_data):
         workspace_destructor(workspace_destructor), user_data(user_data) {
   }

   ~uno_evaluation_context() override {
      if (this->workspace != nullptr && this->workspace_destructor != nullptr) {
         this->workspace_destructor(this->workspace, this->user_data);
      }
   }

   void* workspace{nullptr};

private:
   const uno_evaluation_workspace_destructor workspace_destructor;
   void* const user_data;
};

// the implementation details have internal linkage: the functions of the C API are the only symbols exported by the
// library
namespace {
// UnoModel contains an instance of UserModel and complies with the Model interface
// a negative return code of an evaluation callback is a user termination request (a positive code is an evaluation error)
void throw_if_user_termination(uno_int return_code) {
   if (return_code < 0) {
      throw UserTermination();
   }
}

class UnoModel: public Model {
public:
   explicit UnoModel(const uno_model& user_model):
         Model(user_model.name.empty() ? "C model" : user_model.name,
            static_cast<size_t>(user_model.number_variables), static_cast<size_t>(user_model.number_constraints),
            static_cast<double>(user_model.optimization_sense), static_cast<double>(user_model.lagrangian_sign_convention),
            user_model.base_indexing),
         user_model(user_model),
         jacobian_sparsity(this->user_model.jacobian_row_indices, this->user_model.jacobian_column_indices,
            static_cast<size_t>(this->user_model.number_jacobian_nonzeros)),
         user_jacobian_values(this->jacobian_sparsity.has_duplicates() ?
            static_cast<size_t>(this->user_model.number_jacobian_nonzeros) : 0),
         workspace_destructor(user_model.workspace_destructor),
         nonlinear_constraints(this->number_constraints),
         variables_lower_bounds(normalize_infinite_bounds(user_model.variables_lower_bounds)),
         variables_upper_bounds(normalize_infinite_bounds(user_model.variables_upper_bounds)),
         constraints_lower_bounds(normalize_infinite_bounds(user_model.constraints_lower_bounds)),
         constraints_upper_bounds(normalize_infinite_bounds(user_model.constraints_upper_bounds)) {
      this->partition_constraints(this->equality_constraints, this->inequality_constraints);
   }

   [[nodiscard]] ProblemType get_problem_type() const override {
      return this->user_model.problem_type;
   }

   // the contexts of the C API, to which the callbacks attach their workspaces
   [[nodiscard]] std::unique_ptr<EvaluationContext> create_evaluation_context() const override {
      return std::make_unique<uno_evaluation_context>(this->workspace_destructor, this->user_model.user_data);
   }

   // availability of linear operators
   [[nodiscard]] bool has_jacobian_operator() const override {
      return (this->user_model.jacobian_operator != nullptr);
   }

   [[nodiscard]] bool has_jacobian_transposed_operator() const override {
      return (this->user_model.jacobian_transposed_operator != nullptr);
   }

   [[nodiscard]] bool has_hessian_operator() const override {
      return (this->user_model.lagrangian_hessian_operator != nullptr);
   }

   [[nodiscard]] bool has_hessian_matrix() const override {
      return (this->user_model.lagrangian_hessian != nullptr);
   }

   // function evaluations
   [[nodiscard]] double evaluate_objective(const Vector<double>& x, EvaluationContext& context) const override {
      double objective_value{0.};
      if (this->user_model.objective_function != nullptr) {
         const uno_int return_code = this->user_model.objective_function(this->user_model.number_variables, x.data(), &objective_value,
            c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw FunctionEvaluationError();
         }
         objective_value *= this->optimization_sense;
         ++this->number_model_evaluations.objective;
      }
      return objective_value;
   }

   void evaluate_constraints(const Vector<double>& x, Vector<double>& constraints, EvaluationContext& context) const override {
      if (this->user_model.constraint_functions != nullptr) {
         const uno_int return_code = this->user_model.constraint_functions(this->user_model.number_variables,
            this->user_model.number_constraints, x.data(), constraints.data(), c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw FunctionEvaluationError();
         }
         ++this->number_model_evaluations.constraints;
      }
   }

   // dense objective gradient
   void evaluate_objective_gradient(const Vector<double>& x, Vector<double>& gradient, EvaluationContext& context) const override {
      if (this->user_model.objective_gradient != nullptr) {
         const uno_int return_code = this->user_model.objective_gradient(this->user_model.number_variables, x.data(), gradient.data(),
            c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw GradientEvaluationError();
         }
         for (size_t variable_index: Range(this->number_variables)) {
            gradient[variable_index] *= this->optimization_sense;
         }
         ++this->number_model_evaluations.objective_gradient;
      }
   }

   // sparsity patterns of Jacobian and Hessian
   // the duplicate entries of the user Jacobian are merged
   View<const uno_int> get_jacobian_row_indices() const override {
      return view(this->jacobian_sparsity.row_indices.data(), this->number_jacobian_nonzeros());
   }

   View<const uno_int> get_jacobian_column_indices() const override {
      return view(this->jacobian_sparsity.column_indices.data(), this->number_jacobian_nonzeros());
   }

   void compute_hessian_sparsity(View<uno_int> row_indices, View<uno_int> column_indices, uno_int solver_indexing) const override {
      // copy the indices of the user sparsity patterns to the Uno vectors
      const size_t number_hessian_nonzeros = this->number_hessian_nonzeros();
      for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
         row_indices[nonzero_index] = this->user_model.hessian_row_indices[nonzero_index];
         column_indices[nonzero_index] = this->user_model.hessian_column_indices[nonzero_index];
      }

      // handle the solver indexing
      if (this->user_model.base_indexing != solver_indexing) {
         const uno_int indexing_difference = solver_indexing - this->user_model.base_indexing;
         for (size_t nonzero_index: Range(number_hessian_nonzeros)) {
            row_indices[nonzero_index] += indexing_difference;
            column_indices[nonzero_index] += indexing_difference;
         }
      }
   }

   // numerical evaluations of Jacobian and Hessian
   void evaluate_jacobian(const Vector<double>& x, double* jacobian_values, EvaluationContext& context) const override {
      if (this->user_model.jacobian != nullptr) {
         // the user callback fills one value per declared entry (duplicates included)
         const bool has_duplicates = this->jacobian_sparsity.has_duplicates();
         double* user_values = has_duplicates ? this->user_jacobian_values.data() : jacobian_values;
         const uno_int return_code = this->user_model.jacobian(this->user_model.number_variables, this->user_model.number_constraints,
            this->user_model.number_jacobian_nonzeros, x.data(), user_values, c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw JacobianEvaluationError();
         }
         if (has_duplicates) {
            this->jacobian_sparsity.merge(user_values, jacobian_values);
         }
         ++this->number_model_evaluations.jacobian;
      }
   }

   void evaluate_lagrangian_hessian(const Vector<double>& x, double objective_multiplier, const Vector<double>& multipliers,
         View<double> hessian_values, EvaluationContext& context) const override {
      if (this->user_model.lagrangian_hessian != nullptr) {
         objective_multiplier *= this->optimization_sense;
         // if the model has a different sign convention for the Lagrangian than Uno, flip the signs of the multipliers
         if (this->user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE) {
            const_cast<Vector<double>&>(multipliers).scale(-1.);
         }
         const uno_int number_hessian_nonzeros = static_cast<uno_int>(this->number_hessian_nonzeros());
         const uno_int return_code = this->user_model.lagrangian_hessian(this->user_model.number_variables,
            this->user_model.number_constraints, number_hessian_nonzeros, x.data(), objective_multiplier, multipliers.data(),
            hessian_values.data(), c_context(context), this->user_model.user_data);
         // flip the signs of the multipliers back
         if (this->user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE) {
            const_cast<Vector<double>&>(multipliers).scale(-1.);
         }
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw HessianEvaluationError();
         }
         ++this->number_model_evaluations.hessian;
      }
      else {
         throw std::runtime_error("evaluate_lagrangian_hessian not implemented");
      }
   }

   void compute_jacobian_vector_product(const double* x, const double* vector, double* result, EvaluationContext& context) const override {
      if (this->user_model.jacobian_operator != nullptr) {
         const uno_int return_code = this->user_model.jacobian_operator(this->user_model.number_variables,
            this->user_model.number_constraints, x, vector, result, c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw JacobianEvaluationError();
         }
      }
      else {
         throw std::runtime_error("compute_jacobian_vector_product not implemented");
      }
   }

   void compute_jacobian_transposed_vector_product(const double* x, const double* vector, double* result,
         EvaluationContext& context) const override {
      if (this->user_model.jacobian_transposed_operator != nullptr) {
         const uno_int return_code = this->user_model.jacobian_transposed_operator(this->user_model.number_variables,
            this->user_model.number_constraints, x, vector, result, c_context(context), this->user_model.user_data);
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw JacobianEvaluationError();
         }
      }
      else {
         throw std::runtime_error("compute_jacobian_transposed_vector_product not implemented");
      }
   }

   void compute_hessian_vector_product(View<const double> x, View<const double> vector, double objective_multiplier,
         const Vector<double>& multipliers, View<double> result, EvaluationContext& context) const override {
      if (this->user_model.lagrangian_hessian_operator != nullptr) {
         objective_multiplier *= this->optimization_sense;
         // if the model has a different sign convention for the Lagrangian than Uno, flip the signs of the multipliers
         if (this->user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE) {
            const_cast<Vector<double>&>(multipliers).scale(-1.);
         }
         const uno_int return_code = this->user_model.lagrangian_hessian_operator(this->user_model.number_variables,
            this->user_model.number_constraints, x.data(), objective_multiplier, multipliers.data(), vector.data(), result.data(),
            c_context(context), this->user_model.user_data);
         // flip the signs of the multipliers back
         if (this->user_model.lagrangian_sign_convention == UNO_MULTIPLIER_POSITIVE) {
            const_cast<Vector<double>&>(multipliers).scale(-1.);
         }
         throw_if_user_termination(return_code);
         if (0 < return_code) {
            throw HessianEvaluationError();
         }
      }
      else {
         throw std::runtime_error("compute_hessian_vector_product not implemented");
      }
   }

   [[nodiscard]] const std::vector<double>& get_variables_lower_bounds() const override {
      return this->variables_lower_bounds;
   }

   [[nodiscard]] const std::vector<double>& get_variables_upper_bounds() const override {
      return this->variables_upper_bounds;
   }

   [[nodiscard]] const std::vector<double>& get_constraints_lower_bounds() const override {
      return this->constraints_lower_bounds;
   }

   [[nodiscard]] const std::vector<double>& get_constraints_upper_bounds() const override {
      return this->constraints_upper_bounds;
   }

   [[nodiscard]] const std::vector<size_t>& get_equality_constraints() const override {
      return this->equality_constraints;
   }

   [[nodiscard]] const std::vector<size_t>& get_inequality_constraints() const override {
      return this->inequality_constraints;
   }

   [[nodiscard]] const Collection<size_t>& get_linear_constraints() const override {
      return this->linear_constraints;
   }

   [[nodiscard]] const Collection<size_t>& get_nonlinear_constraints() const override {
      return this->nonlinear_constraints;
   }

   void initial_primal_point(Vector<double>& x) const override {
      // copy the initial primal point
      for (size_t variable_index: Range(static_cast<size_t>(this->user_model.number_variables))) {
         x[variable_index] = this->user_model.initial_primal_iterate[variable_index];
      }
   }

   void initial_dual_point(Vector<double>& multipliers) const override {
      // copy the initial dual point, given in the user's conventions (as the multipliers of the result)
      for (size_t constraint_index: Range(static_cast<size_t>(this->user_model.number_constraints))) {
         multipliers[constraint_index] = this->user_model.initial_dual_iterate[constraint_index];
      }
      if (this->has_opposite_multiplier_signs()) {
         multipliers.scale(-1.);
      }
   }

   void postprocess_solution(Iterate& /*iterate*/, Evaluations& /*evaluations*/) const override {
      // do nothing
   }

   [[nodiscard]] size_t number_jacobian_nonzeros() const override {
      return this->jacobian_sparsity.number_unique_entries();
   }

   [[nodiscard]] size_t number_hessian_nonzeros() const override {
      if (this->user_model.number_hessian_nonzeros.has_value()) {
         return static_cast<size_t>(*this->user_model.number_hessian_nonzeros);
      }
      else {
         throw std::runtime_error("The number of Hessian nonzeros is not available in UnoModel");
      }
   }

   [[nodiscard]] size_t number_model_objective_evaluations() const override {
      return this->number_model_evaluations.objective;
   }

   [[nodiscard]] size_t number_model_constraints_evaluations() const override {
      return this->number_model_evaluations.constraints;
   }

   [[nodiscard]] size_t number_model_objective_gradient_evaluations() const override {
      return this->number_model_evaluations.objective_gradient;
   }

   [[nodiscard]] size_t number_model_jacobian_evaluations() const override {
      return this->number_model_evaluations.jacobian;
   }

   [[nodiscard]] size_t number_model_hessian_evaluations() const override {
      return this->number_model_evaluations.hessian;
   }

   void reset_number_evaluations() const override {
      this->number_model_evaluations.reset();
   }

protected:
   // a copy of the user model, taken when the optimization starts: the user model may be modified or destroyed during
   // the optimization (e.g. from a callback) without affecting it
   const CUserModel user_model;
   // the Jacobian sparsity with merged duplicate entries, and the values of the user entries (if duplicates exist)
   const MergedSparsity jacobian_sparsity;
   mutable std::vector<double> user_jacobian_values;
   const uno_evaluation_workspace_destructor workspace_destructor;

   // the model receives only the contexts it created (checked)
   static uno_evaluation_context* c_context(EvaluationContext& context) {
      return &downcast_context<uno_evaluation_context>(context);
   }
   mutable NumberModelEvaluations number_model_evaluations{};
   const IntegerRange linear_constraints{0};
   const IntegerRange nonlinear_constraints;
   std::vector<size_t> equality_constraints;
   std::vector<size_t> inequality_constraints;
   // user bounds with infinite values made explicit
   const std::vector<double> variables_lower_bounds;
   const std::vector<double> variables_upper_bounds;
   const std::vector<double> constraints_lower_bounds;
   const std::vector<double> constraints_upper_bounds;
};
} // namespace

// the opaque iterate handle of the C API: a view of the iterate passed to the solver callbacks, valid during the call
struct uno_iterate {
   const Vector<double>& primals;
   const Multipliers& multipliers;
   const double objective_multiplier;
   const double primal_feasibility;
   const double stationarity;
   const double complementarity;
};

namespace {
class CUserCallbacks: public UserCallbacks {
public:
   CUserCallbacks(uno_notify_acceptable_iterate_callback notify_acceptable_iterate_callback,
      uno_termination_callback termination_callback, void* user_data): UserCallbacks(),
         notify_acceptable_iterate_callback(notify_acceptable_iterate_callback),
         termination_callback(termination_callback),
         user_data(user_data) { };

   void notify_acceptable_iterate(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier,
         double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) override {
      if (this->notify_acceptable_iterate_callback != nullptr) {
         const uno_iterate iterate{primals, multipliers, objective_multiplier, primal_feasibility_residual,
            stationarity_residual, complementarity_residual};
         this->notify_acceptable_iterate_callback(&iterate, this->user_data);
      }
   }

   bool termination(const Vector<double>& primals, const Multipliers& multipliers, double objective_multiplier,
         double primal_feasibility_residual, double stationarity_residual, double complementarity_residual) override {
      if (this->termination_callback != nullptr) {
         const uno_iterate iterate{primals, multipliers, objective_multiplier, primal_feasibility_residual,
            stationarity_residual, complementarity_residual};
         return this->termination_callback(&iterate, this->user_data) != 0;
      }
      return false; // no user termination
   }

   // without callbacks, Uno does not map the iterates to the space of the model
   [[nodiscard]] bool is_active() const override {
      return (this->notify_acceptable_iterate_callback != nullptr || this->termination_callback != nullptr);
   }

   [[nodiscard]] bool is_notification_active() const override {
      return (this->notify_acceptable_iterate_callback != nullptr);
   }

   [[nodiscard]] bool is_termination_active() const override {
      return (this->termination_callback != nullptr);
   }

private:
   const uno_notify_acceptable_iterate_callback notify_acceptable_iterate_callback;
   const uno_termination_callback termination_callback;
   void* const user_data;
};

// std::streambuf wrapper around uno_logger_stream_callback
class CStreamBuffer : public std::streambuf {
public:
   explicit CStreamBuffer(uno_logger_stream_callback logger_stream_callback, void* user_data, std::size_t buffer_size) :
         logger_stream_callback(logger_stream_callback), user_data(user_data) {
      // allocate output buffer and set stream buffer pointer
      this->buffer = new char[buffer_size];
      this->flushed_output = new char[buffer_size];
      this->setp(this->buffer, this->buffer + buffer_size - 1);
   }
   ~CStreamBuffer() override {
      // flush remaining data and release buffer memory
      this->sync();
      delete[] this->buffer;
      delete[] this->flushed_output;
   }
   CStreamBuffer(const CStreamBuffer&) = delete;
   CStreamBuffer& operator=(const CStreamBuffer&) = delete;

protected:
   // called on buffer overflow. The output that the callback did not write (short count) is dropped, but the stream
   // stays usable: a failure would set the badbit of the stream, and silence all the subsequent output
   int overflow(int character) override {
      if (character != EOF) {
            // insert the character into the buffer
            *this->pptr() = traits_type::to_char_type(character);
            this->pbump(1);
      }
      this->flush_buffer();
      return traits_type::not_eof(character);
   }

   int sync() override {
      this->flush_buffer();
      return 0;
   }

private:
   uno_logger_stream_callback logger_stream_callback;
   void* user_data;
   char* buffer;
   // the output passed to the callback by the outermost flush (no allocation, e.g. when flushed by the destructor)
   char* flushed_output;
   bool flushing{false};

   // flush buffer to the logger callback. The pending output is taken out of the buffer before the callback is called:
   // the callback may write to the logger (this stream) again, which must not see or flush the same output
   int flush_buffer() noexcept {
      // check for invalid stream callback
      if (!this->logger_stream_callback) {
         return -1;
      }
      const std::ptrdiff_t current_used_buffer_size = this->pptr() - this->pbase();
      if (current_used_buffer_size <= 0) {
         return 0;
      }
      const auto size = static_cast<std::size_t>(current_used_buffer_size);
      if (!this->flushing) {
         std::copy(this->pbase(), this->pptr(), this->flushed_output);
         this->pbump(static_cast<int>(-current_used_buffer_size));
         this->flushing = true;
         const uno_int callback_result = this->logger_stream_callback(this->flushed_output, static_cast<uno_int>(size),
            this->user_data);
         this->flushing = false;
         return (callback_result == static_cast<uno_int>(size)) ? 0 : -1;
      }
      // flush by the callback itself (it writes to the logger): flushed_output is in use
      try {
         const std::string output(this->pbase(), size);
         this->pbump(static_cast<int>(-current_used_buffer_size));
         const uno_int callback_result = this->logger_stream_callback(output.data(), static_cast<uno_int>(size),
            this->user_data);
         return (callback_result == static_cast<uno_int>(size)) ? 0 : -1;
      }
      catch (...) {
         return -1;
      }
   }
};

// std::ostream wrapper around uno_logger_stream_callback
class COStream : public std::ostream {
public:
   COStream(uno_logger_stream_callback logger_stream_callback, void* user_data, std::size_t buffer_size = 1024) : // 1024 default buffer size
      std::ostream(&this->buffer), buffer(logger_stream_callback, user_data, buffer_size) { }

private:
   // internal stream buffer that sends output to the uno_logger_stream_callback
   CStreamBuffer buffer;
};

// the default logger stream set by uno_set_logger_stream_callback (if any)
COStream* c_ostream = nullptr;
} // namespace

// the opaque solver handle of the C API
struct uno_solver {
   std::unique_ptr<Uno> solver{std::make_unique<Uno>()};
   Options user_options{};
   Options preset_options{}; // empty for "auto"
   Options default_options{};
   std::unique_ptr<UserCallbacks> user_callbacks{std::make_unique<NoUserCallbacks>()};
   // the logger stream of the solver (null: the default logger stream)
   std::unique_ptr<COStream> logger_stream{};
   std::unique_ptr<Result> result{}; // the result of the last optimization, if it succeeded
   bool options_consistent_with_solve{false}; // is true only after the solve, false whenever new options are set
   // incremented whenever the options are modified: options modified during the solve (e.g. from a callback) do not
   // correspond to the solve
   std::uint64_t options_version{0};
   // an optimization with this solver is in progress (its callbacks and logger stream are in use)
   bool optimizing{false};
   // the options used by the last solve (defaults -> preset, including the values picked by the "auto" preset -> user).
   // Valid only if options_consistent_with_solve
   Options solve_options{};
   // uno_destroy_solver was called during the optimization (e.g. from a callback): the solver is destroyed when
   // uno_optimize returns
   bool destruction_requested{false};
};

namespace {
   // installs the logger stream of the solver (if any) on the current thread, until the end of the scope
   LoggerScope solver_logger_scope(const uno_solver& solver) noexcept {
      return LoggerScope(Logger::level(), solver.logger_stream.get());
   }

   // reports an error without throwing
   void report_error(const char* message) noexcept {
      try {
         WARNING << message << std::endl;
      }
      catch (...) {
      }
   }

   // checks the solver, then runs function(solver) with the logger stream of the solver installed: everything written
   // by the function (e.g. a warning about another argument) goes to the stream of the solver. The return type is that
   // of the function (the invalid status may be an enumerator of the C API)
   template <typename SolverHandle, typename Status, typename Function>
   auto with_solver(SolverHandle* solver, Status invalid_status, Function&& function) noexcept
         -> decltype(function(*solver)) {
      if (solver == nullptr) {
         report_error("Please specify a valid solver.");
         return invalid_status;
      }
      SolverHandle& solver_data = *solver;
      const LoggerScope logger_scope = solver_logger_scope(solver_data);
      return function(solver_data);
   }

   // runs a function and returns its value, or "failure_value" if it throws: no exception crosses the C interface.
   // The return type is that of the function (the failure value may be an enumerator of the C API)
   template <typename Value, typename Function>
   auto guard(Value failure_value, Function&& function) noexcept -> decltype(function()) {
      try {
         return function();
      }
      catch (const std::exception& exception) {
         report_error(exception.what());
      }
      catch (...) {
         report_error("An unknown error occurred");
      }
      return failure_value;
   }

   // reads a null-terminated string passed by the user. Returns std::nullopt if it has more than UNO_MAX_STRING_LENGTH
   // characters. At most UNO_MAX_STRING_LENGTH + 1 characters are read, even if the string is not null-terminated:
   // std::memchr stops at the first null character (C11 7.24.5.1)
   std::optional<std::string> read_c_string(const char* string) {
      const void* terminator = std::memchr(string, '\0', Options::max_string_length + 1);
      if (terminator == nullptr) {
         return std::nullopt;
      }
      return std::string(string, static_cast<const char*>(terminator));
   }

   // same, but throws an exception of type "Exception" if the string is too long
   template <typename Exception>
   std::string read_c_string(const char* string, const char* description) {
      std::optional<std::string> result = read_c_string(string);
      if (!result.has_value()) {
         throw Exception(std::string("The ") + description + " has more than " +
            std::to_string(Options::max_string_length) + " characters");
      }
      return std::move(*result);
   }
} // namespace

void uno_get_version(uno_int* major, uno_int* minor, uno_int* patch) UNO_NOEXCEPT {
   if (major != nullptr) {
      *major = UNO_VERSION_MAJOR;
   }
   if (minor != nullptr) {
      *minor = UNO_VERSION_MINOR;
   }
   if (patch != nullptr) {
      *patch = UNO_VERSION_PATCH;
   }
}

const char* uno_status_message(uno_int status) UNO_NOEXCEPT {
   switch (status) {
      case UNO_STATUS_SUCCESS: return "success";
      case UNO_STATUS_INVALID_ARGUMENT: return "invalid argument";
      case UNO_STATUS_INVALID_INDEX: return "the index is not valid";
      case UNO_STATUS_INVALID_VALUE: return "the value is not valid";
      case UNO_STATUS_NOT_FOUND: return "the option does not exist";
      case UNO_STATUS_WRONG_TYPE: return "the option has a different type";
      case UNO_STATUS_INVALID_FILE: return "the option file cannot be opened or is malformed";
      case UNO_STATUS_NOT_SET: return "the option has no value";
      case UNO_STATUS_NOT_AVAILABLE: return "the result is not available";
      case UNO_STATUS_INVALID_MODEL: return "the model is incomplete or invalid";
      case UNO_STATUS_INVALID_OPTIONS: return "the options cannot be resolved";
      case UNO_STATUS_BUSY: return "the solver is in use by an optimization in progress";
      case UNO_STATUS_ERROR: return "an error occurred";
      default: return "unknown status";
   }
}

uno_int uno_create_model(uno_int problem_type, uno_int number_variables, const double* variables_lower_bounds,
      const double* variables_upper_bounds, uno_int base_indexing, uno_model** model) UNO_NOEXCEPT {
   const uno_int status = uno_create_unconstrained_model(problem_type, number_variables, base_indexing, model);
   if (status != UNO_STATUS_SUCCESS) {
      return status;
   }
   // NULL bounds are infinite. Setting the bounds of a valid model cannot fail
   if (variables_lower_bounds != nullptr) {
      uno_set_variables_lower_bounds(*model, variables_lower_bounds);
   }
   if (variables_upper_bounds != nullptr) {
      uno_set_variables_upper_bounds(*model, variables_upper_bounds);
   }
   return UNO_STATUS_SUCCESS;
}

uno_int uno_create_unconstrained_model(uno_int problem_type, uno_int number_variables, uno_int base_indexing,
      uno_model** model) UNO_NOEXCEPT {
   if (model == nullptr) {
      report_error("Please specify a valid pointer to the model.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   *model = nullptr;
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (number_variables <= 0) {
         WARNING << "Please specify a positive number of variables."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (problem_type != UNO_PROBLEM_LINEAR && problem_type != UNO_PROBLEM_QUADRATIC && problem_type != UNO_PROBLEM_NONLINEAR) {
         WARNING << "Please specify a valid problem type."  << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      if (base_indexing != UNO_ZERO_BASED_INDEXING && base_indexing != UNO_ONE_BASED_INDEXING) {
         WARNING << "Please specify a valid base indexing." << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      // owned by a unique_ptr until the model is complete
      auto user_model = std::make_unique<uno_model>(static_cast<ProblemType>(problem_type), number_variables, base_indexing);
      // set (-inf, +inf) bounds
      const size_t unsigned_number_variables = static_cast<size_t>(number_variables);
      user_model->variables_lower_bounds.resize(unsigned_number_variables, -Inf);
      user_model->variables_upper_bounds.resize(unsigned_number_variables, Inf);
      // create the initial primal point
      user_model->initial_primal_iterate.resize(unsigned_number_variables, 0.);
      *model = user_model.release();
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_model_name(uno_model* model, const char* name) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (name == nullptr) {
         user_model->name.clear();
         return UNO_STATUS_SUCCESS;
      }
      std::optional<std::string> model_name = read_c_string(name);
      if (!model_name.has_value()) {
         WARNING << "The model name has more than " << Options::max_string_length << " characters." << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      user_model->name = std::move(*model_name);
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_variables_lower_bounds(uno_model* model, const double* variables_lower_bounds) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (variables_lower_bounds == nullptr) {
         WARNING << "Please specify a valid array of bounds."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // copy the bounds internally
      for (size_t variable_index: Range(static_cast<size_t>(user_model->number_variables))) {
         user_model->variables_lower_bounds[variable_index] = variables_lower_bounds[variable_index];
      }
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_variables_upper_bounds(uno_model* model, const double* variables_upper_bounds) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (variables_upper_bounds == nullptr) {
         WARNING << "Please specify a valid array of bounds."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // copy the bounds internally
      for (size_t variable_index: Range(static_cast<size_t>(user_model->number_variables))) {
         user_model->variables_upper_bounds[variable_index] = variables_upper_bounds[variable_index];
      }
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_variable_lower_bound(uno_model* model, uno_int variable_index, double lower_bound) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (!is_valid_index(variable_index, user_model->base_indexing, user_model->number_variables)) {
         WARNING << "Please specify a valid index."  << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // shift the index with the base indexing
      variable_index -= user_model->base_indexing;
      user_model->variables_lower_bounds[static_cast<size_t>(variable_index)] = lower_bound;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_variable_upper_bound(uno_model* model, uno_int variable_index, double upper_bound) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (!is_valid_index(variable_index, user_model->base_indexing, user_model->number_variables)) {
         WARNING << "Please specify a valid index."  << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // shift the index with the base indexing
      variable_index -= user_model->base_indexing;
      user_model->variables_upper_bounds[static_cast<size_t>(variable_index)] = upper_bound;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_objective(uno_model* model, uno_int optimization_sense, uno_objective_callback objective_function,
      uno_objective_gradient_callback objective_gradient) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (optimization_sense != UNO_MINIMIZE && optimization_sense != UNO_MAXIMIZE) {
         WARNING << "Please specify a valid objective sense."  << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->optimization_sense = optimization_sense;
      user_model->objective_function = objective_function;
      user_model->objective_gradient = objective_gradient;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_constraints(uno_model* model, uno_int number_constraints, uno_constraints_callback constraint_functions,
      const double* constraints_lower_bounds, const double* constraints_upper_bounds, uno_int number_jacobian_nonzeros,
      const uno_int* jacobian_row_indices, const uno_int* jacobian_column_indices, uno_constraints_jacobian_callback jacobian) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (number_constraints <= 0) {
         WARNING << "Please specify a positive number of constraints."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (number_jacobian_nonzeros < 0) {
         WARNING << "Please specify a nonnegative number of Jacobian nonzeros."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (0 < number_jacobian_nonzeros && (jacobian_row_indices == nullptr || jacobian_column_indices == nullptr)) {
         WARNING << "Please specify valid Jacobian row and column indices."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // build the new data first: if an allocation fails, the model is left untouched
      const size_t unsigned_number_constraints = static_cast<size_t>(number_constraints);
      const size_t unsigned_number_jacobian_nonzeros = static_cast<size_t>(number_jacobian_nonzeros);
      // the Jacobian entries must lie within the (m x n) matrix: Uno indexes its arrays with them
      if (const std::optional<size_t> entry = find_out_of_range_entry(jacobian_row_indices, jacobian_column_indices,
            unsigned_number_jacobian_nonzeros, number_constraints, user_model->number_variables, user_model->base_indexing)) {
         WARNING << "The Jacobian entry " << *entry << " (" << jacobian_row_indices[*entry] << ", " <<
            jacobian_column_indices[*entry] << ") is out of range." << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // copy the bounds internally. NULL bounds are infinite (as for the variables)
      std::vector<double> lower_bounds(unsigned_number_constraints, -Inf);
      std::vector<double> upper_bounds(unsigned_number_constraints, Inf);
      for (size_t constraint_index: Range(unsigned_number_constraints)) {
         if (constraints_lower_bounds != nullptr) {
            lower_bounds[constraint_index] = constraints_lower_bounds[constraint_index];
         }
         if (constraints_upper_bounds != nullptr) {
            upper_bounds[constraint_index] = constraints_upper_bounds[constraint_index];
         }
      }
      // copy the Jacobian sparsity (in C indexing) to allow the calling code to dispose of its vectors
      std::vector<uno_int> row_indices(unsigned_number_jacobian_nonzeros);
      std::vector<uno_int> column_indices(unsigned_number_jacobian_nonzeros);
      for (size_t index: Range(unsigned_number_jacobian_nonzeros)) {
         row_indices[index] = jacobian_row_indices[index] - user_model->base_indexing;
         column_indices[index] = jacobian_column_indices[index] - user_model->base_indexing;
      }
      // the initial dual point
      std::vector<double> initial_dual_iterate(unsigned_number_constraints, 0.);

      // commit the new data (cannot throw). The counts are set last
      user_model->constraint_functions = constraint_functions;
      user_model->constraints_lower_bounds = std::move(lower_bounds);
      user_model->constraints_upper_bounds = std::move(upper_bounds);
      user_model->jacobian_row_indices = std::move(row_indices);
      user_model->jacobian_column_indices = std::move(column_indices);
      user_model->jacobian = jacobian;
      user_model->initial_dual_iterate = std::move(initial_dual_iterate);
      user_model->number_jacobian_nonzeros = number_jacobian_nonzeros;
      user_model->number_constraints = number_constraints;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_constraints_lower_bounds(uno_model* model, const double* constraints_lower_bounds) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (constraints_lower_bounds == nullptr) {
         WARNING << "Please specify a valid array of bounds."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // copy the bounds internally
      for (size_t constraint_index: Range(static_cast<size_t>(user_model->number_constraints))) {
         user_model->constraints_lower_bounds[constraint_index] = constraints_lower_bounds[constraint_index];
      }
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_constraints_upper_bounds(uno_model* model, const double* constraints_upper_bounds) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (constraints_upper_bounds == nullptr) {
         WARNING << "Please specify a valid array of bounds."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // copy the bounds internally
      for (size_t constraint_index: Range(static_cast<size_t>(user_model->number_constraints))) {
         user_model->constraints_upper_bounds[constraint_index] = constraints_upper_bounds[constraint_index];
      }
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_constraint_lower_bound(uno_model* model, uno_int constraint_index, double lower_bound) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (!is_valid_index(constraint_index, user_model->base_indexing, user_model->number_constraints)) {
         WARNING << "Please specify a valid index."  << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // shift the index with the base indexing
      constraint_index -= user_model->base_indexing;
      user_model->constraints_lower_bounds[static_cast<size_t>(constraint_index)] = lower_bound;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_constraint_upper_bound(uno_model* model, uno_int constraint_index, double upper_bound) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (!is_valid_index(constraint_index, user_model->base_indexing, user_model->number_constraints)) {
         WARNING << "Please specify a valid index."  << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // shift the index with the base indexing
      constraint_index -= user_model->base_indexing;
      user_model->constraints_upper_bounds[static_cast<size_t>(constraint_index)] = upper_bound;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_jacobian_operator(uno_model* model, uno_constraints_jacobian_operator_callback jacobian_operator) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->jacobian_operator = jacobian_operator;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_jacobian_transposed_operator(uno_model* model, uno_constraints_jacobian_transposed_operator_callback jacobian_transposed_operator) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->jacobian_transposed_operator = jacobian_transposed_operator;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_lagrangian_hessian(uno_model* model, uno_int number_hessian_nonzeros, uno_int hessian_triangular_part,
      const uno_int* hessian_row_indices, const uno_int* hessian_column_indices, uno_lagrangian_hessian_callback lagrangian_hessian) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (number_hessian_nonzeros < 0) {
         WARNING << "Please specify a nonnegative number of Lagrangian Hessian nonzeros."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (0 < number_hessian_nonzeros && (hessian_row_indices == nullptr || hessian_column_indices == nullptr)) {
         WARNING << "Please specify valid Lagrangian Hessian row and column indices."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (hessian_triangular_part != UNO_LOWER_TRIANGLE && hessian_triangular_part != UNO_UPPER_TRIANGLE) {
         WARNING << "Please specify a correct Hessian triangle in {'" << static_cast<char>(UNO_LOWER_TRIANGLE) << "', '" <<
            static_cast<char>(UNO_UPPER_TRIANGLE) << "'}."  << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      // the Hessian entries must lie within the (n x n) matrix: Uno indexes its arrays with them
      if (const std::optional<size_t> entry = find_out_of_range_entry(hessian_row_indices, hessian_column_indices,
            static_cast<size_t>(number_hessian_nonzeros), user_model->number_variables, user_model->number_variables,
            user_model->base_indexing)) {
         WARNING << "The Lagrangian Hessian entry " << *entry << " (" << hessian_row_indices[*entry] << ", " <<
            hessian_column_indices[*entry] << ") is out of range." << std::endl;
         return UNO_STATUS_INVALID_INDEX;
      }
      // copy the Hessian sparsity to allow the calling code to dispose of its vectors. They are built first: if an
      // allocation fails, the model is left untouched. The whole Hessian is replaced: an empty Hessian (no nonzeros) is
      // an explicit zero matrix if a callback is given, and does not change the problem type declared by the user.
      // From now on, we only maintain the lower triangle. The Hessian is symmetric: an entry given in the other
      // triangle than the declared one is the same matrix entry, and is mirrored into the lower triangle
      const size_t unsigned_number_hessian_nonzeros = static_cast<size_t>(number_hessian_nonzeros);
      std::vector<uno_int> row_indices(unsigned_number_hessian_nonzeros);
      std::vector<uno_int> column_indices(unsigned_number_hessian_nonzeros);
      for (size_t index: Range(unsigned_number_hessian_nonzeros)) {
         row_indices[index] = std::max(hessian_row_indices[index], hessian_column_indices[index]);
         column_indices[index] = std::min(hessian_row_indices[index], hessian_column_indices[index]);
      }
      // commit the new data (cannot throw)
      user_model->hessian_row_indices = std::move(row_indices);
      user_model->hessian_column_indices = std::move(column_indices);
      user_model->hessian_triangular_part = UNO_LOWER_TRIANGLE;
      user_model->lagrangian_hessian = lagrangian_hessian;
      // the count is set last
      user_model->number_hessian_nonzeros = number_hessian_nonzeros;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_lagrangian_hessian_operator(uno_model* model, uno_lagrangian_hessian_operator_callback lagrangian_hessian_operator) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->lagrangian_hessian_operator = lagrangian_hessian_operator;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_lagrangian_sign_convention(uno_model* model, uno_int lagrangian_sign_convention) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (lagrangian_sign_convention != UNO_MULTIPLIER_NEGATIVE && lagrangian_sign_convention != UNO_MULTIPLIER_POSITIVE) {
         WARNING << "Please specify a Lagrangian sign convention in {" << UNO_MULTIPLIER_NEGATIVE << ", " <<
            UNO_MULTIPLIER_POSITIVE << "}."  << std::endl;
         return UNO_STATUS_INVALID_VALUE;
      }
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->lagrangian_sign_convention = lagrangian_sign_convention;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_user_data(uno_model* model, void* user_data) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      user_model->user_data = user_data;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_evaluation_workspace_destructor(uno_model* model, uno_evaluation_workspace_destructor workspace_destructor) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      model->workspace_destructor = workspace_destructor;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_initial_primal_iterate_component(uno_model* model, uno_int index, double initial_primal_component) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (is_valid_index(index, user_model->base_indexing, user_model->number_variables)) {
         // shift the index with the base indexing
         index -= user_model->base_indexing;
         user_model->initial_primal_iterate[static_cast<size_t>(index)] = initial_primal_component;
         return UNO_STATUS_SUCCESS;
      }
      WARNING << "Please specify a valid index."  << std::endl;
      return UNO_STATUS_INVALID_INDEX;
   });
}

uno_int uno_set_initial_dual_iterate_component(uno_model* model, uno_int index, double initial_dual_component) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      CUserModel* user_model = static_cast<CUserModel*>(model);
      if (is_valid_index(index, user_model->base_indexing, user_model->number_constraints)) {
         // shift the index with the base indexing
         index -= user_model->base_indexing;
         user_model->initial_dual_iterate[static_cast<size_t>(index)] = initial_dual_component;
         return UNO_STATUS_SUCCESS;
      }
      WARNING << "Please specify a valid index."  << std::endl;
      return UNO_STATUS_INVALID_INDEX;
   });
}

uno_int uno_set_initial_primal_iterate(uno_model* model, const double* initial_primal_iterate) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (initial_primal_iterate != nullptr) {
         CUserModel* user_model = static_cast<CUserModel*>(model);
         // copy the initial primal point
         for (size_t variable_index: Range(static_cast<size_t>(user_model->number_variables))) {
            user_model->initial_primal_iterate[variable_index] = initial_primal_iterate[variable_index];
         }
         return UNO_STATUS_SUCCESS;
      }
      WARNING << "Please specify a valid iterate."  << std::endl;
      return UNO_STATUS_INVALID_ARGUMENT;
   });
}

uno_int uno_set_initial_dual_iterate(uno_model* model, const double* initial_dual_iterate) UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      if (model == nullptr) {
         WARNING << "Please specify a valid model."  << std::endl;
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (initial_dual_iterate != nullptr) {
         CUserModel* user_model = static_cast<CUserModel*>(model);
         // copy the initial dual point
         for (size_t constraint_index: Range(static_cast<size_t>(user_model->number_constraints))) {
            user_model->initial_dual_iterate[constraint_index] = initial_dual_iterate[constraint_index];
         }
         return UNO_STATUS_SUCCESS;
      }
      WARNING << "Please specify a valid iterate."  << std::endl;
      return UNO_STATUS_INVALID_ARGUMENT;
   });
}

namespace {
   // gets a dimension of the model
   uno_int get_model_dimension(const uno_model* model, uno_int* dimension, const uno_int CUserModel::* member) noexcept {
      if (model == nullptr || dimension == nullptr) {
         report_error("Please specify a valid model and a valid pointer to the value.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      *dimension = model->*member;
      return UNO_STATUS_SUCCESS;
   }
} // namespace

uno_int uno_get_model_number_variables(const uno_model* model, uno_int* number_variables) UNO_NOEXCEPT {
   return get_model_dimension(model, number_variables, &CUserModel::number_variables);
}

uno_int uno_get_model_number_constraints(const uno_model* model, uno_int* number_constraints) UNO_NOEXCEPT {
   return get_model_dimension(model, number_constraints, &CUserModel::number_constraints);
}

uno_int uno_create_solver(uno_solver** solver) UNO_NOEXCEPT {
   if (solver == nullptr) {
      report_error("Please specify a valid pointer to the solver.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   *solver = nullptr;
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      auto new_solver = std::make_unique<uno_solver>();
      DefaultOptions::load(new_solver->default_options);
      *solver = new_solver.release();
      return UNO_STATUS_SUCCESS;
   });
}

namespace {
   // runs a function that deals with options and converts its exceptions into a status code: no exception crosses the
   // C interface
   template <typename Function>
   uno_int guard_options(Function&& function) noexcept {
      try {
         function();
         return UNO_STATUS_SUCCESS;
      }
      catch (const OptionNotFound& exception) {
         report_error(exception.what());
         return UNO_STATUS_NOT_FOUND;
      }
      catch (const OptionWrongType& exception) {
         report_error(exception.what());
         return UNO_STATUS_WRONG_TYPE;
      }
      catch (const InvalidOptionValue& exception) {
         report_error(exception.what());
         return UNO_STATUS_INVALID_VALUE;
      }
      catch (const InvalidOptionFile& exception) {
         report_error(exception.what());
         return UNO_STATUS_INVALID_FILE;
      }
      catch (const std::exception& exception) {
         report_error(exception.what());
         return UNO_STATUS_ERROR;
      }
      catch (...) {
         report_error("An unknown error occurred");
         return UNO_STATUS_ERROR;
      }
   }

   // the options set by the preset (none for "auto", whose options depend on the model)
   Options compute_preset_options(const Options& user_options, const Options& default_options) {
      Options preset_options{};
      const std::string preset = user_options.get_string_optional("preset").value_or(default_options.get_string("preset"));
      if (preset != "auto") {
         Presets::set(preset_options, preset);
      }
      return preset_options;
   }

   // modifies a copy of the user options, then commits it: if any step fails, the options of the solver are unchanged
   // (called with the logger stream of the solver installed: see with_solver)
   template <typename Modifier>
   uno_int modify_user_options(uno_solver& solver, Modifier&& modify) noexcept {
      return guard_options([&]() {
         Options user_options = solver.user_options;
         modify(user_options);
         Options preset_options = compute_preset_options(user_options, solver.default_options);
         // commit
         solver.user_options = std::move(user_options);
         solver.preset_options = std::move(preset_options);
         solver.options_consistent_with_solve = false;
         solver.solve_options = Options{};
         ++solver.options_version;
      });
   }

   // sets a particular option. "option_value_valid" is false for a null option value
   template <typename Setter>
   uno_int set_user_option(uno_solver* solver, const char* option_name, bool option_value_valid, Setter&& setter) noexcept {
      return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](uno_solver& solver_data) -> uno_int {
         if (option_name == nullptr) {
            report_error("Please specify a valid option name.");
            return UNO_STATUS_INVALID_ARGUMENT;
         }
         if (!option_value_valid) {
            report_error("Please specify a valid option value.");
            return UNO_STATUS_INVALID_ARGUMENT;
         }
         return modify_user_options(solver_data, [&](Options& options) {
            setter(options, read_c_string<OptionNotFound>(option_name, "option name"));
         });
      });
   }
} // namespace

uno_int uno_set_solver_integer_option(uno_solver* solver, const char* option_name, uno_int option_value) UNO_NOEXCEPT {
   return set_user_option(solver, option_name, true, [&](Options& options, const std::string& name) {
      options.set_integer(name, option_value);
   });
}

uno_int uno_set_solver_double_option(uno_solver* solver, const char* option_name, double option_value) UNO_NOEXCEPT {
   return set_user_option(solver, option_name, true, [&](Options& options, const std::string& name) {
      options.set_double(name, option_value);
   });
}

uno_int uno_set_solver_bool_option(uno_solver* solver, const char* option_name, bool option_value) UNO_NOEXCEPT {
   return set_user_option(solver, option_name, true, [&](Options& options, const std::string& name) {
      options.set_bool(name, option_value);
   });
}

uno_int uno_set_solver_string_option(uno_solver* solver, const char* option_name, const char* option_value) UNO_NOEXCEPT {
   return set_user_option(solver, option_name, option_value != nullptr, [&](Options& options, const std::string& name) {
      options.set_string(name, read_c_string<InvalidOptionValue>(option_value, "option value"));
   });
}

uno_int uno_get_option_type(const char* option_name, uno_int* option_type) UNO_NOEXCEPT {
   if (option_name == nullptr || option_type == nullptr) {
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   try {
      const std::optional<std::string> name = read_c_string(option_name);
      if (!name.has_value()) {
         return UNO_STATUS_NOT_FOUND;
      }
      const auto type = Options::option_types.find(*name);
      if (type == Options::option_types.end()) {
         return UNO_STATUS_NOT_FOUND;
      }
      *option_type = static_cast<uno_int>(type->second);
      return UNO_STATUS_SUCCESS;
   }
   catch (...) {
      return UNO_STATUS_ERROR;
   }
}

uno_int uno_get_number_options() UNO_NOEXCEPT {
   return static_cast<uno_int>(Options::option_types.size());
}

uno_int uno_get_option(uno_int index, const char** option_name, uno_int* option_type) UNO_NOEXCEPT {
   if (option_name == nullptr || option_type == nullptr) {
      report_error("Please specify valid pointers to the option name and type.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   if (index < 0 || static_cast<size_t>(index) >= Options::option_types.size()) {
      report_error("Please specify a valid option index.");
      return UNO_STATUS_INVALID_INDEX;
   }
   try {
      const auto& [name, type] = Options::sorted_option_types()[static_cast<size_t>(index)];
      *option_name = name.c_str();
      *option_type = static_cast<uno_int>(type);
      return UNO_STATUS_SUCCESS;
   }
   catch (const std::exception& exception) {
      report_error(exception.what());
      return UNO_STATUS_ERROR;
   }
   catch (...) {
      report_error("An unknown error occurred");
      return UNO_STATUS_ERROR;
   }
}

uno_int uno_load_solver_option_file(uno_solver* solver, const char* file_name) UNO_NOEXCEPT {
   return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](uno_solver& solver_data) -> uno_int {
      if (file_name == nullptr) {
         report_error("Please specify a valid option file name.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      return modify_user_options(solver_data, [&](Options& options) {
         Options::load_option_file(options, read_c_string<InvalidOptionFile>(file_name, "option file name"));
      });
   });
}

uno_int uno_set_solver_preset(uno_solver* solver, const char* preset_name) UNO_NOEXCEPT {
   return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](uno_solver& solver_data) -> uno_int {
      if (preset_name == nullptr) {
         report_error("Please specify a valid preset.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      return modify_user_options(solver_data, [&](Options& options) {
         options.set_string("preset", read_c_string<InvalidOptionValue>(preset_name, "preset name"));
      });
   });
}

uno_int uno_set_solver_callbacks(uno_solver* solver, uno_notify_acceptable_iterate_callback notify_acceptable_iterate_callback,
      uno_termination_callback termination_callback, void* user_data) UNO_NOEXCEPT {
   return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](uno_solver& solver_data) -> uno_int {
      if (solver_data.optimizing) {
         report_error("The callbacks of a solver cannot be replaced during its optimization.");
         return UNO_STATUS_BUSY;
      }
      return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
         // replaces (and deletes) the previous callbacks
         solver_data.user_callbacks = std::make_unique<CUserCallbacks>(notify_acceptable_iterate_callback,
            termination_callback, user_data);
         return UNO_STATUS_SUCCESS;
      });
   });
}

namespace {
   // checks the iterate and the output pointer, then writes the value
   template <typename T, typename Getter>
   uno_int get_iterate_value(const uno_iterate* iterate, T* value, Getter&& get) noexcept {
      if (iterate == nullptr || value == nullptr) {
         report_error("Please specify a valid iterate and a valid pointer to the value.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      *value = get(*iterate);
      return UNO_STATUS_SUCCESS;
   }

   // copies a vector of the iterate into an array of size "array_size", which must equal the size of the vector: nothing
   // is written otherwise. A null pointer is allowed for an empty vector
   template <typename Vector>
   uno_int get_iterate_vector(const uno_iterate* iterate, uno_int array_size, double* values,
         const Vector& (*vector)(const uno_iterate&)) noexcept {
      if (iterate == nullptr) {
         report_error("Please specify a valid iterate.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      const Vector& iterate_vector = vector(*iterate);
      const size_t number_values = iterate_vector.size();
      if (array_size < 0 || static_cast<size_t>(array_size) != number_values) {
         report_error("The size of the array differs from the dimension of the iterate (see "
            "uno_get_model_number_variables and uno_get_model_number_constraints).");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (values == nullptr && 0 < number_values) {
         report_error("Please specify a valid pointer to the values.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      for (size_t index: Range(number_values)) {
         values[index] = iterate_vector[index];
      }
      return UNO_STATUS_SUCCESS;
   }
} // namespace

uno_int uno_iterate_get_primals(const uno_iterate* iterate, uno_int size, double* primals) UNO_NOEXCEPT {
   return get_iterate_vector(iterate, size, primals,
      +[](const uno_iterate& data) -> const Vector<double>& { return data.primals; });
}

uno_int uno_iterate_get_constraint_multipliers(const uno_iterate* iterate, uno_int size, double* constraint_multipliers) UNO_NOEXCEPT {
   return get_iterate_vector(iterate, size, constraint_multipliers,
      +[](const uno_iterate& data) -> const Vector<double>& { return data.multipliers.constraints; });
}

uno_int uno_iterate_get_lower_bound_multipliers(const uno_iterate* iterate, uno_int size, double* lower_bound_multipliers) UNO_NOEXCEPT {
   return get_iterate_vector(iterate, size, lower_bound_multipliers,
      +[](const uno_iterate& data) -> const Vector<double>& { return data.multipliers.lower_bounds; });
}

uno_int uno_iterate_get_upper_bound_multipliers(const uno_iterate* iterate, uno_int size, double* upper_bound_multipliers) UNO_NOEXCEPT {
   return get_iterate_vector(iterate, size, upper_bound_multipliers,
      +[](const uno_iterate& data) -> const Vector<double>& { return data.multipliers.upper_bounds; });
}

uno_int uno_iterate_get_objective_multiplier(const uno_iterate* iterate, double* objective_multiplier) UNO_NOEXCEPT {
   return get_iterate_value(iterate, objective_multiplier, [](const uno_iterate& data) { return data.objective_multiplier; });
}

uno_int uno_iterate_get_primal_feasibility(const uno_iterate* iterate, double* primal_feasibility) UNO_NOEXCEPT {
   return get_iterate_value(iterate, primal_feasibility, [](const uno_iterate& data) { return data.primal_feasibility; });
}

uno_int uno_iterate_get_stationarity(const uno_iterate* iterate, double* stationarity) UNO_NOEXCEPT {
   return get_iterate_value(iterate, stationarity, [](const uno_iterate& data) { return data.stationarity; });
}

uno_int uno_iterate_get_complementarity(const uno_iterate* iterate, double* complementarity) UNO_NOEXCEPT {
   return get_iterate_value(iterate, complementarity, [](const uno_iterate& data) { return data.complementarity; });
}

uno_int uno_evaluation_context_get_workspace(const uno_evaluation_context* context, void** workspace) UNO_NOEXCEPT {
   if (context == nullptr || workspace == nullptr) {
      report_error("Please specify a valid evaluation context and a valid pointer to the workspace.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   *workspace = context->workspace;
   return UNO_STATUS_SUCCESS;
}

uno_int uno_evaluation_context_set_workspace(uno_evaluation_context* context, void* workspace) UNO_NOEXCEPT {
   if (context == nullptr) {
      report_error("Please specify a valid evaluation context.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   context->workspace = workspace;
   return UNO_STATUS_SUCCESS;
}

uno_int uno_set_logger_stream_callback(uno_logger_stream_callback logger_stream_callback, void* user_data) UNO_NOEXCEPT {
   if (logger_stream_callback == nullptr) {
      report_error("Please specify a valid logger stream callback.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      // the logger never refers to a deleted stream
      COStream* stream = new COStream(logger_stream_callback, user_data);
      Logger::set_stream(*stream);
      delete c_ostream;
      c_ostream = stream;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_reset_logger_stream() UNO_NOEXCEPT {
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      Logger::set_stream(std::cout);
      delete c_ostream;
      c_ostream = nullptr;
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_set_solver_logger_stream_callback(uno_solver* solver, uno_logger_stream_callback logger_stream_callback,
      void* user_data) UNO_NOEXCEPT {
   if (solver == nullptr) {
      report_error("Please specify a valid solver.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   uno_solver& solver_data = *solver;
   if (logger_stream_callback == nullptr) {
      const LoggerScope logger_scope = solver_logger_scope(solver_data);
      report_error("Please specify a valid logger stream callback.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   if (solver_data.optimizing) {
      // during the optimization, the stream in use would be destroyed
      const LoggerScope logger_scope = solver_logger_scope(solver_data);
      report_error("The logger stream of a solver cannot be replaced during its optimization.");
      return UNO_STATUS_BUSY;
   }
   // (no logger scope: the stream of the solver is replaced)
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      // replaces (and flushes and deletes) the previous stream
      solver_data.logger_stream = std::make_unique<COStream>(logger_stream_callback, user_data);
      return UNO_STATUS_SUCCESS;
   });
}

uno_int uno_reset_solver_logger_stream(uno_solver* solver) UNO_NOEXCEPT {
   if (solver == nullptr) {
      report_error("Please specify a valid solver.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   uno_solver& solver_data = *solver;
   if (solver_data.optimizing) {
      // the stream in use would be destroyed
      const LoggerScope logger_scope = solver_logger_scope(solver_data);
      report_error("The logger stream of a solver cannot be replaced during its optimization.");
      return UNO_STATUS_BUSY;
   }
   return guard(UNO_STATUS_ERROR, [&]() -> uno_int {
      solver_data.logger_stream.reset();
      return UNO_STATUS_SUCCESS;
   });
}

namespace {
   uno_int optimize(uno_solver* solver, uno_model* model) noexcept;
} // namespace

uno_int uno_optimize(uno_solver* solver, uno_model* model) UNO_NOEXCEPT {
   if (solver == nullptr) {
      report_error("Please specify a valid solver.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   const uno_int status = optimize(solver, model);
   // the solver was destroyed during its optimization (e.g. from a callback): the destruction was deferred until now.
   // A nested call (e.g. uno_optimize called from a callback, which returns UNO_STATUS_BUSY) does not destroy it
   if (solver->destruction_requested && !solver->optimizing) {
      delete solver;
   }
   return status;
}

namespace {
uno_int optimize(uno_solver* solver, uno_model* model) noexcept {
   // the output of the optimization goes to the logger stream of the solver (if any). The logger level set by the
   // options applies to this optimization only
   const LoggerScope logger_scope = solver_logger_scope(*solver);
   if (solver->optimizing) {
      report_error("A solver cannot be used by another optimization during its optimization.");
      return UNO_STATUS_BUSY;
   }
   // the callbacks and the logger stream of the solver cannot be replaced until the end of the optimization
   struct OptimizingFlag {
      bool& optimizing;
      explicit OptimizingFlag(bool& optimizing): optimizing(optimizing) { this->optimizing = true; }
      ~OptimizingFlag() { this->optimizing = false; }
      OptimizingFlag(const OptimizingFlag&) = delete;
      OptimizingFlag& operator=(const OptimizingFlag&) = delete;
   };
   const OptimizingFlag optimizing_flag{solver->optimizing};
   // the result of a previous optimization does not correspond to this optimization
   solver->result.reset();
   solver->options_consistent_with_solve = false;
   solver->solve_options = Options{};
   const std::uint64_t options_version = solver->options_version;

   if (model == nullptr) {
      report_error("Please specify a valid model.");
      return UNO_STATUS_INVALID_ARGUMENT;
   }
   CUserModel* user_model = static_cast<CUserModel*>(model);
   if (const std::optional<std::string> missing_element = user_model->find_missing_element()) {
      report_error(missing_element->c_str());
      return UNO_STATUS_INVALID_MODEL;
   }
   // invalid data (e.g. crossed bounds) would make Uno return a wrong result
   try {
      if (const std::optional<std::string> invalid_element = user_model->find_invalid_element()) {
         report_error(invalid_element->c_str());
         return UNO_STATUS_INVALID_MODEL;
      }
   }
   catch (...) {
      report_error("An error occurred while checking the model");
      return UNO_STATUS_ERROR;
   }

   // the status returned if an exception is raised: it depends on the current stage
   uno_int failure_status = UNO_STATUS_ERROR;
   try {
      // create an instance of UnoModel, a subclass of Model
      const UnoModel uno_model(*model);

      // defaults -> preset -> user options
      failure_status = UNO_STATUS_INVALID_OPTIONS;
      Options full_options = solver->default_options;
      const std::string preset = solver->user_options.get_string_optional("preset").value_or(solver->default_options.get_string("preset"));
      if (preset == "auto") {
         Presets::set(uno_model, full_options, preset, solver->user_options);
      }
      else {
         full_options.overwrite(solver->preset_options);
      }
      full_options.overwrite(solver->user_options);

      // resolve logger (restored at the end of the optimization)
      Logger::set_logger(full_options.get_string("logger"));

      solver->user_options.print("User options");

      // solve the model. Uno::solve reports its errors in the result
      failure_status = UNO_STATUS_ERROR;
      Result result = solver->solver->solve(uno_model, full_options, *solver->user_callbacks);
      // move the new result into uno_solver
      solver->result = std::make_unique<Result>(std::move(result));
      // keep the options used by the solve, so that the getters can return them (including the values picked by the
      // "auto" preset), unless the options were modified during the solve (e.g. from a callback)
      if (solver->options_version == options_version) {
         solver->solve_options = std::move(full_options);
         solver->options_consistent_with_solve = true;
      }
      // flush the logger
      Logger::flush();
      return UNO_STATUS_SUCCESS;
   }
   catch (const std::bad_alloc& exception) {
      report_error(exception.what());
      failure_status = UNO_STATUS_ERROR;
   }
   catch (const std::exception& exception) {
      report_error(exception.what());
   }
   catch (...) {
      report_error("An unknown error occurred");
      failure_status = UNO_STATUS_ERROR;
   }
   try {
      Logger::flush();
   }
   catch (...) {
   }
   return failure_status;
}
} // namespace

namespace {
   // gets the value of an option of type "type": the value set by the user, otherwise by the preset, otherwise the default
   // value. "read" reads the value from a set of options that contains it
   template <typename T, typename Reader>
   uno_int get_solver_option(const uno_solver* solver, const char* option_name, T* option_value, OptionType type, Reader&& read) noexcept {
      if (solver == nullptr) {
         report_error("Please specify a valid solver.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      const LoggerScope logger_scope = solver_logger_scope(*solver);
      if (option_name == nullptr) {
         report_error("Please specify a valid option name.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      if (option_value == nullptr) {
         report_error("Please specify a valid pointer to the option value.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      uno_int status = UNO_STATUS_NOT_SET;
      const uno_int guard_status = guard_options([&]() {
         const std::string name = read_c_string<OptionNotFound>(option_name, "option name");
         // throws OptionNotFound if the option does not exist
         if (Options::get_option_type(name) != type) {
            throw OptionWrongType("The option with name " + name + " has a different type");
         }
         // after a solve (and until the options are modified), the options used by the solve. Otherwise, the user
         // options, then the preset options, then the default options
         const std::array<const Options*, 3> sources = solver->options_consistent_with_solve ?
            std::array<const Options*, 3>{&solver->solve_options, nullptr, nullptr} :
            std::array<const Options*, 3>{&solver->user_options, &solver->preset_options, &solver->default_options};
         for (const Options* options: sources) {
            if (options != nullptr && options->contains(name)) {
               *option_value = read(*options, name);
               status = UNO_STATUS_SUCCESS;
               return;
            }
         }
      });
      return (guard_status == UNO_STATUS_SUCCESS) ? status : guard_status;
   }
} // namespace

uno_int uno_get_solver_integer_option(const uno_solver* solver, const char* option_name, uno_int* option_value) UNO_NOEXCEPT {
   return get_solver_option(solver, option_name, option_value, OptionType::INTEGER,
      [](const Options& options, const std::string& name) { return options.get_int(name); });
}

uno_int uno_get_solver_double_option(const uno_solver* solver, const char* option_name, double* option_value) UNO_NOEXCEPT {
   return get_solver_option(solver, option_name, option_value, OptionType::DOUBLE,
      [](const Options& options, const std::string& name) { return options.get_double(name); });
}

uno_int uno_get_solver_bool_option(const uno_solver* solver, const char* option_name, bool* option_value) UNO_NOEXCEPT {
   return get_solver_option(solver, option_name, option_value, OptionType::BOOL,
      [](const Options& options, const std::string& name) { return options.get_bool(name); });
}

namespace {
   // after a solve, the value of a string option overridden by the solver, otherwise nullptr
   const char* find_option_override(const uno_solver& solver, const char* option_name) {
      if (solver.result != nullptr && solver.options_consistent_with_solve) {
         for (const auto& option_override: solver.result->option_overrides) {
            if (option_override.option_name == option_name) {
               return option_override.new_value.c_str();
            }
         }
      }
      return nullptr;
   }
} // namespace

uno_int uno_get_solver_string_option(const uno_solver* solver, const char* option_name, const char** option_value) UNO_NOEXCEPT {
   // the pointer to the stored string (not a copy)
   const uno_int status = get_solver_option(solver, option_name, option_value, OptionType::STRING,
      [](const Options& options, const std::string& name) { return options.get_string(name).c_str(); });
   // after a solve, an option overridden by the solver has the value used by the solver. The arguments are valid (and
   // option_name has at most UNO_MAX_STRING_LENGTH characters) if the status is UNO_STATUS_SUCCESS or UNO_STATUS_NOT_SET
   if (status == UNO_STATUS_SUCCESS || status == UNO_STATUS_NOT_SET) {
      if (const char* overridden_value = find_option_override(*solver, option_name)) {
         *option_value = overridden_value;
         return UNO_STATUS_SUCCESS;
      }
   }
   return status;
}

namespace {
   // checks the arguments and gets the result of the last optimization. If there is no result (e.g. before the first
   // optimization), returns UNO_STATUS_NOT_AVAILABLE without a message: this is a state, not an error
   // (called with the logger stream of the solver installed: see with_solver)
   uno_int get_result(const uno_solver& solver, bool valid_output, const Result*& result) noexcept {
      if (!valid_output) {
         report_error("Please specify a valid pointer to the value.");
         return UNO_STATUS_INVALID_ARGUMENT;
      }
      result = solver.result.get();
      return (result != nullptr) ? UNO_STATUS_SUCCESS : UNO_STATUS_NOT_AVAILABLE;
   }

   // gets a member of the result of the last optimization
   template <typename T, typename Member>
   uno_int get_result_value(const uno_solver* solver, T* value, const Member Result::* member) noexcept {
      return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](const uno_solver& solver_data) -> uno_int {
         const Result* result{nullptr};
         const uno_int status = get_result(solver_data, value != nullptr, result);
         if (status == UNO_STATUS_SUCCESS) {
            *value = static_cast<T>(result->*member);
         }
         return status;
      });
   }

   // gets one component of a vector of the result, whose size is "size"
   uno_int get_result_component(const uno_solver* solver, uno_int index, double* value, Vector<double> Result::* vector,
         const size_t Result::* size) noexcept {
      return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](const uno_solver& solver_data) -> uno_int {
         const Result* result{nullptr};
         const uno_int status = get_result(solver_data, value != nullptr, result);
         if (status != UNO_STATUS_SUCCESS) {
            return status;
         }
         // shift the index with the base indexing (after the comparison, to avoid an overflow)
         if (index < result->base_indexing || result->*size <= static_cast<size_t>(index - result->base_indexing)) {
            report_error("The index is not valid.");
            return UNO_STATUS_INVALID_INDEX;
         }
         *value = (result->*vector)[static_cast<size_t>(index - result->base_indexing)];
         return UNO_STATUS_SUCCESS;
      });
   }

   // copies a vector of the result (of dimension "dimension") into an array of size "array_size", which must equal the
   // dimension: an array allocated for another model is rejected before anything is written. A null pointer is allowed
   // for an empty vector
   uno_int get_result_vector(const uno_solver* solver, uno_int array_size, double* values, Vector<double> Result::* vector,
         const size_t Result::* dimension) noexcept {
      return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](const uno_solver& solver_data) -> uno_int {
         const Result* result{nullptr};
         const uno_int status = get_result(solver_data, true, result);
         if (status != UNO_STATUS_SUCCESS) {
            return status;
         }
         const size_t number_values = result->*dimension;
         if (array_size < 0 || static_cast<size_t>(array_size) != number_values) {
            report_error("The size of the array differs from the dimension of the result (see "
               "uno_get_model_number_variables and uno_get_model_number_constraints).");
            return UNO_STATUS_INVALID_ARGUMENT;
         }
         if (values == nullptr && 0 < number_values) {
            report_error("Please specify a valid pointer to the values.");
            return UNO_STATUS_INVALID_ARGUMENT;
         }
         const Vector<double>& result_vector = result->*vector;
         for (size_t index: Range(number_values)) {
            values[index] = result_vector[index];
         }
         return UNO_STATUS_SUCCESS;
      });
   }
} // namespace

uno_int uno_get_method_description(const uno_solver* solver, const char** method_description) UNO_NOEXCEPT {
   return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](const uno_solver& solver_data) -> uno_int {
      const Result* result{nullptr};
      const uno_int status = get_result(solver_data, method_description != nullptr, result);
      if (status == UNO_STATUS_SUCCESS) {
         // built from the names of the components: shorter than UNO_MAX_STRING_LENGTH
         *method_description = solver_data.solver->get_method_description().c_str();
      }
      return status;
   });
}

uno_int uno_get_optimization_status(const uno_solver* solver, uno_int* optimization_status) UNO_NOEXCEPT {
   return get_result_value(solver, optimization_status, &Result::optimization_status);
}

uno_int uno_get_solution_status(const uno_solver* solver, uno_int* solution_status) UNO_NOEXCEPT {
   return get_result_value(solver, solution_status, &Result::solution_status);
}

uno_int uno_get_solution_objective(const uno_solver* solver, double* solution_objective) UNO_NOEXCEPT {
   return get_result_value(solver, solution_objective, &Result::solution_objective);
}

uno_int uno_get_primal_solution_component(const uno_solver* solver, uno_int index, double* primal_component) UNO_NOEXCEPT {
   return get_result_component(solver, index, primal_component, &Result::primal_solution, &Result::number_variables);
}

uno_int uno_get_constraint_dual_solution_component(const uno_solver* solver, uno_int index, double* constraint_dual_component) UNO_NOEXCEPT {
   return get_result_component(solver, index, constraint_dual_component, &Result::constraint_dual_solution,
      &Result::number_constraints);
}

uno_int uno_get_lower_bound_dual_solution_component(const uno_solver* solver, uno_int index, double* lower_bound_dual_component) UNO_NOEXCEPT {
   return get_result_component(solver, index, lower_bound_dual_component, &Result::lower_bound_dual_solution,
      &Result::number_variables);
}

uno_int uno_get_upper_bound_dual_solution_component(const uno_solver* solver, uno_int index, double* upper_bound_dual_component) UNO_NOEXCEPT {
   return get_result_component(solver, index, upper_bound_dual_component, &Result::upper_bound_dual_solution,
      &Result::number_variables);
}

uno_int uno_get_primal_solution(const uno_solver* solver, uno_int size, double* primal_solution) UNO_NOEXCEPT {
   return get_result_vector(solver, size, primal_solution, &Result::primal_solution, &Result::number_variables);
}

uno_int uno_get_constraint_dual_solution(const uno_solver* solver, uno_int size, double* constraint_dual_solution) UNO_NOEXCEPT {
   return get_result_vector(solver, size, constraint_dual_solution, &Result::constraint_dual_solution,
      &Result::number_constraints);
}

uno_int uno_get_lower_bound_dual_solution(const uno_solver* solver, uno_int size, double* lower_bound_dual_solution) UNO_NOEXCEPT {
   return get_result_vector(solver, size, lower_bound_dual_solution, &Result::lower_bound_dual_solution,
      &Result::number_variables);
}

uno_int uno_get_upper_bound_dual_solution(const uno_solver* solver, uno_int size, double* upper_bound_dual_solution) UNO_NOEXCEPT {
   return get_result_vector(solver, size, upper_bound_dual_solution, &Result::upper_bound_dual_solution,
      &Result::number_variables);
}

uno_int uno_get_solution_constraints(const uno_solver* solver, uno_int size, double* constraint_values) UNO_NOEXCEPT {
   return get_result_vector(solver, size, constraint_values, &Result::constraint_values, &Result::number_constraints);
}

uno_int uno_get_solution_primal_feasibility(const uno_solver* solver, double* primal_feasibility) UNO_NOEXCEPT {
   return get_result_value(solver, primal_feasibility, &Result::solution_primal_feasibility);
}

uno_int uno_get_solution_stationarity(const uno_solver* solver, double* stationarity) UNO_NOEXCEPT {
   return get_result_value(solver, stationarity, &Result::solution_stationarity);
}

uno_int uno_get_solution_complementarity(const uno_solver* solver, double* complementarity) UNO_NOEXCEPT {
   return get_result_value(solver, complementarity, &Result::solution_complementarity);
}

uno_int uno_get_number_iterations(const uno_solver* solver, uno_int* number_iterations) UNO_NOEXCEPT {
   return get_result_value(solver, number_iterations, &Result::number_iterations);
}

uno_int uno_get_solve_time(const uno_solver* solver, double* solve_time) UNO_NOEXCEPT {
   return with_solver(solver, UNO_STATUS_INVALID_ARGUMENT, [&](const uno_solver& solver_data) -> uno_int {
      const Result* result{nullptr};
      const uno_int status = get_result(solver_data, solve_time != nullptr, result);
      if (status == UNO_STATUS_SUCCESS) {
         *solve_time = result->timers.solve.get_duration();
      }
      return status;
   });
}

uno_int uno_get_number_objective_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT {
   return get_result_value(solver, number_evaluations, &Result::number_objective_evaluations);
}

uno_int uno_get_number_constraint_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT {
   return get_result_value(solver, number_evaluations, &Result::number_constraint_evaluations);
}

uno_int uno_get_number_objective_gradient_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT {
   return get_result_value(solver, number_evaluations, &Result::number_objective_gradient_evaluations);
}

uno_int uno_get_number_jacobian_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT {
   return get_result_value(solver, number_evaluations, &Result::number_jacobian_evaluations);
}

uno_int uno_get_number_hessian_evaluations(const uno_solver* solver, uno_int* number_evaluations) UNO_NOEXCEPT {
   return get_result_value(solver, number_evaluations, &Result::number_hessian_evaluations);
}

uno_int uno_get_number_subproblems_solved(const uno_solver* solver, uno_int* number_subproblems) UNO_NOEXCEPT {
   return get_result_value(solver, number_subproblems, &Result::number_subproblems_solved);
}

void uno_destroy_model(uno_model* model) UNO_NOEXCEPT {
   if (model != nullptr) {
      delete model;
   }
}

void uno_destroy_solver(uno_solver* solver) UNO_NOEXCEPT {
   if (solver == nullptr) {
      return;
   }
   // during its optimization (e.g. from a callback), the solver is in use: it is destroyed when uno_optimize returns
   if (solver->optimizing) {
      solver->destruction_requested = true;
      return;
   }
   delete solver;
}
