// Copyright (c) 2025-2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#ifndef UNO_UNOPY_H
#define UNO_UNOPY_H

#include <algorithm>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "../UserModel.hpp"
#include "model/EvaluationContext.hpp"
#include "optimization/UserTermination.hpp"

namespace py = pybind11;

namespace uno {
   // typed, C-contiguous numpy array, used for all arrays exchanged with Python (a single type avoids
   // pybind11 re-wrapping an array_t of one flavor into another via PyArray_FromAny at each callback)
   template <typename T>
   using ndarray = py::array_t<T, py::array::c_style | py::array::forcecast>;

   // array owned by numpy, with a copy of the buffer. The arrays passed to the callbacks are copies of Uno's buffers: a
   // callback may keep a reference to them (e.g. history.append(x)), which would otherwise be a view of Uno's memory,
   // read after it was modified or freed
   template <typename T>
   ndarray<T> copy_to_array(const T* data, size_t size, bool writeable) {
      using api = py::detail::npy_api;
      auto& numpy = api::get();
      Py_intptr_t shape = static_cast<Py_intptr_t>(size);
      // null data pointer: numpy allocates (and owns) the memory
      PyObject* array = numpy.PyArray_NewFromDescr_(numpy.PyArray_Type_, py::dtype::of<T>().release().ptr(), 1, &shape,
         nullptr, nullptr, 0, nullptr);
      if (array == nullptr) {
         throw py::error_already_set();
      }
      if (0 < size) {
         std::memcpy(py::detail::array_proxy(array)->data, data, size * sizeof(T));
      }
      if (!writeable) {
         py::detail::array_proxy(array)->flags &= ~api::NPY_ARRAY_WRITEABLE_;
      }
      return py::reinterpret_steal<ndarray<T>>(array);
   }

   // input array (read-only copy)
   template <typename T>
   ndarray<T> input_array(const T* data, size_t size) { return copy_to_array(data, size, false); }

   // output array (writeable copy, with the current values of the buffer), copied back into the buffer by copy_output once
   // the callback has returned
   template <typename T>
   ndarray<T> output_array(const T* data, size_t size) { return copy_to_array(data, size, true); }

   // size is the size of the buffer (and of the array when it was created). A callback that resized the array in place
   // (e.g. with ndarray.resize) is a bug: the copy would read or write out of bounds
   template <typename T>
   void copy_output(const ndarray<T>& array, T* data, size_t size) {
      if (static_cast<size_t>(array.size()) != size) {
         throw std::length_error("A callback resized its output array from " + std::to_string(size) + " to " +
            std::to_string(array.size()) + " elements");
      }
      if (0 < size) {
         std::memcpy(data, array.data(), size * sizeof(T));
      }
   }

   // 1D array-like argument (numpy array, list, tuple, ...) converted to a std::vector by the caster below
   template <typename T>
   struct ArrayLike {
      std::vector<T> values;
   };

   template <typename T>
   std::vector<T> to_vector(ArrayLike<T>& array, size_t expected_size, const char* name) {
      if (array.values.size() != expected_size) {
         throw std::invalid_argument(std::string("Dimension mismatch in ") + name + ".");
      }
      return std::move(array.values);
   }
} // namespace

namespace pybind11::detail {
   // whether all the values of a NumPy integer array (of kind 'i' or 'u' and the given item size) fit in the integer
   // type T. The values are read in the widest type of their kind; the types whose whole range fits need no check
   template <typename T>
   bool fits_in(handle source, char kind, size_t itemsize) {
      constexpr bool is_signed = std::is_signed_v<T>;
      if ((kind == 'i' && is_signed && itemsize <= sizeof(T)) || (kind == 'u' && itemsize < sizeof(T)) ||
            (kind == 'u' && !is_signed && itemsize <= sizeof(T))) {
         return true;
      }
      if (kind == 'i') {
         const auto values = array_t<long long, array::c_style | array::forcecast>::ensure(source);
         return values && std::all_of(values.data(), values.data() + values.size(), [](long long value) {
            return static_cast<long long>(std::numeric_limits<T>::min()) <= value &&
               value <= static_cast<long long>(std::numeric_limits<T>::max());
         });
      }
      const auto values = array_t<unsigned long long, array::c_style | array::forcecast>::ensure(source);
      return values && std::all_of(values.data(), values.data() + values.size(), [](unsigned long long value) {
         return value <= static_cast<unsigned long long>(std::numeric_limits<T>::max());
      });
   }

   template <typename T>
   struct type_caster<uno::ArrayLike<T>> {
      PYBIND11_TYPE_CASTER(uno::ArrayLike<T>, const_name("ArrayLike[") + make_caster<T>::name + const_name("]"));

      bool load(handle source, bool convert) {
         // numpy arrays: bulk conversion by numpy, much faster than an element-wise conversion
         if (isinstance<array>(source)) {
            if (!convert && !uno::ndarray<T>::check_(source)) {
               return false;
            }
            // like the conversion of Python sequences, reject non-integer values (e.g. floats) for integer arrays, and
            // values that do not fit in T: the cast below would wrap them (e.g. 2**32 -> 0) before any range check
            if constexpr (std::is_integral_v<T>) {
               const dtype source_dtype = reinterpret_borrow<array>(source).dtype();
               const char kind = source_dtype.kind();
               if (kind != 'i' && kind != 'u') {
                  return false;
               }
               if (!fits_in<T>(source, kind, static_cast<size_t>(source_dtype.itemsize()))) {
                  return false;
               }
            }
            const auto array = uno::ndarray<T>::ensure(source);
            if (!array || array.ndim() != 1) {
               return false;
            }
            this->value.values.assign(array.data(), array.data() + array.size());
            return true;
         }
         // Python sequences: pybind11's element-wise conversion is faster than numpy's on lists
         make_caster<std::vector<T>> sequence_caster;
         if (!sequence_caster.load(source, convert)) {
            return false;
         }
         this->value.values = cast_op<std::vector<T>&&>(std::move(sequence_caster));
         return true;
      }
   };
} // namespace pybind11::detail

namespace uno {
   // the Python object of an evaluation context (unopy.EvaluationContext), passed to the evaluation callbacks as their
   // last argument. The callbacks may attach any Python object to it as workspace (None in a new context), in which they
   // keep the quantities computed at its point. It is shared by the context of Uno and by Python: it remains a valid Python
   // object if the callbacks keep it, but once Uno has destroyed the context (before optimize returns), accessing its
   // workspace raises a RuntimeError
   class PythonEvaluationContextState {
   public:
      [[nodiscard]] const py::object& get_workspace() const {
         this->check_valid();
         return this->workspace;
      }

      void set_workspace(py::object new_workspace) {
         this->check_valid();
         this->workspace = std::move(new_workspace);
      }

      // called with the GIL held
      void invalidate() {
         this->valid = false;
         this->workspace = py::none();
      }

   private:
      bool valid{true};
      py::object workspace{py::none()};

      void check_valid() const {
         if (!this->valid) {
            throw std::runtime_error("The evaluation context was destroyed by Uno: it may be used only during the "
               "optimization");
         }
      }
   };

   // evaluation context of a point (see EvaluationContext) of a Python model
   class PythonEvaluationContext final: public EvaluationContext {
   public:
      PythonEvaluationContext(): state(std::make_shared<PythonEvaluationContextState>()) { }

      ~PythonEvaluationContext() override {
         // the workspace (and the state, if Python does not hold it) are released with the GIL
         py::gil_scoped_acquire gil;
         this->state->invalidate();
         this->state.reset();
      }

      [[nodiscard]] const std::shared_ptr<PythonEvaluationContextState>& get_state() const {
         return this->state;
      }

   private:
      std::shared_ptr<PythonEvaluationContextState> state;
   };

   // the evaluation callbacks take the evaluation context of the point x (unopy.EvaluationContext) as their last argument
   using Objective = std::function<double(ndarray<double>, py::object)>;

   using Constraints = std::function<void(ndarray<double>, ndarray<double>, py::object)>;

   using ObjectiveGradient = std::function<void(ndarray<double>, ndarray<double>, py::object)>;

   using Jacobian = std::function<void(ndarray<double>, ndarray<double>, py::object)>;

   using Hessian = std::function<void(ndarray<double>, double, ndarray<double>, ndarray<double>, py::object)>;

   using JacobianOperator = std::function<void(ndarray<double>, ndarray<double>, ndarray<double>, py::object)>;

   using JacobianTransposedOperator = std::function<void(ndarray<double>, ndarray<double>, ndarray<double>, py::object)>;

   using HessianOperator = std::function<void(ndarray<double>, double, ndarray<double>, ndarray<double>, ndarray<double>, py::object)>;

   using NotifyAcceptableIterateCallback = std::function<void(ndarray<double> /*primals*/,
      ndarray<double> /*lower_bound_multipliers*/, ndarray<double> /*upper_bound_multipliers*/,
      ndarray<double> /*constraint_multipliers*/, double /*objective_multiplier*/, double /*primal_feasibility_residual*/,
      double /*stationarity_residual*/, double /*complementarity_residual*/)>;

   using TerminationCallback = std::function<bool(ndarray<double> /*primals*/, ndarray<double> /*lower_bound_multipliers*/,
      ndarray<double> /*upper_bound_multipliers*/, ndarray<double> /*constraint_multipliers*/, double /*objective_multiplier*/,
      double /*primal_feasibility_residual*/, double /*stationarity_residual*/, double /*complementarity_residual*/)>;

   using PythonUserModel = UserModel<std::optional<Objective>, std::optional<ObjectiveGradient>, std::optional<Constraints>,
      std::optional<Jacobian>, std::optional<JacobianOperator>, std::optional<JacobianTransposedOperator>,
      std::optional<Hessian>, std::optional<HessianOperator>, std::vector<double>, std::optional<py::object>>;
   // Python type of the exception unopy.UserTermination (set when the module is imported)
   inline py::handle& user_termination_type() {
      static py::handle type{};
      return type;
   }

   // Python type of the exception unopy.EvaluationError (set when the module is imported)
   inline py::handle& evaluation_error_type() {
      static py::handle type{};
      return type;
   }

   // tag type of the exception unopy.EvaluationError
   struct PythonEvaluationError {};

   // a Python exception raised by a model callback is an evaluation error (Uno recovers, e.g. by backtracking) if it is
   // an ArithmeticError (ZeroDivisionError, OverflowError, ...), a ValueError (e.g. a math domain error) or a
   // unopy.EvaluationError. Any other exception (TypeError, KeyboardInterrupt, ...) is a bug of the callback or a
   // request to stop: it stops Uno and is raised by optimize
   inline bool is_evaluation_error(const py::error_already_set& error) {
      return error.matches(PyExc_ArithmeticError) || error.matches(PyExc_ValueError) ||
         (evaluation_error_type() && error.matches(evaluation_error_type()));
   }

   // wraps a Python callback: a unopy.UserTermination (or a subclass) raised by the callback becomes a
   // uno::UserTermination, which stops Uno immediately. Any other Python exception is left as is
   template <typename Result, typename... Arguments>
   std::function<Result(Arguments...)> forward_user_termination(std::function<Result(Arguments...)> callback) {
      return [callback = std::move(callback)](Arguments... arguments) -> Result {
         try {
            return callback(std::forward<Arguments>(arguments)...);
         }
         catch (const py::error_already_set& error) {
            if (user_termination_type() && error.matches(user_termination_type())) {
               throw UserTermination();
            }
            throw;
         }
      };
   }

   // a model callback: None (an empty function) is no callback
   template <typename Result, typename... Arguments>
   std::optional<std::function<Result(Arguments...)>> optional_callback(std::function<Result(Arguments...)> callback) {
      if (!callback) {
         return std::nullopt;
      }
      return forward_user_termination(std::move(callback));
   }
} // namespace

#endif // UNO_UNOPY_H