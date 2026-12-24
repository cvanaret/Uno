# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# behavior of the Python bindings: arrays exchanged with the callbacks, argument conversion and validation, results,
# logging

import io
import os
import subprocess
import sys
import time
import numpy as np
import pytest
import unopy
from problems import Inf, hs001, hs015, hs015_hessian


@pytest.fixture
def ipopt(solver):
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	return solver


def describe(array):
	return array.dtype, array.ndim, array.flags.c_contiguous, array.flags.writeable


@pytest.mark.parametrize("number_constraints", [0, 1])
def test_callback_arrays(ipopt, number_constraints):
	"""Inputs are read-only float64 1D arrays (including empty ones), outputs are writeable. All are copies"""
	seen = {}

	def record(name, *arrays):
		seen.setdefault(name, describe(arrays[0]) + tuple(len(a) for a in arrays))
		for a in arrays[1:]:
			seen.setdefault(name + " multipliers", describe(a))

	def objective(x, context):
		record("x", x)
		return float(x @ x)

	def objective_gradient(x, gradient, context):
		record("gradient", gradient)
		gradient[:] = 2.*x

	def constraints(x, values, context):
		record("constraints", values)
		values[0] = x[0] + x[1]

	def jacobian(x, values, context):
		record("jacobian", values)
		values[:] = 1.

	def lagrangian_hessian(x, objective_multiplier, multipliers, values, context):
		record("hessian", values)
		record("hessian input", multipliers)
		values[:] = 2.*objective_multiplier

	def notify(primals, lower_bound_multipliers, upper_bound_multipliers, constraint_multipliers, *residuals):
		record("notify", primals, lower_bound_multipliers, upper_bound_multipliers, constraint_multipliers)

	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	model.set_objective(unopy.MINIMIZE, objective, objective_gradient)
	if number_constraints == 1:
		model.set_constraints(1, constraints, [1.], [Inf], 2, [0, 0], [0, 1], jacobian)
	model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, [0, 1], [0, 1], lagrangian_hessian)
	model.set_initial_primal_iterate([3., 4.])
	ipopt.set_notify_acceptable_iterate_callback(notify)
	result = ipopt.optimize(model)
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS

	read_only, writeable = (np.float64, 1, True, False), (np.float64, 1, True, True)
	assert seen["x"] == read_only + (2,)
	assert seen["gradient"] == writeable + (2,)
	assert seen["hessian"] == writeable + (2,)
	assert seen["hessian input"] == read_only + (number_constraints,)
	# the solver callbacks receive Uno's internal iterate, which may contain slack variables (one per inequality
	# constraint with the ipopt preset), and the bound multipliers of all its variables
	number_primals = seen["notify"][4]
	assert number_primals >= 2
	assert seen["notify"] == read_only + (number_primals, number_primals, number_primals, number_constraints)
	assert seen["notify multipliers"] == read_only
	if number_constraints == 1:
		assert seen["constraints"] == writeable + (1,)
		assert seen["jacobian"] == writeable + (2,)


def test_input_arrays_can_be_kept(ipopt):
	"""The input arrays are copies: a callback may keep them (e.g. to record the history of the iterates)"""
	history = []
	model = hs015()
	model.set_objective(unopy.MINIMIZE, lambda x, context: history.append(x) or 100.*(x[1] - x[0]**2)**2 + (1. - x[0])**2,
		lambda x, g, context: g.__setitem__(slice(None), [400.*x[0]**3 - 400.*x[0]*x[1] + 2.*x[0] - 2., 200.*(x[1] - x[0]**2)]))
	result = ipopt.optimize(model)
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	# the first evaluation is at the initial point, the last ones near the solution
	assert np.array_equal(history[0], [-2., 1.])
	assert np.allclose(history[-1], result.primal_solution, atol=1e-6)
	assert len({x.tobytes() for x in history}) > 1


def test_output_arrays_can_be_kept(ipopt):
	"""The output arrays are copies, copied back once the callback has returned: keeping one is harmless"""
	kept = []

	def constraints(x, values, context):
		values[:] = [x[0]*x[1], x[0] + x[1]**2]
		kept.append(values)

	model = hs015()
	model.set_constraints(2, constraints, [1., 0.], [Inf, Inf], 4, [0, 1, 0, 1], [0, 0, 1, 1],
		lambda x, j, context: j.__setitem__(slice(None), [x[1], 1., x[0], 2.*x[1]]))
	result = ipopt.optimize(model)
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert np.array_equal(kept[0], [-2., -1.])  # constraints at the initial point
	for values in kept:
		values[:] = np.nan  # written after the callbacks returned: Uno's memory is not modified
	assert np.all(np.isfinite(result.solution_constraints))


ARRAY_LIKES = [
	pytest.param(list, id="list"),
	pytest.param(tuple, id="tuple"),
	pytest.param(np.array, id="numpy default dtypes"),  # float64 bounds, int64 indices
	pytest.param(lambda values: np.array(values)[::-1][::-1], id="numpy view"),
]


@pytest.mark.parametrize("convert", ARRAY_LIKES)
def test_setters_accept_array_likes(ipopt, convert):
	"""All array-like inputs define the same model"""
	reference = ipopt.optimize(hs015())
	result = ipopt.optimize(hs015(convert=convert))
	assert result.number_iterations == reference.number_iterations
	assert np.array_equal(result.primal_solution, reference.primal_solution)


def test_upper_triangle_hessian(ipopt):
	lower = ipopt.optimize(hs015(triangle=unopy.LOWER_TRIANGLE))
	upper = ipopt.optimize(hs015(triangle=unopy.UPPER_TRIANGLE))
	assert upper.number_iterations == lower.number_iterations
	assert np.array_equal(upper.primal_solution, lower.primal_solution)


@pytest.mark.parametrize("setter", [
	lambda model: model.set_variables_lower_bounds([0.]),
	lambda model: model.set_variables_upper_bounds(np.zeros(3)),
	lambda model: model.set_initial_primal_iterate([0., 0., 0.]),
	lambda model: model.set_constraints(1, lambda x, c, context: None, [0., 1.], [1.], 2, [0, 0], [0, 1], lambda x, j, context: None),
	lambda model: model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, [0], [0, 1], lambda x, j, context: None),
	lambda model: model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, [0, 1], np.array([0]), lambda *a: None),
], ids=["lower bounds", "upper bounds", "initial point", "constraint bounds", "Jacobian indices", "Hessian indices"])
def test_setters_reject_wrong_sizes(setter):
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	with pytest.raises(ValueError, match="Dimension mismatch"):
		setter(model)


@pytest.mark.parametrize("indices", [np.array([0., 1.]), [0., 1.], [0.5, 1.]], ids=["numpy float64", "floats", "fractions"])
def test_indices_reject_floats(indices):
	"""Indices are never silently truncated"""
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	with pytest.raises(TypeError):
		model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, [0, 0], indices, lambda x, j, context: None)
	with pytest.raises(TypeError):
		model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, indices, [0, 1], lambda *a: None)


@pytest.mark.parametrize("setter", [
	lambda model: model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, [0, 1], [0, 1], lambda x, j, context: None),
	lambda model: model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, [0, 0], [0, 2], lambda x, j, context: None),
	lambda model: model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, [0, -1], [0, 1], lambda x, j, context: None),
	lambda model: model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, [0, 2], [0, 0], lambda *a: None),
	lambda model: model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, [0, 1], [0, -1], lambda *a: None),
], ids=["Jacobian row", "Jacobian column", "negative Jacobian row", "Hessian row", "negative Hessian column"])
def test_setters_reject_out_of_range_indices(setter):
	"""The sparsity patterns (0-based) must lie within the matrices; the model is left untouched"""
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	with pytest.raises(IndexError, match="out of range"):
		setter(model)


def test_hessian_entry_outside_the_declared_triangle_is_mirrored(ipopt):
	"""The Hessian is symmetric: an entry in the other triangle is the same matrix entry"""
	reference = ipopt.optimize(hs015())
	model = hs015()
	# (0, 1) instead of (1, 0), declared as lower triangle
	model.set_lagrangian_hessian(3, unopy.LOWER_TRIANGLE, [0, 0, 1], [0, 1, 1], hs015_hessian)
	result = ipopt.optimize(model)
	assert result.number_iterations == reference.number_iterations
	assert np.array_equal(result.primal_solution, reference.primal_solution)


def test_empty_hessian_does_not_change_the_problem_type(ipopt):
	"""An empty Hessian is the zero matrix of the declared (nonlinear) problem, not an LP with a zero Hessian model"""
	model = hs015()
	model.set_lagrangian_hessian(0, unopy.LOWER_TRIANGLE, [], [], lambda *arguments: None)
	ipopt.set_option("max_iterations", 1)
	ipopt.optimize(model)
	assert ipopt.get_option("hessian_model") == "exact"


@pytest.mark.parametrize("complete", [
	lambda model: model.set_objective(unopy.MINIMIZE, lambda x, context: 0., None),
	lambda model: model.set_constraints(2, None, [1., 0.], [Inf, Inf], 4, [0, 1, 0, 1], [0, 0, 1, 1], lambda x, j, context: None),
	lambda model: model.set_constraints(2, lambda x, c, context: None, [1., 0.], [Inf, Inf], 4, [0, 1, 0, 1], [0, 0, 1, 1], None),
	lambda model: model.set_lagrangian_hessian(3, unopy.LOWER_TRIANGLE, [0, 1, 1], [0, 0, 1], None),
], ids=["objective gradient", "constraint functions", "Jacobian", "Hessian"])
def test_incomplete_models_are_rejected(ipopt, complete):
	"""A missing callback would silently be evaluated as zero functions or derivatives"""
	model = hs015()
	complete(model)
	with pytest.raises(ValueError, match="missing"):
		ipopt.optimize(model)


def test_models_are_zero_based():
	"""Python models are 0-based: there is no base indexing argument"""
	assert not hasattr(unopy, "ONE_BASED_INDEXING")
	assert not hasattr(unopy, "ZERO_BASED_INDEXING")
	with pytest.raises(TypeError):
		unopy.Model(unopy.PROBLEM_NONLINEAR, 2, 1)
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	model.set_variable_lower_bound(1, 0.)
	with pytest.raises(ValueError):
		model.set_variable_lower_bound(2, 0.)


def test_default_linear_solver_is_picked_at_the_solve(solver):
	"""linear_solver has no value until the solve (unless it is set): Uno picks it once all the options are known"""
	solver.set_preset("ipopt")
	assert solver.get_option("linear_solver") is None
	result = solver.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert solver.get_option("linear_solver") in ("MA57", "MA27", "MA86", "MUMPS", "SSIDS", "HIPO", "SMF")
	# a value set by the user is kept
	solver.set_option("linear_solver", "MUMPS")
	assert solver.get_option("linear_solver") == "MUMPS"
	solver.optimize(hs015())
	assert solver.get_option("linear_solver") == "MUMPS"


def test_negative_number_of_variables_is_rejected():
	with pytest.raises(ValueError, match="number of variables"):
		unopy.Model(unopy.PROBLEM_NONLINEAR, -1)
	with pytest.raises(ValueError, match="number of variables"):
		unopy.Model(unopy.PROBLEM_NONLINEAR, -1, [], [])


def test_zero_variables_are_rejected():
	"""as in the C API, a model has at least one variable"""
	with pytest.raises(ValueError, match="number of variables"):
		unopy.Model(unopy.PROBLEM_NONLINEAR, 0)
	with pytest.raises(ValueError, match="number of variables"):
		unopy.Model(unopy.PROBLEM_NONLINEAR, 0, [], [])


@pytest.mark.parametrize("number_constraints", [0, -1])
def test_nonpositive_number_of_constraints_is_rejected(number_constraints):
	"""as in the C API, set_constraints takes at least one constraint. The model is left untouched"""
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	model.set_objective(unopy.MINIMIZE, lambda x, context: x[0]**2 + x[1]**2, lambda x, g, context: g.__setitem__(slice(None), 2.*x))
	with pytest.raises(ValueError, match="number of constraints"):
		model.set_constraints(number_constraints, lambda x, c, context: None, [], [], 0, [], [], lambda x, j, context: None)
	with pytest.raises(ValueError):
		model.set_constraint_lower_bound(0, 0.)


@pytest.mark.parametrize("value", [np.zeros((1, 2)), [[0., 0.]], "ab", [0., None]],
	ids=["2D array", "nested list", "string", "None entry"])
def test_setters_reject_non_vectors(value):
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	with pytest.raises(TypeError):
		model.set_variables_lower_bounds(value)


def test_result_arrays_are_copies(ipopt):
	result = ipopt.optimize(hs001())
	solution = result.primal_solution.copy()
	result.primal_solution[:] = 0.
	assert np.array_equal(result.primal_solution, solution)


def test_set_constraints_resets_the_initial_dual_iterate(solver):
	"""The initial multipliers of the previous constraints do not apply to the new constraints (as in the C API)"""
	def set_constraint(model):
		model.set_constraints(1, lambda x, values, context: values.__setitem__(0, x[0]), [2.], [2.], 1, [0], [0],
			lambda x, values, context: values.__setitem__(0, 1.))

	model = unopy.Model(unopy.PROBLEM_LINEAR, 1)
	model.set_objective(unopy.MINIMIZE, lambda x, context: x[0], lambda x, gradient, context: gradient.__setitem__(0, 1.))
	model.set_initial_primal_iterate([2.])
	set_constraint(model)
	model.set_initial_dual_iterate([5.])
	# no iteration: the initial multiplier is returned
	solver.set_preset("filtersqp")
	solver.set_option("max_iterations", 0)
	assert solver.optimize(model).constraint_dual_solution[0] == 5.
	set_constraint(model)
	assert solver.optimize(model).constraint_dual_solution[0] == 0.


def test_logger_stream(ipopt):
	stream = io.StringIO()
	ipopt.set_option("logger", "INFO")
	ipopt.set_logger_stream(stream)
	ipopt.optimize(hs015())
	log = stream.getvalue()
	assert "Uno" in log and "Optimization status" in log
	assert len(log.splitlines()) > 10

	stream.truncate(0)
	ipopt.set_option("logger", "SILENT")
	ipopt.optimize(hs015())
	assert stream.getvalue() == ""


def test_logger_stream_without_flush(ipopt):
	"""An object with a write method is a valid logger stream: flush is optional"""
	class WriteOnlyStream:
		def __init__(self):
			self.text = ""

		def write(self, text):
			self.text += text

	stream = WriteOnlyStream()
	ipopt.set_option("logger", "INFO")
	ipopt.set_logger_stream(stream)
	result = ipopt.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert "Optimization status" in stream.text
	with pytest.raises(AttributeError, match="write"):
		ipopt.set_logger_stream(object())


def test_solver_with_pending_log_output_is_destroyed_at_exit(tmp_path):
	"""A solver destroyed during the finalization of the interpreter, with log output that could not be written, does not
	write it (the GIL cannot be acquired anymore)"""
	script = tmp_path / "script.py"
	script.write_text("""
import sys
import time
import unopy
from problems import hs015

class FailingStream:
	def write(self, text):
		raise OSError("closed")
	def flush(self):
		pass

solver = unopy.UnoSolver()
solver.set_option("logger", "INFO")
solver.set_logger_stream(FailingStream())
solver.set_preset("ipopt")
solver.set_option("linear_solver", "MUMPS")
solver.optimize(hs015())
""")
	tests_directory = os.path.dirname(os.path.abspath(__file__))
	environment = dict(os.environ, PYTHONPATH=os.pathsep.join([tests_directory] + sys.path))
	completed = subprocess.run([sys.executable, str(script)], env=environment, capture_output=True, timeout=60)
	assert completed.returncode == 0, completed.stderr


# each solver has its own logger stream: destroying a solver used to reset the (global) stream of the others
def test_logger_streams_are_per_solver():
	streams = [io.StringIO(), io.StringIO()]
	solvers = [unopy.UnoSolver(), unopy.UnoSolver()]
	for solver, stream in zip(solvers, streams):
		solver.set_preset("ipopt")
		solver.set_option("linear_solver", "MUMPS")
		solver.set_option("logger", "INFO")
		solver.set_logger_stream(stream)
	solvers[0].optimize(hs015())
	assert "Optimization status" in streams[0].getvalue()
	assert streams[1].getvalue() == ""
	del solvers[0]
	solvers[0].optimize(hs015())
	assert "Optimization status" in streams[1].getvalue()



# the logger stream and the callbacks of a solver cannot be replaced during its optimization (from a callback): the
# stream in use would be destroyed
def test_stream_and_callbacks_cannot_be_replaced_during_optimize():
	stream, other_stream = io.StringIO(), io.StringIO()
	solver = unopy.UnoSolver()
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	solver.set_option("logger", "INFO")
	solver.set_logger_stream(stream)
	errors = []

	def termination(*arguments):
		if not errors:
			for replace in (lambda: solver.set_logger_stream(other_stream),
					lambda: solver.set_termination_callback(lambda *arguments: False),
					lambda: solver.set_notify_acceptable_iterate_callback(lambda *arguments: None)):
				try:
					replace()
					errors.append(None)
				except RuntimeError as error:
					errors.append(str(error))
		return False

	solver.set_termination_callback(termination)
	result = solver.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert len(errors) == 3 and all(error is not None and "optimization" in error for error in errors), errors
	assert stream.getvalue().count("Optimization status") == 1
	assert other_stream.getvalue() == ""
	# after the optimization, they can be replaced
	solver.set_logger_stream(other_stream)
	solver.set_termination_callback(lambda *arguments: False)


# an exception raised by a solver callback (other than unopy.UserTermination) stops the optimization, and is raised by
# optimize, e.g. the misuse of set_logger_stream from a callback
@pytest.mark.parametrize("callback_setter", ["set_termination_callback", "set_notify_acceptable_iterate_callback"])
def test_exception_of_a_solver_callback_is_raised_by_optimize(callback_setter):
	solver = unopy.UnoSolver()
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	solver.set_option("logger", "SILENT")
	calls = []

	def callback(*arguments):
		calls.append(None)
		raise ValueError("error in the callback")

	getattr(solver, callback_setter)(callback)
	with pytest.raises(ValueError, match="error in the callback"):
		solver.optimize(hs015())
	# stopped at the first call
	assert len(calls) == 1
	# misuse of the API from a callback: the error is raised by optimize
	getattr(solver, callback_setter)(lambda *arguments: solver.set_logger_stream(io.StringIO()))
	with pytest.raises(RuntimeError, match="cannot be called during the optimization"):
		solver.optimize(hs015())
	# the solver remains usable
	getattr(solver, callback_setter)(lambda *arguments: None)
	assert solver.optimize(hs015()).optimization_status == unopy.OptimizationStatus.SUCCESS


# a value that cannot be converted to a bool (e.g. an array) used to end the optimization with ALGORITHMIC_ERROR, without
# any exception
@pytest.mark.parametrize("value", ["yes", np.array([True, False]), object()], ids=["str", "array", "object"])
def test_invalid_return_value_of_the_termination_callback_is_raised_by_optimize(value):
	solver = unopy.UnoSolver()
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	solver.set_option("logger", "SILENT")
	calls = []

	def termination(*arguments):
		calls.append(None)
		return value

	solver.set_termination_callback(termination)
	with pytest.raises((RuntimeError, TypeError, ValueError)):
		solver.optimize(hs015())
	# stopped at the first call
	assert len(calls) == 1
	# the values that can be converted to a bool remain valid
	for valid_value, status in [(None, "SUCCESS"), (False, "SUCCESS"), (np.False_, "SUCCESS"), (np.True_, "USER_TERMINATION")]:
		solver.set_termination_callback(lambda *arguments: valid_value)
		assert solver.optimize(hs015()).optimization_status == getattr(unopy.OptimizationStatus, status)


# https://github.com/cvanaret/Uno/issues/1070: a misspelled option value is rejected when it is set
@pytest.mark.parametrize("option, value", [("logger", "SOLENT"), ("hessian_model", "BFGS"), ("linear_solver", "MA97")])
def test_invalid_string_option_value(solver, option, value):
	with pytest.raises(ValueError, match=value):
		solver.set_option(option, value)


def test_solve_time_is_a_wall_clock_time(solver):
	"""The time spent sleeping (no CPU time) is part of the solve time. cpu_time is the deprecated name"""
	solver.set_preset("filtersqp")
	slept = []

	def termination(*arguments):
		if not slept:
			time.sleep(0.2)
			slept.append(None)
		return False

	solver.set_termination_callback(termination)
	result = solver.optimize(hs015())
	assert slept and 0.19 <= result.solve_time
	with pytest.warns(DeprecationWarning, match="solve_time"):
		assert result.cpu_time == result.solve_time


def test_strings_have_a_bounded_length():
	max_length = unopy.MAX_STRING_LENGTH
	solver = unopy.UnoSolver()
	solver.set_option("libhsl_path", "a" * max_length)
	with pytest.raises(ValueError, match="maximum 4095"):
		solver.set_option("libhsl_path", "a" * (max_length + 1))
	with pytest.raises(ValueError):
		solver.set_option("logger", "a" * (max_length + 1))
	# a null character would truncate the value when passed to C (e.g. dlopen)
	with pytest.raises(ValueError, match="null character"):
		solver.set_option("libhsl_path", "lib\0hsl.so")


def test_error_messages_do_not_echo_long_strings():
	solver = unopy.UnoSolver()
	huge = "a" * 1_000_000
	with pytest.raises(ValueError) as error:
		solver.set_option("logger", huge)
	assert len(str(error.value)) < 300
	with pytest.raises(KeyError) as error:
		solver.set_option(huge, "INFO")
	assert len(str(error.value)) < 300


def test_model_name_has_a_bounded_length():
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 1, [-1.], [1.])
	model.set_name("a" * unopy.MAX_STRING_LENGTH)
	with pytest.raises(ValueError, match="more than 4095"):
		model.set_name("a" * (unopy.MAX_STRING_LENGTH + 1))
	with pytest.raises(ValueError, match="null character"):
		model.set_name("a\0b")


def test_rejected_option_value_leaves_the_solver_usable(ipopt):
	with pytest.raises(ValueError):
		ipopt.set_option("logger", "SOLENT")
	result = ipopt.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS


def test_stagnation(ipopt):
	"""With tolerances that cannot be reached, Uno stagnates at the solution: no solution is certified, the optimization
	status is STAGNATION (not SUCCESS)"""
	for option, value in (("primal_tolerance", 0.), ("dual_tolerance", 0.), ("acceptable_tolerance", 0.),
			("acceptable_iteration_threshold", 0), ("max_iterations", 1000)):
		ipopt.set_option(option, value)
	result = ipopt.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.STAGNATION
	assert result.solution_status in (unopy.SolutionStatus.FEASIBLE_SMALL_STEP, unopy.SolutionStatus.INFEASIBLE_SMALL_STEP)
	assert result.number_iterations < 1000
	assert int(unopy.OptimizationStatus.STAGNATION) == unopy.STAGNATION == 7


def test_options_are_listed_with_their_python_types():
	options = unopy.options()
	names = [name for name, _ in options]
	# sorted by name, without duplicates
	assert len(names) > 0
	assert names == sorted(names)
	assert len(set(names)) == len(names)
	assert all(option_type in (int, float, bool, str) for _, option_type in options)
	option_types = dict(options)
	assert option_types["max_iterations"] is int
	assert option_types["primal_tolerance"] is float
	assert option_types["print_solution"] is bool
	assert option_types["preset"] is str
	# set_option accepts a value of the listed type (the default value of the option)
	solver = unopy.UnoSolver()
	for name, option_type in options:
		value = solver.get_option(name)
		if option_type in (int, float, bool) and value is not None:
			solver.set_option(name, option_type(value))


def test_invalid_numerical_option_values_are_rejected(solver):
	for option, value in (("primal_tolerance", float("nan")), ("LS_backtracking_ratio", 1.), ("max_iterations", -1),
			("quasi_newton_memory_size", 0)):
		with pytest.raises(ValueError, match=option):
			solver.set_option(option, value)


def test_set_option_converts_the_value_based_on_the_option_type(solver):
	# an int is a valid float
	solver.set_option("primal_tolerance", 1)
	assert solver.get_option("primal_tolerance") == 1. and type(solver.get_option("primal_tolerance")) is float
	solver.set_option("primal_tolerance", np.float32(0.5))
	assert solver.get_option("primal_tolerance") == 0.5
	solver.set_option("max_iterations", np.int64(10))
	assert solver.get_option("max_iterations") == 10
	solver.set_option("print_solution", np.bool_(True))
	assert solver.get_option("print_solution") is True
	# a bool is not a number, a float is not an int, an int is not a bool
	for option, value in (("max_iterations", True), ("primal_tolerance", False), ("max_iterations", 1.),
			("print_solution", 1), ("preset", 1), ("max_iterations", "1")):
		with pytest.raises(TypeError, match="is not of type"):
			solver.set_option(option, value)
	# an int outside the range of 32-bit integers
	for value in (2**31, -2**31 - 1, 10**30):
		with pytest.raises(ValueError, match="out of the range"):
			solver.set_option("max_iterations", value)
	solver.set_option("max_iterations", 2**31 - 1)


def test_set_option_accepts_numpy_scalars_only(solver):
	"""numpy scalars and 0-d arrays are converted based on their dtype: a float array is never truncated to an int"""
	solver.set_option("max_iterations", np.array(7))
	assert solver.get_option("max_iterations") == 7
	solver.set_option("primal_tolerance", np.array(0.25))
	assert solver.get_option("primal_tolerance") == 0.25
	for option, value in (("max_iterations", np.array(2.7)), ("max_iterations", np.float64(3.)),
			("max_iterations", np.array([3])), ("primal_tolerance", np.array([0.5])), ("print_solution", np.array([True]))):
		with pytest.raises(TypeError, match="is not of type"):
			solver.set_option(option, value)
	assert solver.get_option("max_iterations") == 7


def test_callback_cannot_resize_its_output_array(ipopt):
	"""An output array resized in place by a callback is a bug (the copy into Uno's buffer would overflow): it is raised
	by optimize"""
	model = hs015()

	def gradient(x, values, context):
		values.resize(10, refcheck=False)

	model.set_objective(unopy.MINIMIZE, lambda x, context: 100.*(x[1] - x[0]**2)**2 + (1. - x[0])**2, gradient)
	with pytest.raises(ValueError, match="resized its output array"):
		ipopt.optimize(model)


def test_get_option_returns_the_default_preset_and_user_values(solver):
	# every option can be read; its value has the type listed by unopy.options(), or is None if the option has no value
	for name, option_type in unopy.options():
		value = solver.get_option(name)
		assert value is None or type(value) is option_type, name
	# default value
	assert solver.get_option("max_iterations") == 2000
	assert solver.get_option("preset") == "auto"
	# the "auto" preset picks the ingredients only when the model is known
	assert solver.get_option("globalization_strategy") is None
	# preset value
	solver.set_preset("ipopt")
	assert solver.get_option("preset") == "ipopt"
	assert solver.get_option("globalization_strategy") == "waechter_filter_method"
	# user value (takes precedence over the preset)
	solver.set_option("globalization_strategy", "funnel_method")
	solver.set_option("max_iterations", 50)
	solver.set_option("primal_tolerance", 1e-6)
	solver.set_option("print_solution", True)
	assert solver.get_option("globalization_strategy") == "funnel_method"
	assert solver.get_option("max_iterations") == 50
	assert solver.get_option("primal_tolerance") == 1e-6
	assert solver.get_option("print_solution") is True
	# the solver is unchanged by reading an option
	assert solver.get_option("max_iterations") == 50


def test_get_option_unknown_option(solver):
	with pytest.raises(KeyError):
		solver.get_option("max_iteration")


def test_get_option_returns_the_values_picked_by_the_auto_preset(solver):
	assert solver.get_option("preset") == "auto"
	assert solver.get_option("hessian_model") is None
	# whether the optimization converges is irrelevant: it depends on the method picked by "auto" for the available
	# subproblem solvers (e.g. filtersqp with HiGHS fails on hs015)
	solver.optimize(hs015())
	# after the optimization, the values picked for the model
	assert solver.get_option("preset") == "auto"
	assert isinstance(solver.get_option("globalization_strategy"), str)
	assert isinstance(solver.get_option("hessian_model"), str)
	# the user options are still the ones used by the optimization
	assert solver.get_option("logger") == "SILENT"
	# setting an option discards the values of the optimization: the "auto" preset is undecided again
	solver.set_option("max_iterations", 100)
	assert solver.get_option("max_iterations") == 100
	assert solver.get_option("hessian_model") is None


def test_get_option_returns_the_options_overridden_by_the_solver(ipopt):
	assert ipopt.get_option("constraint_relaxation_strategy") == "feasibility_restoration"
	# hs001 is unconstrained: the solver uses no relaxation
	result = ipopt.optimize(hs001())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert ipopt.get_option("constraint_relaxation_strategy") == "no_relaxation"
	# setting a preset discards the values of the optimization
	ipopt.set_preset("ipopt")
	assert ipopt.get_option("constraint_relaxation_strategy") == "feasibility_restoration"
	# a constrained model after an unconstrained one: the override of the previous optimization does not leak
	ipopt.optimize(hs001())
	assert ipopt.get_option("constraint_relaxation_strategy") == "no_relaxation"
	result = ipopt.optimize(hs015())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert ipopt.get_option("constraint_relaxation_strategy") == "feasibility_restoration"


def test_get_option_during_the_optimization(ipopt):
	# during an optimization, the options of the previous optimization are discarded: the value set by the user, then the
	# value of the preset, then the default value
	ipopt.optimize(hs001())
	assert ipopt.get_option("constraint_relaxation_strategy") == "no_relaxation"
	values = []

	def termination(*arguments):
		values.append(ipopt.get_option("constraint_relaxation_strategy"))
		return False

	ipopt.set_termination_callback(termination)
	ipopt.optimize(hs001())
	assert values and all(value == "feasibility_restoration" for value in values)
	assert ipopt.get_option("constraint_relaxation_strategy") == "no_relaxation"


def test_get_option_after_options_set_during_the_optimization(ipopt):
	# options set during the optimization (here from a callback) do not correspond to the optimization: after the
	# optimization, the value set by the user, then the value of the preset, then the default value
	def termination(*arguments):
		ipopt.set_option("max_iterations", 7)
		return False

	ipopt.set_termination_callback(termination)
	result = ipopt.optimize(hs001())
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert ipopt.get_option("max_iterations") == 7
	# not the option overridden by the solver
	assert ipopt.get_option("constraint_relaxation_strategy") == "feasibility_restoration"
	# the next optimization without option modification: its options are reported
	ipopt.set_termination_callback(lambda *arguments: False)
	ipopt.optimize(hs001())
	assert ipopt.get_option("constraint_relaxation_strategy") == "no_relaxation"


# indices that do not fit in uno_int must not be narrowed (wrapped) before the range checks: 2**32 would become 0, a
# valid index
LARGE_INDICES = [
	pytest.param(lambda: np.array([2**32], dtype=np.int64), id="int64-2**32"),
	pytest.param(lambda: np.array([2**32], dtype=np.uint64), id="uint64-2**32"),
	pytest.param(lambda: np.array([-2**32], dtype=np.int64), id="int64--2**32"),
	pytest.param(lambda: np.array([2**63 - 1], dtype=np.int64), id="int64-max"),
	pytest.param(lambda: np.array([2**33, 2**33], dtype=np.int64)[::2], id="int64-noncontiguous"),
]


@pytest.mark.parametrize("make_indices", LARGE_INDICES)
def test_large_numpy_jacobian_indices_are_rejected(make_indices):
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 1)
	with pytest.raises((IndexError, TypeError, ValueError, OverflowError)):
		model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 1, make_indices(), np.array([0]), lambda x, j, context: None)
	with pytest.raises((IndexError, TypeError, ValueError, OverflowError)):
		model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 1, np.array([0]), make_indices(), lambda x, j, context: None)


@pytest.mark.parametrize("make_indices", LARGE_INDICES)
def test_large_numpy_hessian_indices_are_rejected(make_indices):
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 1)
	with pytest.raises((IndexError, TypeError, ValueError, OverflowError)):
		model.set_lagrangian_hessian(1, unopy.LOWER_TRIANGLE, make_indices(), np.array([0]), lambda x, rho, y, h, context: None)


@pytest.mark.parametrize("dtype", [np.int32, np.int64, np.uint32, np.uint64])
def test_numpy_indices_that_fit_are_accepted(dtype):
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2)
	model.set_constraints(1, lambda x, c, context: None, [0.], [1.], 2, np.array([0, 0], dtype=dtype),
		np.array([0, 1], dtype=dtype), lambda x, j, context: None)
	model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, np.array([0, 1], dtype=dtype),
		np.array([0, 1], dtype=dtype), lambda x, rho, y, h, context: None)
	# empty arrays
	model.set_lagrangian_hessian(0, unopy.LOWER_TRIANGLE, np.array([], dtype=dtype), np.array([], dtype=dtype),
		lambda x, rho, y, h, context: None)
