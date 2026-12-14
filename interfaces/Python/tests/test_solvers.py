# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# end-to-end solves with the presets and subproblem solvers shipped in the wheels

import numpy as np
import pytest
import unopy
from problems import CallLog, hs001, hs015, record_solver_callbacks

SUCCESS = unopy.OptimizationStatus.SUCCESS
FEASIBLE_KKT_POINT = unopy.SolutionStatus.FEASIBLE_KKT_POINT

# (preset, subproblem solver option, subproblem solver, Hessian representation in the model,
#  expected method description, Hessian callback expected to be called)
HS015_METHODS = [
	pytest.param("filtersqp", "QP_solver", "BQPD", None, "L-BFGS Hessian", None, id="filtersqp-BQPD-LBFGS"),
	pytest.param("filtersqp", "QP_solver", "BQPD", "matrix", "exact Hessian", "hessian", id="filtersqp-BQPD-matrix"),
	pytest.param("filtersqp", "QP_solver", "BQPD", "operator", "exact Hessian", "hessian_operator",
		id="filtersqp-BQPD-operator"),
	pytest.param("ipopt", "linear_solver", "MUMPS", "matrix", "interior-point", "hessian", id="ipopt-MUMPS"),
	pytest.param("ipopt", "linear_solver", "HIPO", "matrix", "interior-point", "hessian", id="ipopt-HIPO"),
	# a Hessian operator only cannot be used by the direct linear solver: Uno falls back to L-BFGS
	pytest.param("ipopt", "linear_solver", "MUMPS", "operator", "L-BFGS Hessian", None, id="ipopt-MUMPS-operator"),
	pytest.param("filterslp", "LP_solver", "HIGHS", "matrix", "zero Hessian", None, id="filterslp-HiGHS"),
]


@pytest.mark.parametrize("preset, option, subproblem_solver, hessian, method, hessian_callback", HS015_METHODS)
def test_hs015(solver, preset, option, subproblem_solver, hessian, method, hessian_callback):
	log = CallLog()
	solver.set_preset(preset)
	solver.set_option(option, subproblem_solver)
	result = solver.optimize(hs015(hessian, log))
	assert method in solver.get_method_description()
	assert result.optimization_status == SUCCESS
	assert result.solution_status == FEASIBLE_KKT_POINT
	assert result.solution_objective == pytest.approx(306.5, abs=1e-4)
	assert np.allclose(result.primal_solution, [0.5, 2.], atol=1e-4)
	# the Hessian is evaluated through the expected representation only
	for callback in ("hessian", "hessian_operator"):
		assert (log.counts[callback] > 0) == (callback == hessian_callback), callback


def test_solver_reuse(solver):
	"""A solver reused across models and presets gives the same results as a fresh solver"""
	solver.set_preset("filtersqp")
	solver.set_option("QP_solver", "BQPD")
	solver.optimize(hs015(hessian=None))
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	reused = solver.optimize(hs015())

	fresh_solver = unopy.UnoSolver()
	fresh_solver.set_option("logger", "SILENT")
	fresh_solver.set_preset("ipopt")
	fresh_solver.set_option("linear_solver", "MUMPS")
	fresh = fresh_solver.optimize(hs015())
	assert reused.number_iterations == fresh.number_iterations
	assert np.array_equal(reused.primal_solution, fresh.primal_solution)


@pytest.mark.parametrize("preset, option, subproblem_solver", [
	("ipopt", "linear_solver", "MUMPS"), ("filtersqp", "QP_solver", "BQPD")])
def test_hs001_without_constraints(solver, preset, option, subproblem_solver):
	"""Without general constraints, the Hessian and the solver callbacks receive empty constraint multipliers"""
	log = CallLog()
	record_solver_callbacks(solver, log)
	solver.set_preset(preset)
	solver.set_option(option, subproblem_solver)
	result = solver.optimize(hs001(log))
	assert result.optimization_status == SUCCESS
	assert result.solution_status == FEASIBLE_KKT_POINT
	assert abs(result.solution_objective) <= 1e-6
	assert np.allclose(result.primal_solution, [1., 1.], atol=1e-4)
	assert len(result.constraint_dual_solution) == 0
	assert log.counts["hessian"] > 0 and log.counts["notify"] > 0
	assert log.multiplier_sizes and all(size == 0 for size in log.multiplier_sizes)


PRESETS = ["filtersqp", "ipopt", "auto"]


@pytest.mark.parametrize("preset", PRESETS)
def test_preset_as_option(preset):
	"""Setting the preset with set_option("preset", ...) selects the same method and solution as set_preset"""
	results = {}
	descriptions = {}
	for setter in ("set_option", "set_preset"):
		solver = unopy.UnoSolver()
		solver.set_option("logger", "SILENT")
		if setter == "set_option":
			solver.set_option("preset", preset)
		else:
			solver.set_preset(preset)
		results[setter] = solver.optimize(hs015())
		descriptions[setter] = solver.get_method_description()
	assert descriptions["set_option"] == descriptions["set_preset"]
	assert results["set_option"].optimization_status == results["set_preset"].optimization_status
	assert results["set_option"].number_iterations == results["set_preset"].number_iterations
	assert np.array_equal(results["set_option"].primal_solution, results["set_preset"].primal_solution)


def test_preset_option_overrides_previous_preset(solver):
	"""A preset set with set_option replaces a preset previously set with set_preset"""
	solver.set_preset("filtersqp")
	solver.set_option("preset", "ipopt")
	solver.optimize(hs015())
	assert "interior-point" in solver.get_method_description()


@pytest.mark.parametrize("setter", ["set_option", "set_preset"])
def test_unknown_preset_raises(solver, setter):
	"""An unknown preset name is rejected when it is set, whether through set_option or set_preset"""
	with pytest.raises(RuntimeError, match="Unknown preset"):
		if setter == "set_option":
			solver.set_option("preset", "not_a_preset")
		else:
			solver.set_preset("not_a_preset")


def _scaled_equality_model():
	"""min x^2 s.t. c(x) = x = 1, from x = 2"""
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 1)
	model.set_objective(unopy.MINIMIZE, lambda x, _context: x[0]**2, lambda x, _context, g: g.__setitem__(0, 2.*x[0]))
	model.set_constraints(1, lambda x, _context, c: c.__setitem__(0, x[0]), [1.], [1.], 1, [0], [0],
		lambda x, _context, j: j.__setitem__(0, 1.))
	model.set_initial_primal_iterate([2.])
	return model


@pytest.mark.parametrize("lower_bound", [1e-8, 0.5, 1.])
def test_function_scaling_returns_original_values(solver, lower_bound):
	"""The returned objective and constraints are those of the original model at the returned point."""
	solver.set_preset("filtersqp")
	solver.set_option("hessian_model", "identity")
	solver.set_option("use_function_scaling", True)
	solver.set_option("function_scaling_threshold", 1e-3)
	solver.set_option("function_scaling_lower_bound", lower_bound)
	result = solver.optimize(_scaled_equality_model())
	assert result.optimization_status == SUCCESS
	assert result.primal_solution == pytest.approx([1.], abs=1e-6)
	assert result.solution_constraints == pytest.approx([result.primal_solution[0]], abs=1e-12)
	assert result.solution_objective == pytest.approx(result.primal_solution[0]**2, abs=1e-12)


@pytest.mark.parametrize("option, value", [("function_scaling_lower_bound", 2.), ("function_scaling_lower_bound", 0.),
	("function_scaling_threshold", 0.)])
def test_invalid_function_scaling_parameters_are_rejected(solver, option, value):
	with pytest.raises(ValueError, match=option):
		solver.set_option(option, value)


def _equality_model(sense, sign_convention, initial_dual=None):
	"""optimize x s.t. x = 2, from x = 2"""
	model = unopy.Model(unopy.PROBLEM_LINEAR, 1)
	model.set_objective(sense, lambda x, _context: x[0], lambda x, _context, g: g.__setitem__(0, 1.))
	model.set_constraints(1, lambda x, _context, c: c.__setitem__(0, x[0]), [2.], [2.], 1, [0], [0],
		lambda x, _context, j: j.__setitem__(0, 1.))
	model.set_lagrangian_sign_convention(sign_convention)
	model.set_initial_primal_iterate([2.])
	if initial_dual is not None:
		model.set_initial_dual_iterate([initial_dual])
	return model


@pytest.mark.parametrize("sense", [unopy.MINIMIZE, unopy.MAXIMIZE])
@pytest.mark.parametrize("sign_convention", [unopy.MULTIPLIER_NEGATIVE, unopy.MULTIPLIER_POSITIVE])
def test_initial_dual_follows_the_result_conventions(sense, sign_convention):
	"""A multiplier of a result passed back as initial multiplier is unchanged."""
	def solve(model, max_iterations):
		solver = unopy.UnoSolver()
		solver.set_option("logger", "SILENT")
		solver.set_preset("filtersqp")
		solver.set_option("max_iterations", max_iterations)
		return solver.optimize(model)

	assert solve(_equality_model(sense, sign_convention, 2.), 0).constraint_dual_solution[0] == 2.
	multiplier = solve(_equality_model(sense, sign_convention), 1000).constraint_dual_solution[0]
	assert multiplier != 0.
	assert solve(_equality_model(sense, sign_convention, multiplier), 0).constraint_dual_solution[0] == multiplier


def _model_without_hessian():
	"""min (x - 1)^2 s.t. -2 <= x <= 0.5 (general constraint), -4 <= x <= 4, from x = 0, without Hessian"""
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 1, [-4.], [4.])
	model.set_objective(unopy.MINIMIZE, lambda x, _context: (x[0] - 1.)**2, lambda x, _context, g: g.__setitem__(0, 2.*(x[0] - 1.)))
	model.set_constraints(1, lambda x, _context, c: c.__setitem__(0, x[0]), [-2.], [0.5], 1, [0], [0],
		lambda x, _context, j: j.__setitem__(0, 1.))
	model.set_initial_primal_iterate([0.])
	return model


def test_automatic_hessian_fallback_uses_a_compatible_qp_solver(solver):
	"""Without Hessian, Uno falls back to L-BFGS, which HiGHS cannot use (no explicit matrix): the QP solver of the
	automatic fallback is a compatible one"""
	solver.set_preset("filtersqp")
	solver.set_option("QP_solver", "HIGHS")
	result = solver.optimize(_model_without_hessian())
	assert result.optimization_status == SUCCESS
	assert result.primal_solution == pytest.approx([0.5], abs=1e-6)
	assert solver.get_option("hessian_model") == "LBFGS"
	assert solver.get_option("QP_solver") == "BQPD"


def test_explicit_incompatible_hessian_model_and_qp_solver_are_diagnosed(solver, capfd):
	"""An explicit L-BFGS Hessian with HiGHS is diagnosed before the first iteration, with the required derivative"""
	solver.set_option("logger", "DISCRETE")
	solver.set_preset("filtersqp")
	solver.set_option("QP_solver", "HIGHS")
	solver.set_option("hessian_model", "LBFGS")
	result = solver.optimize(_model_without_hessian())
	assert result.optimization_status == unopy.OptimizationStatus.ALGORITHMIC_ERROR
	assert result.number_iterations == 0
	assert "requires an explicit Hessian matrix" in capfd.readouterr().out


def _counting_model(with_fixed_variable, counts):
	"""min (z - 1)^2 / 8 from z = 0; optionally with an unused variable fixed to 3 (eliminated by the preprocessing)"""
	n = 2 if with_fixed_variable else 1
	z = n - 1

	def objective(x, _context):
		counts["objective"] += 1
		return (x[z] - 1.)**2 / 8.

	def gradient(x, _context, g):
		counts["gradient"] += 1
		g[:] = 0.
		g[z] = (x[z] - 1.) / 4.

	lower_bounds = [3., -4.] if with_fixed_variable else [-4.]
	upper_bounds = [3., 2.] if with_fixed_variable else [2.]
	model = unopy.Model(unopy.PROBLEM_NONLINEAR, n, lower_bounds, upper_bounds)
	model.set_objective(unopy.MINIMIZE, objective, gradient)
	model.set_initial_primal_iterate([3., 0.] if with_fixed_variable else [0.])
	return model


def _count_evaluations(with_fixed_variable, callbacks):
	counts = {"objective": 0, "gradient": 0}
	solver = unopy.UnoSolver()
	solver.set_option("logger", "SILENT")
	solver.set_preset("filtersqp")
	solver.set_option("hessian_model", "identity")
	solver.set_option("max_iterations", 8)
	if "notify" in callbacks:
		solver.set_notify_acceptable_iterate_callback(lambda *arguments: None)
	if "termination" in callbacks:
		solver.set_termination_callback(lambda *arguments: False)
	result = solver.optimize(_counting_model(with_fixed_variable, counts))
	return result, counts


@pytest.mark.parametrize("callbacks", [(), ("notify",), ("termination",), ("notify", "termination")])
def test_fixed_variable_and_callbacks_cost_no_extra_evaluations(callbacks):
	"""The callbacks of the iterations (or their absence) cost no extra evaluation of the user functions, also with a
	fixed variable, whose bound multipliers are recovered from the gradient"""
	free_result, free_counts = _count_evaluations(False, callbacks)
	fixed_result, fixed_counts = _count_evaluations(True, callbacks)
	assert fixed_result.primal_solution[1] == pytest.approx(free_result.primal_solution[0])
	assert fixed_result.number_iterations == free_result.number_iterations
	assert fixed_counts["objective"] == free_counts["objective"]
	# the final recovery of the multipliers of the fixed variable may evaluate the gradient once
	assert fixed_counts["gradient"] <= free_counts["gradient"] + 1, (free_counts, fixed_counts)
