# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# the optimization works on a copy of the model: the model may be modified during its optimization (e.g. from a
# callback), which only affects the next optimizations

import pytest
import unopy
from problems import hs015

Inf = float("inf")
SUCCESS = unopy.OptimizationStatus.SUCCESS
NUMBER_CONSTRAINTS = 50


def make_solver():
	solver = unopy.UnoSolver()
	solver.set_option("logger", "SILENT")
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	return solver


def grow(model):
	"""Replaces the 2 constraints of hs015 with 50 (free) constraints and 100 Jacobian nonzeros"""
	def constraints(x, constraint_values, context):
		constraint_values[:] = 0.
		constraint_values[0] = x[0]*x[1]
		constraint_values[1] = x[0] + x[1]**2

	def jacobian(x, jacobian_values, context):
		jacobian_values[:] = 0.
		jacobian_values[:4] = [x[1], 1., x[0], 2.*x[1]]

	rows = [0, 1, 0, 1] + [k for k in range(2, NUMBER_CONSTRAINTS)] + [k for k in range(2, NUMBER_CONSTRAINTS)] + [0, 1]
	columns = [0, 0, 1, 1] + [0]*(NUMBER_CONSTRAINTS - 2) + [1]*(NUMBER_CONSTRAINTS - 2) + [0, 1]
	model.set_constraints(NUMBER_CONSTRAINTS, constraints, [-Inf]*NUMBER_CONSTRAINTS, [Inf]*NUMBER_CONSTRAINTS,
		len(rows), rows, columns, jacobian)


@pytest.mark.parametrize("callback", ["objective", "notify"])
def test_model_modified_during_its_optimization(callback):
	"""A callback replaces the constraints of the model being optimized (more constraints and Jacobian nonzeros): the
	optimization in progress is not affected, and the next one solves the modified model"""
	model = hs015()
	solver = make_solver()
	state = {"grown": False}

	def grow_once():
		if not state["grown"]:
			state["grown"] = True
			grow(model)

	if callback == "objective":
		def objective(x, context):
			grow_once()
			return 100.*(x[1] - x[0]**2)**2 + (1. - x[0])**2

		def objective_gradient(x, gradient, context):
			gradient[:] = [400.*x[0]**3 - 400.*x[0]*x[1] + 2.*x[0] - 2., 200.*(x[1] - x[0]**2)]

		model.set_objective(unopy.MINIMIZE, objective, objective_gradient)
	else:
		solver.set_notify_acceptable_iterate_callback(lambda *arguments: grow_once())

	result = solver.optimize(model)
	assert state["grown"]
	assert result.optimization_status == SUCCESS
	assert len(result.solution_constraints) == 2
	assert result.primal_solution == pytest.approx([0.5, 2.], abs=1e-6)

	# the next optimization solves the model with 50 constraints
	result = make_solver().optimize(model)
	assert len(result.solution_constraints) == NUMBER_CONSTRAINTS
	assert len(result.constraint_dual_solution) == NUMBER_CONSTRAINTS
