# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# invalid bounds and initial points are rejected by optimize (ValueError): a model with a variable lower bound greater
# than its upper bound was "solved" successfully, at a point that violates the bound

import math
import pytest
import unopy
from problems import hs015

Inf = float("inf")
NaN = float("nan")


def make_solver():
	solver = unopy.UnoSolver()
	solver.set_option("logger", "SILENT")
	solver.set_preset("ipopt")
	solver.set_option("linear_solver", "MUMPS")
	return solver


INVALID_MODIFICATIONS = [
	pytest.param(lambda model: model.set_variable_lower_bound(0, 2.), "lower bound", id="crossed-variable-bounds"),
	pytest.param(lambda model: model.set_variable_lower_bound(1, NaN), "NaN", id="nan-variable-lower-bound"),
	pytest.param(lambda model: model.set_variable_upper_bound(1, NaN), "NaN", id="nan-variable-upper-bound"),
	pytest.param(lambda model: model.set_variable_lower_bound(1, Inf), "+inf", id="variable-lower-bound-plus-inf"),
	pytest.param(lambda model: model.set_variable_lower_bound(1, unopy.INFINITY), "+inf", id="variable-lower-bound-uno-infinity"),
	pytest.param(lambda model: model.set_variable_upper_bound(1, -Inf), "-inf", id="variable-upper-bound-minus-inf"),
	pytest.param(lambda model: model.set_constraint_upper_bound(0, 0.), "lower bound", id="crossed-constraint-bounds"),
	pytest.param(lambda model: model.set_constraint_lower_bound(1, NaN), "NaN", id="nan-constraint-bound"),
	pytest.param(lambda model: model.set_constraint_upper_bound(1, -Inf), "-inf", id="constraint-upper-bound-minus-inf"),
	pytest.param(lambda model: model.set_initial_primal_iterate([NaN, 1.]), "initial primal point", id="nan-initial-primal"),
	pytest.param(lambda model: model.set_initial_primal_iterate([-2., Inf]), "initial primal point", id="inf-initial-primal"),
	pytest.param(lambda model: model.set_initial_dual_iterate([0., NaN]), "initial dual point", id="nan-initial-dual"),
]


@pytest.mark.parametrize("modify, message", INVALID_MODIFICATIONS)
def test_invalid_model_is_rejected(modify, message):
	model = hs015()
	modify(model)
	with pytest.raises(ValueError, match=message.replace("+", r"\+")):
		make_solver().optimize(model)


def test_equal_and_infinite_bounds_are_valid():
	model = hs015()
	model.set_variable_lower_bound(0, 0.5)  # fixed variable (upper bound 0.5)
	model.set_constraint_lower_bound(1, 10.)
	model.set_constraint_upper_bound(1, 10.)  # equality constraint
	model.set_variable_lower_bound(1, -unopy.INFINITY)
	model.set_variable_upper_bound(1, unopy.INFINITY)
	result = make_solver().optimize(model)
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert result.primal_solution[0] == pytest.approx(0.5)
	assert not math.isnan(result.solution_objective)
