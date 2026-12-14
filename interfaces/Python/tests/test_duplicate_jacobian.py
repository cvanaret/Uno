# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# A Jacobian in coordinate format may contain duplicate entries: their values are summed. Each solve runs in a separate
# process with a timeout: a subproblem solver that receives duplicate entries may crash or hang the process

import subprocess
import sys
import textwrap

import pytest

SCRIPT = textwrap.dedent("""
	import numpy as np
	import unopy

	rows, columns, values, qp_solver = {rows!r}, {columns!r}, {values!r}, {qp_solver!r}

	def objective(x, _context):
		return (x[0] - 1.)**2 + (x[1] - 1.)**2

	def gradient(x, _context, g):
		g[:] = [2.*(x[0] - 1.), 2.*(x[1] - 1.)]

	def constraints(x, _context, c):
		c[0] = x[0] + x[1]

	def jacobian(x, _context, j):
		j[:] = values

	def hessian(x, _context, rho, y, h):
		h[:] = [2.*rho, 2.*rho]

	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2, [-4., -4.], [4., 4.])
	model.set_objective(unopy.MINIMIZE, objective, gradient)
	model.set_constraints(1, constraints, [-2.], [0.5], len(rows), rows, columns, jacobian)
	model.set_lagrangian_hessian(2, unopy.LOWER_TRIANGLE, [0, 1], [0, 1], hessian)
	model.set_initial_primal_iterate([0., 0.])
	solver = unopy.UnoSolver()
	solver.set_option("logger", "SILENT")
	solver.set_preset("filtersqp")
	solver.set_option("QP_solver", qp_solver)
	result = solver.optimize(model)
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS, result.optimization_status
	assert np.allclose(result.primal_solution, [0.25, 0.25], atol=1e-6), result.primal_solution
	assert np.allclose(result.solution_constraints, [0.5], atol=1e-6), result.solution_constraints
""")

# (rows, columns, values): a single constraint x0 + x1 whose Jacobian entries are split
LAYOUTS = [
	pytest.param([0, 0], [0, 1], [1., 1.], id="unique"),
	pytest.param([0, 0, 0], [0, 0, 1], [0.5, 0.5, 1.], id="adjacent"),
	pytest.param([0, 0, 0], [0, 1, 0], [0.5, 1., 0.5], id="separated"),
	pytest.param([0, 0, 0, 0], [1, 0, 1, 0], [3., 2., -2., -1.], id="partially-cancelling"),
]


@pytest.mark.parametrize("qp_solver", ["BQPD", "HIGHS"])
@pytest.mark.parametrize("rows, columns, values", LAYOUTS)
def test_duplicate_jacobian_entries_are_summed(rows, columns, values, qp_solver):
	script = SCRIPT.format(rows=rows, columns=columns, values=values, qp_solver=qp_solver)
	completed = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=60)
	assert completed.returncode == 0, completed.stderr[-2000:]
