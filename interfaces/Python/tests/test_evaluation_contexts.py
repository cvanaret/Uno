# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# evaluation contexts: every evaluation callback receives the context of the evaluated point as its last argument. The
# callbacks attach a workspace to it, in which they keep the quantities computed at its point: Uno evaluates the
# current and trial iterates in different contexts

import numpy as np
import pytest
import unopy

Inf = float("inf")


class Workspace:
	"""The workspace of a context: the last point evaluated in the context"""
	def __init__(self):
		self.last_point = None


class ContextLog:
	"""Records the contexts and their workspaces. Uno handles exceptions raised in the callbacks as evaluation errors:
	record, then assert after the solve"""
	def __init__(self):
		self.context_types = set()
		self.workspaces = []
		self.hessian_evaluations = 0
		self.hessian_evaluations_at_last_point = 0

	def record(self, x, context, is_hessian=False):
		self.context_types.add(type(context))
		if context.workspace is None:
			context.workspace = Workspace()
			self.workspaces.append(context.workspace)
		point = np.array(x)
		if is_hessian:
			self.hessian_evaluations += 1
			if context.workspace.last_point is not None and np.array_equal(context.workspace.last_point, point):
				self.hessian_evaluations_at_last_point += 1
		context.workspace.last_point = point


def logged_hs015(log):
	def objective(x, context):
		log.record(x, context)
		return 100.*(x[1] - x[0]**2)**2 + (1. - x[0])**2

	def objective_gradient(x, gradient, context):
		log.record(x, context)
		gradient[:] = [400.*x[0]**3 - 400.*x[0]*x[1] + 2.*x[0] - 2., 200.*(x[1] - x[0]**2)]

	def constraints(x, constraint_values, context):
		log.record(x, context)
		constraint_values[:] = [x[0]*x[1], x[0] + x[1]**2]

	def jacobian(x, jacobian_values, context):
		log.record(x, context)
		jacobian_values[:] = [x[1], 1., x[0], 2.*x[1]]

	def lagrangian_hessian(x, objective_multiplier, multipliers, hessian_values, context):
		log.record(x, context, is_hessian=True)
		hessian_values[:] = [objective_multiplier*(1200.*x[0]**2 - 400.*x[1] + 2.), -400.*objective_multiplier*x[0] - multipliers[0],
			200.*objective_multiplier - 2.*multipliers[1]]

	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2, [-Inf, -Inf], [0.5, Inf])
	model.set_objective(unopy.MINIMIZE, objective, objective_gradient)
	model.set_constraints(2, constraints, [1., 0.], [Inf, Inf], 4, [0, 1, 0, 1], [0, 0, 1, 1], jacobian)
	model.set_lagrangian_hessian(3, unopy.LOWER_TRIANGLE, [0, 1, 1], [0, 0, 1], lagrangian_hessian)
	model.set_initial_primal_iterate([-2., 1.])
	return model


def test_evaluation_context_is_not_constructible():
	with pytest.raises(TypeError):
		unopy.EvaluationContext()


def test_current_and_trial_points_have_their_own_contexts(solver):
	solver.set_preset("ipopt")
	log = ContextLog()
	result = solver.optimize(logged_hs015(log))
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert log.context_types == {unopy.EvaluationContext}
	# at least the contexts of the current and the trial iterates
	assert len(log.workspaces) >= 2


def test_hessian_is_evaluated_in_the_context_of_its_point(solver):
	"""On this problem with the ipopt preset, the Hessian is evaluated at the current iterate in the context in which it
	was evaluated: the point of the previous evaluation in the context is the same, even when trial iterates were
	evaluated in between (in another context). This is the expected behavior here, not a guarantee of the API: the
	callbacks must still check x"""
	solver.set_preset("ipopt")
	log = ContextLog()
	result = solver.optimize(logged_hs015(log))
	assert result.optimization_status == unopy.OptimizationStatus.SUCCESS
	assert 0 < log.hessian_evaluations
	assert log.hessian_evaluations_at_last_point == log.hessian_evaluations


def test_each_solve_has_its_own_contexts(solver):
	solver.set_preset("ipopt")
	log = ContextLog()
	model = logged_hs015(log)
	solver.optimize(model)
	number_workspaces_first_solve = len(log.workspaces)
	solver.optimize(model)
	assert number_workspaces_first_solve < len(log.workspaces)


def test_context_kept_after_optimize_raises(solver):
	"""A context kept by a callback remains a valid Python object after optimize returns, but Uno has destroyed it:
	accessing its workspace raises a RuntimeError (instead of reading freed memory)"""
	solver.set_preset("ipopt")
	kept = []

	def objective(x, context):
		kept.append(context)
		if context.workspace is None:
			context.workspace = [0.] * 1000
		return (x[0] - 1.)**2 + (x[1] - 2.)**2

	def gradient(x, g, _context):
		g[:] = [2.*(x[0] - 1.), 2.*(x[1] - 2.)]

	model = unopy.Model(unopy.PROBLEM_NONLINEAR, 2, [-Inf, -Inf], [Inf, Inf])
	model.set_objective(unopy.MINIMIZE, objective, gradient)
	model.set_initial_primal_iterate([0., 0.])
	solver.optimize(model)
	assert kept
	# the same Python object for all the evaluations in a context
	assert len({id(context) for context in kept}) < len(kept)
	junk = [bytearray(64) for _ in range(10000)]
	for context in set(kept):
		with pytest.raises(RuntimeError, match="destroyed"):
			context.workspace
		with pytest.raises(RuntimeError, match="destroyed"):
			context.workspace = None
	del junk
