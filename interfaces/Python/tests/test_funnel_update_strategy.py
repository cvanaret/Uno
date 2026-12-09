# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# funnel_update_strategy is a string option: "standard" (default), "relaxed" (funnelsqp preset) or "margin"

import pytest
import unopy


def test_funnel_update_strategy_is_a_string_option():
	assert dict(unopy.options())["funnel_update_strategy"] is str
	solver = unopy.UnoSolver()
	assert solver.get_option("funnel_update_strategy") == "standard"
	solver.set_preset("funnelsqp")
	assert solver.get_option("funnel_update_strategy") == "relaxed"
	for strategy in ("standard", "relaxed", "margin"):
		solver.set_option("funnel_update_strategy", strategy)
		assert solver.get_option("funnel_update_strategy") == strategy


def test_former_integer_values_are_rejected():
	solver = unopy.UnoSolver()
	with pytest.raises(TypeError):
		solver.set_option("funnel_update_strategy", 1)
	with pytest.raises(ValueError):
		solver.set_option("funnel_update_strategy", "1")
	assert solver.get_option("funnel_update_strategy") == "standard"
