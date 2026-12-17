# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# options renamed in Uno 3.0: the old names are rejected with a message that gives the new name

import pytest
import unopy

RENAMED_OPTIONS = [
	("gamma_alpha", "LS_min_step_length_safety_factor", 0.05),
	("least_square_multiplier_max_norm", "least_squares_multipliers_max_norm", 1e3),
	("primal_regularization_lb", "primal_regularization_lower_bound", 1e-20),
	("threshold_unsuccessful_attempts", "primal_regularization_fast_increase_trigger", 8),
]


@pytest.mark.parametrize("old_name, new_name, default_value", RENAMED_OPTIONS)
def test_renamed_option(old_name, new_name, default_value):
	solver = unopy.UnoSolver()
	assert solver.get_option(new_name) == default_value
	option_names = [name for name, _ in unopy.options()]
	assert new_name in option_names
	assert old_name not in option_names
	with pytest.raises(KeyError, match=f"renamed to {new_name}"):
		solver.set_option(old_name, default_value)
	with pytest.raises(KeyError, match=f"renamed to {new_name}"):
		solver.get_option(old_name)
