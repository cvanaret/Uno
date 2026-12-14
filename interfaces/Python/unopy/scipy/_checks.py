# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.
"""The checks of the results of the user functions."""

from __future__ import annotations

import numpy as np


def _check_size(values: np.ndarray, expected_size: int, name: str) -> np.ndarray:
    """Check the size of a flattened result before it is assigned to a slice.

    NumPy would broadcast a one-element result to the whole slice.

    Args:
        values: The flattened result.
        expected_size: The expected number of components.
        name: The name of the result, for the error message.

    Returns:
        The result.

    Raises:
        ValueError: If the size of the result differs from the expected one.
    """
    if values.size != expected_size:
        msg = f"The {name} has {values.size} components instead of {expected_size}."
        raise ValueError(msg)
    return values
