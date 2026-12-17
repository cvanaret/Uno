# Presets

Uno implements **presets**, that is combinations of ingredients and hyperparameters that mimic existing solvers. Uno currently supports:

* `filtersqp` mimics filterSQP (trust-region feasibility restoration filter SQP method with exact Hessian);
* `ipopt` mimics IPOPT (line-search feasibility restoration filter barrier method with exact Hessian and primal-dual inertia correction).

The values listed below are taken from `uno/options/Presets.cpp`.

The **default preset** `auto` decides between `filtersqp` and `ipopt`, depending on the properties of the problem. The following (simple) oracle is currently used:

- if $2000 \le n + m$ or $50000 \le nnz(\nabla c) + nnz(\nabla^2 \mathcal{L})$, pick the `ipopt` preset
- otherwise, pick the `filtersqp` preset

The preset must be supported by the available subproblem solvers: without a QP solver, `ipopt` is picked, and without a linear solver, `filtersqp` is picked. A linear solver is available if `linear_solver` is set, or if Uno can pick a default one with the user options: with HSL runtime loading, the library of `libhsl_path` is loaded first (a `libhsl_path` that cannot be loaded is an error).

## `filtersqp` preset

| Option                                                 | Type   | Value                     |
|:-------------------------------------------------------|:-------|:--------------------------|
| `constraint_relaxation_strategy`                       | string | `feasibility_restoration` |
| `inequality_handling_method`                           | string | `inequality_constrained`  |
| `hessian_model`                                        | string | `exact`                   |
| `inertia_correction_strategy`                          | string | `none`                    |
| `globalization_mechanism`                              | string | `TR`                      |
| `globalization_strategy`                               | string | `fletcher_filter_method`  |
| `progress_norm`                                        | string | `L1`                      |
| `residual_norm`                                        | string | `L2`                      |
| `TR_radius`                                            | double | 10                        |
| `l1_constraint_violation_coefficient`                  | double | 1                         |
| `use_proximal_term`                                    | bool   | false                     |
| `filter_margin_uses_entry_infeasibility`               | bool   | false                     |
| `primal_tolerance`                                     | double | 1e-6                      |
| `dual_tolerance`                                       | double | 1e-6                      |
| `switch_to_optimality_requires_linearized_feasibility` | bool   | true                      |
| `protect_actual_reduction_against_roundoff`            | bool   | true                      |
| `TR_second_order_corrections`                          | bool   | true                      |

If not provided, the QP solver is chosen automatically from the available QP solvers (if any).

## `ipopt` preset

| Option                                                 | Type   | Value                     |
|:-------------------------------------------------------|:-------|:--------------------------|
| `constraint_relaxation_strategy`                       | string | `feasibility_restoration` |
| `inequality_handling_method`                           | string | `interior_point`          |
| `barrier_function`                                     | string | `log`                     |
| `hessian_model`                                        | string | `exact`                   |
| `inertia_correction_strategy`                          | string | `primal_dual`             |
| `globalization_mechanism`                              | string | `LS`                      |
| `globalization_strategy`                               | string | `waechter_filter_method`  |
| `use_function_scaling`                                 | bool   | true                      |
| `filter_beta`                                          | double | 0.99999                   |
| `filter_gamma`                                         | double | 1e-8                      |
| `filter_margin_uses_entry_infeasibility`               | bool   | true                      |
| `switching_delta`                                      | double | 1                         |
| `switching_merit_exponent`                             | double | 2.3                       |
| `switching_infeasibility_exponent`                     | double | 1.1                       |
| `filter_capacity`                                      | int    | 0 (unlimited)             |
| `filter_ubd`                                           | double | 1e4                       |
| `filter_fact`                                          | double | 1e4                       |
| `filter_ubd_raise_trigger`                             | int    | 3                         |
| `armijo_decrease_fraction`                             | double | 1e-8                      |
| `armijo_tolerance`                                     | double | 0                         |
| `LS_backtracking_ratio`                                | double | 0.5                       |
| `LS_soft_restoration`                                  | bool   | true                      |
| `barrier_tau_min`                                      | double | 0.99                      |
| `barrier_damping_factor`                               | double | 1e-5                      |
| `l1_constraint_violation_coefficient`                  | double | 1000                      |
| `use_proximal_term`                                    | bool   | true                      |
| `progress_norm`                                        | string | `L1`                      |
| `residual_norm`                                        | string | `INF`                     |
| `primal_tolerance`                                     | double | 1e-8                      |
| `dual_tolerance`                                       | double | 1e-8                      |
| `switch_to_optimality_requires_linearized_feasibility` | bool   | false                     |
| `LS_scale_duals_with_step_length`                      | bool   | true                      |
| `protect_actual_reduction_against_roundoff`            | bool   | true                      |
| `regularize_all_variables`                             | bool   | true                      |
| `roundoff_feasibility_factor`                          | double | 1e-2                      |

If not provided, the linear solver is chosen automatically from the available linear solvers (if any).
