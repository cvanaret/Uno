# Options

This document lists the configuration options that Uno accepts, their types and default values.
Options are grouped by functional area.
Defaults are taken from `uno/options/DefaultOptions.cpp`.

Invalid values are rejected when an option is set: NaN values, negative values of the integer options (counts, sizes
and enumerations), and the values outside the range of the options whose invalid values would break the algorithms
(e.g. `LS_backtracking_ratio` in (0, 1), `TR_increase_factor` > 1, `quasi_newton_memory_size` >= 1, nonnegative
tolerances and `time_limit`). The initial values `TR_radius`, `barrier_initial_parameter` and `primal_regularization_initial_factor` must be positive and finite. `time_limit` may be infinite.

## Command line

| Option        | Type   | Default | Description                                                                                                       |
|:--------------|:-------|:--------|:----------------------------------------------------------------------------------------------------------------|
| `option_file` | string | `""`    | Path to an option file whose entries override the defaults. Applies only when passed on the command line, e.g. `uno_ampl model.nl option_file=uno.opt`; it is not itself a solver option and cannot be set from within an option file. Each line contains an option name and a value separated by whitespace; a `#` at the start of a token starts a comment (a `#` inside a value, e.g. a path, does not). A value that contains whitespace or starts with `#` is double-quoted (`dump_kkt_path "/home/my user/kkt"`), with `\"` for a quote and `\\` for a backslash. |

## Ingredients

| Ingredient                         | Available strategies                                                                  |
|:-----------------------------------|:--------------------------------------------------------------------------------------|
| `constraint_relaxation_strategy`   | `feasibility_restoration`                                                             |
| `inequality_handling_method`       | `inequality_constrained`, `interior_point`                                            |
| `hessian_model`                    | `exact`, `LBFGS`, `LSR1`, `identity`, `zero`                                          |
| `inertia_correction_strategy`      | `primal`, `primal_dual`, `none`                                                       |
| `globalization_mechanism`          | `TR`, `LS`                                                                            |
| `globalization_strategy`           | `merit_function`, `fletcher_filter_method`, `waechter_filter_method`, `funnel_method` |

The `LSR1` Hessian model may be indefinite: it cannot be used without a trust region when the subproblems have no inequality
constraints, in particular with the `interior_point` inequality handling method (the `ipopt` preset).

## Subproblem solver

| Ingredient      | Available strategies                                    |
|:----------------|:-------------------------------------------------------|
| `QP_solver`     | `BQPD`, `HIGHS` (if available)                          |
| `LP_solver`     | `BQPD`, `HIGHS` (if available)                          |
| `linear_solver` | `MA57`, `MA27`, `MA86`, `MUMPS`, `SSIDS`, `HIPO` (if available) |

If not provided, the solver is chosen automatically from the available solvers (if any). The default `linear_solver` is picked when the solve starts, once all the options are known: with HSL runtime loading, the HSL solvers of the library of `libhsl_path` come first. Before the solve, `linear_solver` has no value (unless set by the user); after the solve, it is the linear solver picked by Uno.

| Option         | Type   | Default | Description                                                                                                                                                                                                                                                                                                                                                      |
|:---------------| :---   | :---    |:-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `libhsl_path`  | string | `""`    | Name/path of the HSL shared library to `dlopen` for `MA27`/`MA57`/`MA86` (only used when Uno is built with `-DHSL_RUNTIME_LOADING=ON`). An empty value resolves at runtime to the platform default `libhsl.{so,dylib,dll}`. See the [installation guide](installation.md#cmake-options) for the resolution order and the `UNO_HSL_LIBRARY` environment variable. |

## Termination

| Option                                | Type    | Default  | Description                                                        |
|:--------------------------------------|:--------|:---------|:-------------------------------------------------------------------|
| `primal_tolerance`                    | double  | 1e-8     | Tolerance on constraint violation                                  |
| `dual_tolerance`                      | double  | 1e-8     | Tolerance on stationarity and complementarity                      |
| `tight_unscaled_stationarity_tolerance`              | double  | 1.     | Bound on the unscaled stationarity residual required for optimal termination                                   |
| `tight_unscaled_primal_infeasibility_tolerance`      | double  | 1e-4   | Bound on the unscaled constraint violation required for optimal termination                                    |
| `tight_unscaled_complementarity_tolerance`           | double  | 1e-4   | Bound on the unscaled complementarity residual                                                                 |
| `acceptable_tolerance`                               | double  | 1e-6   | Tolerance on the scaled primal infeasibility, stationarity and complementarity for a solution to be acceptable |
| `acceptable_unscaled_stationarity_tolerance`         | double  | 1e10   | Bound on the unscaled stationarity residual for a solution to be acceptable                                    |
| `acceptable_unscaled_primal_infeasibility_tolerance` | double  | 1e-2   | Bound on the unscaled constraint violation for a solution to be acceptable                                     |
| `acceptable_unscaled_complementarity_tolerance`      | double  | 1e-2   | Bound on the unscaled complementarity residual for a solution to be acceptable                                 |
| `acceptable_objective_change_tolerance`              | double  | 1e20   | Bound on the relative change of the objective between consecutive iterates for a solution to be acceptable     |
| `acceptable_iteration_threshold`                     | integer | 15     | Number of consecutive acceptable iterates until acceptable termination                                         |
| `roundoff_feasibility_factor`                        | double  | 0      | Optimality steps between two points with primal infeasibility below this factor times `primal_tolerance` are accepted if the merit does not increase (0: disabled; ipopt preset: 1e-2) |
| `initial_point_perturbation_attempts`                | integer | 3      | Number of retries from a perturbed initial point when the functions cannot be evaluated at the initial point (0: disabled) |
| `max_iterations`                      | integer | 2000     | Maximum number of outer iterations                                 |
| `time_limit`                          | double  | infinity | Time limit (wall-clock, in seconds), also checked by the retry loops inside an iteration |
| `print_solution`                      | bool    | false    | Whether the primal-dual solution is printed                        |
| `handle_interrupts`                   | bool    | true     | Whether a Ctrl+C (SIGINT) interrupts the solve (optimization status `USER_INTERRUPTION`). Set to `false` if the host handles SIGINT itself: Uno then leaves the SIGINT handler unchanged (unless a concurrent solve with `handle_interrupts = true` installs Uno's handler). If `true`, the handler in place before the solve is restored at the end, unless the host installed its own handler during the solve (it is then kept). After a first Ctrl+C, a second one terminates the process |
| `diverging_iterate_threshold`         | double  | 1e20     | Threshold on norm of primal variables to declare diverging iterate |
| `unbounded_objective_threshold`       | double  | -1e20    | Objective threshold under which the problem is declared unbounded  |
| `unbounded_objective_relative_decrease` | double | 1e10    | The problem is declared unbounded when feasible iterates have an objective below f_ref - this factor * max(1, abs(f_ref)), f_ref being the objective of the first feasible iterate (inf: disabled) |
| `unbounded_objective_iteration_threshold` | integer | 5    | Number of consecutive feasible iterates below the relative threshold before the problem is declared unbounded |

## Main options

### String options
| Option          | Possible values                                                      | Default | Description                         |
|:----------------|:---------------------------------------------------------------------|:--------|:------------------------------------|
| `preset`        | `filtersqp`, `ipopt`, `auto`                                         | `auto`  | Uno preset                          |
| `logger`        | `SILENT`, `DISCRETE`, `WARNING`, `INFO`, `DEBUG`, `DEBUG2`, `DEBUG3` | `INFO`  | Verbosity level of the logger       |
| `progress_norm` | `L1`, `L2`, `L2_squared`, `INF`                                      | `L1`    | Norm used for the progress measures |
| `residual_norm` | `L1`, `L2`, `INF`                                                    | `INF`   | Norm used for the residuals         |

### Numerical options
| Option                                           | Type   | Default | Description                                                               |
|:-------------------------------------------------|:-------|:--------|:--------------------------------------------------------------------------|
| `residual_scaling_threshold`                     | double | 100.    | Scaling factor in stationarity and complementarity residuals              |
| `protect_actual_reduction_against_roundoff`      | bool   | `false` | Whether the actual reduction is slightly modified to account for roundoff |
| `protected_actual_reduction_macheps_coefficient` | double | 10      | Coefficient of the machine epsilon in the protected actual reduction      |
| `print_subproblem`                               | bool   | `false` | Whether the subproblem is printed in `DEBUG` mode                         |
| `use_function_scaling`                           | bool   | false   | Use function scaling based on the initial gradients                       |    
| `function_scaling_threshold`                     | double | 100.    | Threshold on the magnitudes of the functions' gradients (positive, finite)|    
| `function_scaling_lower_bound`                   | double | 1e-8    | Lower bound on the function scaling coefficients, in (0, 1]              |    
| `print_minor_iterations`                         | bool   | false   | Whether minor iterations are printed in the statistics table              |    
| `print_extended_statistics`                      | bool   | false   | Whether the statistics table is printed in extended form                  |    
| `write_solution_to_file`                         | bool   | `false` | Whether the solution is printed to a file (used by AMPL and CUTEst)       |

## KKT system dump

Uno can dump the KKT systems to disk in [MatrixMarket](https://math.nist.gov/MatrixMarket/formats.html) format.
The dump is only supported in the absence of low-rank corrections, where the whole KKT matrix is factorized directly.
Two runs on the same instance overwrite each other.

| Option               | Type    | Default | Description                                                                                       |
|:---------------------|:--------|:--------|:--------------------------------------------------------------------------------------------------|
| `dump_kkt_path`      | string  | `""`    | Output directory for the dumped KKT systems (created if needed). An empty path disables the dump |
| `dump_kkt_frequency` | integer | 1       | Dump the first optimality iteration and every `frequency` one after it (`1` = every iteration)   |

For each dumped iteration, two files are written to `dump_kkt_path`:

- `kkt_<instance>_it<iter>.mtx` — the regularized augmented matrix (lower triangle, `coordinate real symmetric`, 1-based indexing);
- `kkt_<instance>_it<iter>_rhs.mtx` — the right-hand side (`array real general`).

## Globalization strategy options

| Option                     | Type   | Default | Description                                                                                                 |
| :---                       | :---   | :---    |:------------------------------------------------------------------------------------------------------------|
| `armijo_decrease_fraction` | double | 1e-4    | Fraction of the predicted reduction that should be achieved by the actual reduction in the Armijo condition |
| `armijo_tolerance`         | double | 1e-9    | Minimum value of the predicted reduction in the Armijo condition, 0 otherwise                               |

## Switching method options

| Option                             | Type   | Default | Description                                                                                                        |
| :---                               | :---   | :---    |:-------------------------------------------------------------------------------------------------------------------|
| `switching_delta`                  | double | 0.999   | Fraction of the constraint violation that should be achieved by the predicted reduction in the switching condition |
| `switching_merit_exponent`         | double | 1       | Exponent of the directional derivative of the merit function in the switching condition                            |
| `switching_infeasibility_exponent` | double | 2       | Exponent of the constraint violation in the switching condition                                                    |

## Merit function options

| Option                                     | Type    | Default | Description                                                                                                                         |
| :---                                       | :---    | :---    |:------------------------------------------------------------------------------------------------------------------------------------|
| `sufficient_infeasibility_decrease_ratio`  | double  | 0.9     | Sufficient infeasibility decrease ratio                                                                                             |
| `merit_infeasibility_reduction_fraction`   | double  | 0.1     | Fraction of the predicted infeasibility reduction that the merit function model should achieve, used to select the objective multiplier |

## Filter method options

| Option                                            | Type    | Default | Description                                                                            |
|:--------------------------------------------------|:--------|:--------|:---------------------------------------------------------------------------------------|
| `filter_beta`                                     | double  | 0.999   | Fraction in the infeasibility sufficient reduction condition                           |
| `filter_gamma`                                    | double  | 0.001   | Slope in the objective sufficient reduction condition                                  |
| `filter_ubd`                                      | double  | 1e2     | Minimum value for the initial upper bound on the infeasibility                         |
| `filter_fact`                                     | double  | 1.25    | Multiple of the initial infeasibility for the initial upper bound on the infeasibility |
| `filter_capacity`                                 | integer | 0       | Maximum number of filter entries, 0 for an unlimited (growing) filter                  |
| `filter_sufficient_infeasibility_decrease_factor` | double  | 0.9     | Infeasibility decrease factor in the infeasibility sufficient decrease condition       |
| `filter_switch_back_infeasibility_threshold` | double | 1e-8 | Below this infeasibility, a restoration iterate acceptable to the optimality filter leaves restoration (Fletcher filter) |
| `filter_reset_iteration_threshold`                | integer | 5       | Number of consecutive filter rejections before the filter is reset                     |
| `max_number_filter_resets`                        | integer | 5       | Maximum number of filter resets                                                        |
| `fletcher_filter_max_number_resets`               | integer | 0       | Fletcher filter method: maximum number of filter resets after `filter_reset_iteration_threshold` consecutive filter rejections, bounded as required by the convergence theory (0: no reset) |
| `filter_ubd_raise_trigger`                        | integer | 0       | Line searches limited by the infeasibility upper bound before it is raised (0: off) |
| `filter_ubd_raise_factor`                         | double  | 100     | Factor by which the infeasibility upper bound is raised                                |
| `filter_ubd_max_raises`                           | integer | 4       | Maximum number of raises of the infeasibility upper bound                              |
| `filter_merit_max_increase`                       | double  | 5       | Waechter filter: h-type trial iterates whose merit increases by more than this number of orders of magnitude are rejected |
| `filter_margin_uses_entry_infeasibility`          | bool    | false   | Whether the filter condition on the objective uses the entry (true) or the iterate (false) infeasibility |                                                        |

## Funnel method options

| Option                                          | Type    | Default | Description                                                                            |
| :---                                            | :---    | :---    |:---------------------------------------------------------------------------------------|
| `funnel_kappa`                                  | double  | 0.5     | Convex combination coefficient in funnel update rule                                   |
| `funnel_beta`                                   | double  | 0.9999  | Fraction in the infeasibility sufficient reduction condition                           |
| `funnel_gamma`                                  | double  | 0.001   | Slope in the objective sufficient reduction condition                                  |
| `funnel_ubd`                                    | double  | 1.0     | Minimum value for the initial upper bound on the infeasibility                         |
| `funnel_fact`                                   | double  | 1.5     | Multiple of the initial infeasibility for the initial upper bound on the infeasibility |
| `funnel_update_strategy`                        | string  | standard | Rule for the funnel update: `standard`, `relaxed` (preset funnelsqp) or `margin`      |
| `funnel_require_acceptance_wrt_current_iterate` | bool    | `false` | Whether the trial iterate should improve upon the current iterate                      |

## Line search options

| Option                            | Type    | Default | Description                                                      |
|:----------------------------------|:--------|:--------|:-----------------------------------------------------------------|
| `LS_backtracking_ratio`           | double  | 0.5     | Decrease ratio of the step length for backtracking line search   |
| `LS_scale_duals_with_step_length` | bool    | `true`  | Whether the Lagrange multipliers are scaled with the step length |
| `LS_min_step_length_safety_factor`                     | double  | 0.05    | Safety factor for the minimum step length                        |
| `LS_watchdog_shortened_iterations_trigger` | integer | 10 | Number of consecutive shortened steps that triggers the watchdog (0 disables it) |
| `LS_watchdog_max_trial_iterations` | integer | 3 | Maximum number of watchdog iterations in which the full step is accepted unchecked |
| `LS_soft_restoration` | bool | `false` | Upon line search failure, try steps that reduce the primal-dual error before the feasibility restoration phase (interior-point methods) |
| `LS_soft_restoration_error_reduction_factor` | double | 0.9999 | Soft restoration: required reduction factor of the primal-dual error |
| `LS_soft_restoration_max_iterations` | integer | 10 | Soft restoration: maximum number of consecutive iterations |

## Second-Order Corrections (SOC) options

| Option                        | Type    | Default | Description                                                    |
|:------------------------------|:--------|:--------|:---------------------------------------------------------------|
| `SOC_max_iterations`          | integer | 4       | Maximum number of SOC iterations                               |
| `SOC_infeasibility_fraction`  | double  | 0.99    | Fraction of the infeasibility in the SOC termination criterion |

## Inertia correction options

| Option                                       | Type    | Default | Description                                                                             |
| :---                                         | :---    | :---    |:----------------------------------------------------------------------------------------|
| `regularization_failure_threshold`           | double  | 1e20    | Threshold for the primal inertia correction coefficient above which failure is reported |
| `primal_regularization_initial_factor`       | double  | 1e-4    | Initial value of primal inertia correction coefficient                                  |
| `regularization_increase_factor`             | double  | 2       | Increase factor for the primal inertia correction coefficient                           |
| `dual_regularization_fraction`               | double  | 1e-8    | Fraction of the dual inertia correction parameter                                       |
| `primal_regularization_lower_bound`                   | double  | 1e-20   | Minimum value of the primal inertia correction coefficient upon decrease                |
| `primal_regularization_decrease_factor`      | double  | 3.0     | Decrease factor for the primal inertia correction coefficient                           |
| `primal_regularization_fast_increase_factor` | double  | 100.0   | Fast increase factor for the primal inertia correction coefficient                      |
| `primal_regularization_slow_increase_factor` | double  | 8.0     | Slow increase factor for the primal inertia correction coefficient                      |
| `primal_regularization_fast_increase_trigger`            | integer | 8       | Number of unsuccessful attempts after which the primal regularization increases by the fast increase factor        |
| `regularize_all_variables`                   | bool | true       | Whether all variables or only the original variables are regularized        |

## Iterative refinement options

| Option                                       | Type    | Default | Description                                                                             |
| :---                                         | :---    | :---    |:----------------------------------------------------------------------------------------|
| `iterative_refinement_min_steps` | integer | 0 | Minimum number of iterative refinement steps per linear system solve |
| `iterative_refinement_max_steps` | integer | 10 | Maximum number of iterative refinement steps per linear system solve (0: iterative refinement disabled) |
| `iterative_refinement_residual_ratio_max` | double | 1e-10 | Iterative refinement stops when the residual ratio is below this tolerance |
| `iterative_refinement_residual_ratio_singular` | double | 1e-5 | Residual ratio above which the matrix is deemed singular after failed iterative refinement |
| `iterative_refinement_improvement_factor` | double | 0.999999999 | Refinement stagnates (and stops) when the residual ratio exceeds this factor times the previous ratio. In (0, 1] |

## Linear system scaling options

See [Linear system scaling](methods.md#linear-system-scaling) for how and when the scaling is applied.

| Option                                           | Type   | Default    | Description                                                                                       |
| :---                                             | :---   | :---       |:--------------------------------------------------------------------------------------------------|
| `linear_system_scaling`                          | string | `ruiz`     | Symmetric scaling of the matrices of the direct linear solver (`none`, `ruiz`, `matching`). `MA57_use_scaling` and `MUMPS_use_scaling` are applied on top |
| `linear_system_scaling_on_demand`                | bool   | `true`     | Scale only when the factorizations seem inaccurate (then until the end). `false`: scale all the matrices |
| `linear_system_scaling_delayed_pivots_threshold` | double | 1.0        | Fraction of delayed pivots above which the scaling is switched on (>= 1: never)                  |
| `linear_system_scaling_fill_growth_threshold`    | double | 2.0        | Fill growth: when the factors of the first factorization of a matrix have more than this factor times the entries of the sparsest such factorization so far, the matching-based scaling replaces `linear_system_scaling` (≤ 1: disabled) |
| `linear_system_scaling_fill_growth_minimum_entries` | integer | 1000000 | Fill growth: only factors with at least this number of entries are considered (smaller factorizations are cheap, even with fill growth) |

## Quasi-Newton options

| Option                           | Type    | Default | Description                                                    |
|:---------------------------------|:--------|:--------|:---------------------------------------------------------------|
| `quasi_newton_memory_size`       | integer | 6      | Size of the quasi-Newton limited memory                        |
| `quasi_newton_delta_lower_bound` | double  | 1e-8    | Lower bound on delta in quasi-Newton approximations            |
| `quasi_newton_delta_upper_bound` | double  | 1e8     | Upper bound on delta in quasi-Newton approximations            |
| `LBFGS_max_skips_before_reset`   | integer | 2       | Number of consecutive skips before the limited memory is reset |
| `LBFGS_damping_threshold`        | double  | 0       | Powell damping of the L-BFGS update: when sᵀy < threshold sᵀBs, y is replaced by θ y + (1 - θ) B s such that sᵀy = threshold sᵀBs, in [0, 1) (0: no damping) |
| `LSR1_pivot_max_magnitude`       | double  | 1e-7    | Maximum magnitude of allowed pivots in L-SR1                   |

## Trust region options

| Option                          | Type   | Default | Description |
| :---                            | :---   | :---    | :---        |
| `TR_radius`                     | double | 10.0    | Initial value of the radius |
| `TR_increase_factor`            | double | 2       | Increase factor of the radius for successful iterations |
| `TR_decrease_factor`            | double | 2       | Decrease factor of the radius for unsuccessful iterations |
| `TR_aggressive_decrease_factor` | double | 4       | Decrease factor of the radius when errors occur |
| `TR_activity_tolerance`         | double | 1e-6    | Tolerance with which the trust-region constraint is considered active |
| `TR_min_radius`                 | double | 1e-12   | Minimum radius acceptable before failure is reported |
| `TR_radius_reset_threshold`     | double | 1e-4    | Smallest value to which the radius is reset at the beginning of an iteration |
| `TR_h_type_step_factor` | double | 100 | If the infeasibility is at most the small-infeasibility threshold (`barrier_small_infeasibility_factor`, which must be positive with a trust region), an h-type iterate is accepted only if the step norm is at most factor * tau^exponent, tau being the smallest infeasibility of the filter (width of the funnel) |
| `TR_h_type_step_exponent` | double | 0.75 | Exponent of the h-type step bound, in (1/2, 1) |
| `TR_max_radius_oscillations` | integer | 0 | Number of consecutive oscillations of the radius (increase, then rejection at the increased radius) after which the radius is no longer increased (0: never) |
| `TR_second_order_corrections` | bool | `false` | Whether a second-order correction is computed for the first rejected trial step (QP subproblems with the constraint bounds shifted by the linearization error, as in filterSQP) |
| `TR_radius_freeze_iterations` | integer | 0 | Number of accepted iterations during which the radius is not increased once it oscillates (with `TR_max_radius_oscillations`) (0: until the end) |

## Feasibility restoration options

| Option                                                 | Type   | Default | Description                                                                                 |
| :---                                                   | :---   | :---    |:--------------------------------------------------------------------------------------------|
| `switch_to_optimality_requires_linearized_feasibility` | bool   | `true`  | Whether the switch to optimality phase requires the linearized constraints to be consistent |
| `l1_constraint_violation_coefficient`                  | double | 1       | Coefficient of the constraint violation in the $\ell_1$ relaxed problem                     |
| `use_proximal_term`                                    | bool   | false   | Whether a proximal term is used in the feasibility problem                                  |

## Barrier subproblem options

### String options

| Option             | Possible values | Default    | Description                  |
| :---               | :---            | :---       |:-----------------------------|
| `barrier_function` | `log`           | `log`      | Type of the barrier function |

### Numerical options

| Option                                 | Type   | Default | Description                                                                |
| :---                                   | :---   | :---    |:---------------------------------------------------------------------------|
| `barrier_initial_parameter`            | double | 0.1     | Initial value of the barrier parameter                                     |
| `barrier_default_multiplier`           | double | 1       | Initial value of the bound multipliers                                     |
| `barrier_tau_min`                      | double | 0.99    | Coefficient of the fraction-to-boundary rule                               |
| `barrier_k_sigma`                      | double | 1e10    | Safeguard parameter for rescaling the bound multipliers (finite, >= 1)     |
| `barrier_k_mu`                         | double | 0.2     | Coefficient for multiplicative update of the barrier parameter             |
| `barrier_theta_mu`                     | double | 1.5     | Coefficient for geometric update of the barrier parameter                  |
| `barrier_k_epsilon`                    | double | 10      | Scaling factor of the barrier parameter in the barrier update rule         |
| `barrier_update_fraction`              | double | 10      | Fraction in the barrier update rule                                        |
| `barrier_regularization_exponent`      | double | 0.25    | Exponent of the barrier parameter in the dual inertia correction parameter |
| `barrier_small_direction_factor`       | double | 10.0    | Multiple of the machine epsilon in the small step condition                |
| `barrier_push_variable_to_interior_k1` | double | 1e-2    | Coefficient for the perturbation of the initial bounds (positive, finite)  |
| `barrier_push_variable_to_interior_k2` | double | 1e-2    | Coefficient for the perturbation of the initial bounds, in (0, 0.5]        |
| `barrier_damping_factor`               | double | 1e-5    | Damping coefficient for single bounds                                      |
| `barrier_small_infeasibility_factor`   | double | 1e-4    | Factor in the small infeasibility test (also the threshold below which the trust region bounds h-type steps) |
| `least_squares_multipliers_max_norm`     | double | 1e3     | Maximum accepted norm of the least-squares multipliers                      |
| `bound_multiplier_max_norm`            | double | 1e3     | Maximum accepted norm of the bound duals when switching from restoration to optimality |
| `constraint_violation_tolerance`       | double | 1e-4    | Constraint violation tolerance                                             |
| `bound_relaxation_factor`              | double | 1e-8    | Bound relaxation factor                                                    |

## BQPD options

| Option                | Possible values         | Default     | Description                                                   |
| :---                  | :---                    | :---        |:--------------------------------------------------------------|
| `BQPD_kmax_heuristic` | `filtersqp`, `minotaur` | `filtersqp` | Heuristic used to pick upper bound on nullspace size (`kmax`) |

| Option                   | Type   | Default | Description |
| :---                     | :---   | :---    | :---        |
| `BQPD_tolerance`         | double | 1e-12   | BQPD's tolerance (common block `epsc`): residuals below it are considered zero (BQPD's default: 1e-12). Loosened automatically (up to 1e-8) after a numerically infeasible subproblem |
| `BQPD_scale_constraints` | bool   | `false` | Whether the general constraints of the BQPD subproblems are scaled to unit gradient norm (as BQPD's `cscale`) |

## HiGHS options

| Option                        | Type   | Default | Description                                                                                       |
| :---                          | :---   | :---    | :---                                                                                              |
| `HiGHS_feasibility_tolerance` | double | 1e-9    | Primal and dual feasibility tolerances of HiGHS (at least 1e-10). HiGHS's default, 1e-7, makes Uno stall above its own tolerances |
| `HiGHS_warm_start` | bool | false   | Whether the simplex method of HiGHS starts from the basis of the previous LP subproblem, when its structure did not change (faster LP solves, but on nearly degenerate LPs another optimal vertex may be returned, which changes the SLP iterates). The phase-1 LP that hot starts the QP subproblems is always warm started |

## MA57 options

| Option             | Type   | Default  | Description                                |
| :---               | :---   | :---     |:-------------------------------------------|
| `MA57_use_scaling` | `bool` | `false`  | Whether the MA57 scaling (MC64, at every factorization) is enabled, on top of `linear_system_scaling` |

## MUMPS options

| Option              | Type   | Default | Description                                                              |
| :---                | :---   | :---    |:-------------------------------------------------------------------------|
| `MUMPS_use_scaling` | `bool` | `true`  | Whether the MUMPS scaling (ICNTL(8), at every factorization) is enabled, on top of `linear_system_scaling` |
