# Julia tests

The Julia workflows run different solver configurations on MINLPTests.jl and MathOptInterface.jl instances.
We have partitioned the instances in order to target particular tests (e.g., inequality-constrained problems).

| Script                                          | unconstrained | bound-constrained | equality-constrained | general | LP | NLP |
|:------------------------------------------------|:--------------|:------------------|:---------------------|:--------|:---|:----|
| `runtests_uno_filterslp_bqpd`                   | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filterslp_highs`                  | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd`                   | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd_identity`          | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd_ls_lbfgs`          | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd_lsr1`              | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd_regularization_ls` | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_filtersqp_bqpd_regularization_tr` | x             | x                 | x                    | x       | x  | x   |
| `runtests_uno_ipopt_ma27`                       |               | x                 |                      | x       | x  | x   |
| `runtests_uno_ipopt_ma57`                       |               | x                 |                      | x       | x  | x   |
| `runtests_uno_ipopt_mumps`                      |               | x                 |                      | x       | x  | x   |
| `runtests_uno_ipopt_ssids`                      |               | x                 |                      | x       | x  | x   |
| `runtests_uno_ipopt_mumps_identity`             |               | x                 |                      | x       |    | x   |
| `runtests_uno_ipopt_mumps_lbfgs`                |               | x                 |                      | x       |    | x   |
| `runtests_uno_pure_sqp_mumps`                   |               |                   | x                    |         |    | x   |
| `runtests_uno_unconstrained_lbfgs_mumps`        | x             |                   |                      |         |    | x   |
| `runtests_uno_unconstrained_mumps`              | x             |                   |                      |         | x  | x   |

`runtests_uno_filtersqp_highs` runs only on convex `MINLPTests.nlp_cvx_expr`.
## Running the scripts concurrently

In the JuliaCI workflow (`.github/workflows/julia-tests-ubuntu.yml`), the scripts run in groups, one job per group:
`run_tests_in_parallel.sh` runs the scripts of a group concurrently, one Julia process per core (each process and the
solvers it launches are bound to their own core through `OMP_PLACES`). It takes the names of the scripts, optionally
followed by their argument (e.g. the linear solver), once the project is instantiated with the local `Uno_jll`:

```shell
julia --project=.github/julia -e 'using Pkg; Pkg.instantiate(); Pkg.develop(path="/path/to/Uno_jll"); Pkg.precompile()'
OMP_CANCELLATION=TRUE OMP_PROC_BIND=TRUE bash .github/julia/run_tests_in_parallel.sh uno_ipopt:MUMPS uno_ipopt:SSIDS uno_filtersqp_bqpd
```
