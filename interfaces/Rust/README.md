## Uno's Rust interface: how to use Uno from Rust

Uno's Rust interface (the `uno_rs` crate) solves optimization models described by Rust closures:

$$
\begin{align}
\min_{x \in \mathbb{R}^n}  & ~f(x) \\
\text{s.t.}                & ~c_L \le c(x) \le c_U \\
                           & ~x_L \le x \le x_U \\
\end{align}
$$

The crate has two layers:
- **a safe API** (recommended): build a `Problem` from ordinary closures, and solve it with a `Solver`. The FFI plumbing (function pointers, `user_data`, raw slices, error codes) is handled by the crate. See [examples/hs015.rs](examples/hs015.rs);
- **the raw bindings** to the C API in `uno_rs::ffi`, generated from [Uno_C_API.h](../C/Uno_C_API.h). They mirror the [C interface](../C/README.md) one-to-one. See [examples/hs015_ffi.rs](examples/hs015_ffi.rs). Use them only if you need full control over the FFI boundary.

### Building

The crate links the Uno shared library (`libuno`, see the [installation instructions](../../docs/installation.md)). The directory that contains `libuno` is given by the `UNO_LIB_DIR` environment variable (default: `/usr/local/lib`):
```bash
cd interfaces/Rust
UNO_LIB_DIR=/path/to/uno/build cargo test
UNO_LIB_DIR=/path/to/uno/build cargo run --example hs015
```

### Building an optimization model

All the vectors passed to the closures are slices of the appropriate lengths, and all the indices are 0-based (`usize`). Each setter checks its arguments (lengths, sparsity indices) and returns `Result<&mut Problem, UnoError>`, so that the calls can be chained with `?`.

A model is created with the bounds of its $n$ variables (use `f64::NEG_INFINITY` / `f64::INFINITY` for unbounded variables):
```rust
use uno_rs::{Problem, ProblemType, Sense, Solver, Triangle};

let inf = f64::INFINITY;
let mut problem = Problem::new(ProblemType::Nonlinear, &[-inf, -inf], &[0.5, inf])?;
// or, without bounds:
let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2)?;
```

The following elements can then be added to the model:
- the objective function and its gradient (they are set together). The objective returns its value, the gradient fills its output slice:
```rust
problem.set_objective(
    Sense::Minimize,
    |x| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
    |x, gradient| {
        gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
        gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
    },
)?;
```
- the $m$ constraints $c_L \le c(x) \le c_U$ and their Jacobian, whose sparsity pattern is given in COOrdinate format (row indices in `0..m`, column indices in `0..n`). The Jacobian closure fills the nonzero values in the order of the pattern:
```rust
problem.set_constraints(
    |x, c| {
        c[0] = x[0] * x[1];
        c[1] = x[0] + x[1] * x[1];
    },
    &[1.0, 0.0],   // c_L
    &[inf, inf],   // c_U
    &[0, 1, 0, 1], // Jacobian row indices
    &[0, 0, 1, 1], // Jacobian column indices
    |x, jacobian| jacobian.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]),
)?;
```
- the Lagrangian Hessian $\rho \nabla^2 f(x) - \sum_j y_j \nabla^2 c_j(x)$ (lower or upper triangle, nonempty pattern), used when the option `hessian_model` is `exact`. The closure receives $x$, the objective multiplier $\rho$ and the constraint multipliers $y$ (of length $m$):
```rust
problem.set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, hessian| {
    hessian[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
    hessian[1] = -400.0 * rho * x[0] - y[0];
    hessian[2] = 200.0 * rho - 2.0 * y[1];
})?;
```
- matrix-free operators: Jacobian-vector products, transposed Jacobian-vector products, and Hessian-vector products:
```rust
problem.set_jacobian_operator(|x, evaluate_at_x, v, result| { /* result = J(x) v */ })?;
problem.set_jacobian_transposed_operator(|x, evaluate_at_x, v, result| { /* result = J(x)ᵀ v */ })?;
problem.set_lagrangian_hessian_operator(|x, evaluate_at_x, rho, y, v, result| { /* result = ∇²L(x, y) v */ })?;
```
- the Lagrangian sign convention (default: `LagrangianSignConvention::Negative`, that is $\rho f(x) - y^T c(x)$):
```rust
problem.set_lagrangian_sign_convention(LagrangianSignConvention::Positive)?;
```
- an initial primal point (default: 0) and an initial dual point (default: 0):
```rust
problem.set_initial_primal_iterate(&[-2.0, 1.0])?;
problem.set_initial_dual_iterate(&[0.0, 0.0])?;
```
- the bounds can be modified with `set_variables_lower_bounds`, `set_variable_upper_bound`, `set_constraints_lower_bounds`, `set_constraint_upper_bound`, ..., and the name of the model with `set_name`.

#### Closures

The closures are ordinary Rust closures (or functions): they may capture and borrow data from their environment, for example measurements of a data-fitting problem or an evaluation counter (declared before the `Problem` that borrows them). They are owned by the `Problem`.

A closure may also signal that it cannot evaluate a function at a given point, by returning a `Result`:
```rust
use uno_rs::EvaluationError;

problem.set_objective(
    Sense::Minimize,
    |x| if x[0] > 0.0 { Ok(x[0] - x[0].ln()) } else { Err(EvaluationError::Failed) },
    |x, gradient| { gradient[0] = 1.0 - 1.0 / x[0]; },
)?;
```
`EvaluationError::Failed` lets Uno try another point (e.g. a shorter step), while `EvaluationError::Terminate` stops the optimization (status `OptimizationStatus::UserTermination`).

A panic in a closure stops the optimization, and is propagated by `Solver::solve` (it never unwinds into the C++ code).

### Creating and configuring the solver

```rust
let mut solver = Solver::new();
```

Options are set with `set_option`, whose type is that of the value (`uno_int`, `f64`, `bool` or `&str`). Setting a preset has Uno mimic an existing solver. Loading an option file overwrites the options already set:
```rust
solver.set_preset("ipopt")?;
solver.set_option("max_iterations", 1000)?.set_option("primal_tolerance", 1e-6)?;
solver.set_option("print_solution", true)?.set_option("hessian_model", "exact")?;
solver.load_option_file("uno.opt")?;
```
An invalid option name, type or value is reported as `UnoError::Option`, and leaves the options unchanged.

The value of an option is retrieved with a typed getter. After a solve, it is the value used by the solve (e.g. the Hessian model picked by Uno):
```rust
let hessian_model: String = solver.get_string_option("hessian_model")?;
let max_iterations = solver.get_integer_option("max_iterations")?;
```
`uno_rs::available_options()` lists the names and types of all the options.

#### Solver callbacks

A closure can be called at each acceptable iterate, for monitoring, or to stop the optimization by returning `true` (status `OptimizationStatus::UserTermination`):
```rust
solver.set_notify_callback(|iterate| println!("x = {:?}", iterate.primals))?;
solver.set_termination_callback(|iterate| iterate.primal_feasibility < 1e-3)?;
```

#### Logger stream

The output of Uno (global, shared by all the solvers) can be redirected to a closure, and reset to the standard output:
```rust
uno_rs::set_logger_stream(|text| eprint!("{text}"))?;
uno_rs::reset_logger_stream()?;
```

### Solving the model

```rust
let solution = solver.solve(&mut problem)?;
```

`solve` returns an error (`UnoError::Optimize`) if the optimization could not be carried out, for example if the model has neither an objective nor constraints. Otherwise, it returns a `Solution`, whose fields describe the result of the optimization:
- the optimization status (`OptimizationStatus::Success`, `IterationLimit`, `TimeLimit`, `EvaluationError`, `AlgorithmicError`, `UserTermination` or `UserInterruption`): `solution.optimization_status`;
- the solution status (`SolutionStatus::FeasibleKktPoint`, `FeasibleFjPoint`, `InfeasibleStationaryPoint`, `FeasibleSmallStep`, `InfeasibleSmallStep`, `DivergingIterate`, `UnboundedObjective` or `NotOptimal`): `solution.solution_status`. `solution.is_optimal()` checks for a successful optimization at a feasible KKT point;
- the objective value: `solution.objective`;
- the primal solution: `solution.primals`;
- the dual solutions associated with the constraints, the lower bounds and the upper bounds: `solution.constraint_duals`, `solution.lower_bound_duals`, `solution.upper_bound_duals`;
- the constraint values: `solution.constraint_values`;
- the primal feasibility, stationarity and complementarity residuals: `solution.primal_feasibility`, `solution.stationarity`, `solution.complementarity`;
- the number of iterations and the CPU time (in seconds): `solution.iterations`, `solution.cpu_time`;
- the numbers of evaluations and subproblems: `solution.objective_evaluations`, `solution.constraint_evaluations`, `solution.objective_gradient_evaluations`, `solution.jacobian_evaluations`, `solution.hessian_evaluations`, `solution.subproblems_solved`;
- the description of the optimization method: `solution.method_description`.

A solver can solve several problems, and a problem can be solved several times.

### Thread safety

Uno has global state (its logger), so all the calls to the C API are serialized by a global lock: solves running in several threads are carried out one after the other. `Problem` and `Solver` are neither `Send` nor `Sync`: create them on the thread that uses them.

The lock is reentrant on the solving thread, so the closures may use the API (e.g. build and drop another `Problem`), with two exceptions:
- a solve cannot be started from a callback (`UnoError::SolveInProgress`);
- a thread spawned by a closure must not use the API while the closure waits for it (e.g. joins it, or a parallel iterator): this deadlocks.

The logger closure must not use the API at all: such a call panics, and the panic is caught by the logger.

### Regenerating the raw bindings

`src/ffi.rs` is generated from the C header by `interfaces/Julia/gen/wrapper_rust.jl`, and must not be modified manually (see [the instructions](../Julia/gen/README.md)).
## Uno's Rust interface: how to use Uno from Rust

Uno's Rust interface (the `uno_rs` crate) solves optimization models described by Rust closures:

$$
\begin{align}
\min_{x \in \mathbb{R}^n}  & ~f(x) \\
\text{s.t.}                & ~c_L \le c(x) \le c_U \\
                           & ~x_L \le x \le x_U \\
\end{align}
$$

The crate has two layers:
- **a safe API** (recommended): build a `Problem` from ordinary closures, and solve it with a `Solver`. The FFI plumbing (function pointers, `user_data`, raw slices, error codes) is handled by the crate. See [examples/hs015.rs](examples/hs015.rs);
- **the raw bindings** to the C API in `uno_rs::ffi`, generated from [Uno_C_API.h](../C/Uno_C_API.h). They mirror the [C interface](../C/README.md) one-to-one. See [examples/hs015_ffi.rs](examples/hs015_ffi.rs). Use them only if you need full control over the FFI boundary.

### Building

The crate links the Uno shared library (`libuno`, see the [installation instructions](../../docs/installation.md)). The directory that contains `libuno` is given by the `UNO_LIB_DIR` environment variable (default: `/usr/local/lib`):
```bash
cd interfaces/Rust
UNO_LIB_DIR=/path/to/uno/build cargo test
UNO_LIB_DIR=/path/to/uno/build cargo run --example hs015
```

### Building an optimization model

All the vectors passed to the closures are slices of the appropriate lengths, and all the indices are 0-based (`usize`). Each setter checks its arguments (lengths, sparsity indices) and returns `Result<&mut Problem, UnoError>`, so that the calls can be chained with `?`.

A model is created with the bounds of its $n$ variables (use `f64::NEG_INFINITY` / `f64::INFINITY` for unbounded variables):
```rust
use uno_rs::{Problem, ProblemType, Sense, Solver, Triangle};

let inf = f64::INFINITY;
let mut problem = Problem::new(ProblemType::Nonlinear, &[-inf, -inf], &[0.5, inf])?;
// or, without bounds:
let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2)?;
```

The following elements can then be added to the model:
- the objective function and its gradient (they are set together). The objective returns its value, the gradient fills its output slice:
```rust
problem.set_objective(
    Sense::Minimize,
    |x| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
    |x, gradient| {
        gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
        gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
    },
)?;
```
- the $m$ constraints $c_L \le c(x) \le c_U$ and their Jacobian, whose sparsity pattern is given in COOrdinate format (row indices in `0..m`, column indices in `0..n`). The Jacobian closure fills the nonzero values in the order of the pattern:
```rust
problem.set_constraints(
    |x, c| {
        c[0] = x[0] * x[1];
        c[1] = x[0] + x[1] * x[1];
    },
    &[1.0, 0.0],   // c_L
    &[inf, inf],   // c_U
    &[0, 1, 0, 1], // Jacobian row indices
    &[0, 0, 1, 1], // Jacobian column indices
    |x, jacobian| jacobian.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]),
)?;
```
- the Lagrangian Hessian $\rho \nabla^2 f(x) - \sum_j y_j \nabla^2 c_j(x)$ (lower or upper triangle), used when the option `hessian_model` is `exact`. The closure receives $x$, the objective multiplier $\rho$ and the constraint multipliers $y$ (of length $m$):
```rust
problem.set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, hessian| {
    hessian[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
    hessian[1] = -400.0 * rho * x[0] - y[0];
    hessian[2] = 200.0 * rho - 2.0 * y[1];
})?;
```
- matrix-free operators: Jacobian-vector products, transposed Jacobian-vector products, and Hessian-vector products:
```rust
problem.set_jacobian_operator(|x, evaluate_at_x, v, result| { /* result = J(x) v */ })?;
problem.set_jacobian_transposed_operator(|x, evaluate_at_x, v, result| { /* result = J(x)ᵀ v */ })?;
problem.set_lagrangian_hessian_operator(|x, evaluate_at_x, rho, y, v, result| { /* result = ∇²L(x, y) v */ })?;
```
- the Lagrangian sign convention (default: `LagrangianSignConvention::Negative`, that is $\rho f(x) - y^T c(x)$):
```rust
problem.set_lagrangian_sign_convention(LagrangianSignConvention::Positive)?;
```
- an initial primal point (default: 0) and an initial dual point (default: 0):
```rust
problem.set_initial_primal_iterate(&[-2.0, 1.0])?;
problem.set_initial_dual_iterate(&[0.0, 0.0])?;
```
- the bounds can be modified with `set_variables_lower_bounds`, `set_variable_upper_bound`, `set_constraints_lower_bounds`, `set_constraint_upper_bound`, ..., and the name of the model with `set_name`.

#### Closures

The closures are ordinary Rust closures (or functions): they may capture and borrow data from their environment, for example measurements of a data-fitting problem or an evaluation counter (declared before the `Problem` that borrows them). They are owned by the `Problem`.

A closure may also signal that it cannot evaluate a function at a given point, by returning a `Result`:
```rust
use uno_rs::EvaluationError;

problem.set_objective(
    Sense::Minimize,
    |x| if x[0] > 0.0 { Ok(x[0] - x[0].ln()) } else { Err(EvaluationError::Failed) },
    |x, gradient| { gradient[0] = 1.0 - 1.0 / x[0]; },
)?;
```
`EvaluationError::Failed` lets Uno try another point (e.g. a shorter step), while `EvaluationError::Terminate` stops the optimization (status `OptimizationStatus::UserTermination`).

A panic in a closure stops the optimization, and is propagated by `Solver::solve` (it never unwinds into the C++ code).

### Creating and configuring the solver

```rust
let mut solver = Solver::new();
```

Options are set with `set_option`, whose type is that of the value (`uno_int`, `f64`, `bool` or `&str`). Setting a preset has Uno mimic an existing solver. Loading an option file overwrites the options already set:
```rust
solver.set_preset("ipopt")?;
solver.set_option("max_iterations", 1000)?.set_option("primal_tolerance", 1e-6)?;
solver.set_option("print_solution", true)?.set_option("hessian_model", "exact")?;
solver.load_option_file("uno.opt")?;
```
An invalid option name, type or value is reported as `UnoError::Option`, and leaves the options unchanged.

The value of an option is retrieved with a typed getter. After a solve, it is the value used by the solve (e.g. the Hessian model picked by Uno):
```rust
let hessian_model: String = solver.get_string_option("hessian_model")?;
let max_iterations = solver.get_integer_option("max_iterations")?;
```
`uno_rs::available_options()` lists the names and types of all the options.

#### Solver callbacks

A closure can be called at each acceptable iterate, for monitoring, or to stop the optimization by returning `true` (status `OptimizationStatus::UserTermination`):
```rust
solver.set_notify_callback(|iterate| println!("x = {:?}", iterate.primals))?;
solver.set_termination_callback(|iterate| iterate.primal_feasibility < 1e-3)?;
```

#### Logger stream

The output of Uno (global, shared by all the solvers) can be redirected to a closure, and reset to the standard output:
```rust
uno_rs::set_logger_stream(|text| eprint!("{text}"))?;
uno_rs::reset_logger_stream()?;
```

### Solving the model

```rust
let solution = solver.solve(&mut problem)?;
```

`solve` returns an error (`UnoError::Optimize`) if the optimization could not be carried out, for example if the model has neither an objective nor constraints. Otherwise, it returns a `Solution`, whose fields describe the result of the optimization:
- the optimization status (`OptimizationStatus::Success`, `IterationLimit`, `TimeLimit`, `EvaluationError`, `AlgorithmicError`, `UserTermination` or `UserInterruption`): `solution.optimization_status`;
- the solution status (`SolutionStatus::FeasibleKktPoint`, `FeasibleFjPoint`, `InfeasibleStationaryPoint`, `FeasibleSmallStep`, `InfeasibleSmallStep`, `DivergingIterate`, `UnboundedObjective` or `NotOptimal`): `solution.solution_status`. `solution.is_optimal()` checks for a successful optimization at a feasible KKT point;
- the objective value: `solution.objective`;
- the primal solution: `solution.primals`;
- the dual solutions associated with the constraints, the lower bounds and the upper bounds: `solution.constraint_duals`, `solution.lower_bound_duals`, `solution.upper_bound_duals`;
- the constraint values: `solution.constraint_values`;
- the primal feasibility, stationarity and complementarity residuals: `solution.primal_feasibility`, `solution.stationarity`, `solution.complementarity`;
- the number of iterations and the CPU time (in seconds): `solution.iterations`, `solution.cpu_time`;
- the numbers of evaluations and subproblems: `solution.objective_evaluations`, `solution.constraint_evaluations`, `solution.objective_gradient_evaluations`, `solution.jacobian_evaluations`, `solution.hessian_evaluations`, `solution.subproblems_solved`;
- the description of the optimization method: `solution.method_description`.

A solver can solve several problems, and a problem can be solved several times.

### Thread safety

Uno has global state (its logger), so all the calls to the C API are serialized by a global lock: solves running in several threads are carried out one after the other. A solve cannot be started from a callback (`UnoError::SolveInProgress`).

### Regenerating the raw bindings

`src/ffi.rs` is generated from the C header by `interfaces/Julia/gen/wrapper_rust.jl`, and must not be modified manually (see [the instructions](../Julia/gen/README.md)).
