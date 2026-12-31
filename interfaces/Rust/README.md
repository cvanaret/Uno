## Uno's Rust interface: how to use Uno from Rust

Uno's Rust interface solves optimization models described by Rust closures:

$$
\begin{align}
\min_{x \in \mathbb{R}^n}  & ~f(x) \\
\text{s.t.}                & ~c_L \le c(x) \le c_U \\
                           & ~x_L \le x \le x_U \\
\end{align}
$$

Uno's Rust interface consists of two crates:

- **[uno-solver](https://crates.io/crates/uno-solver)** (recommended): a safe API. Build a `Problem` from ordinary closures, and solve it with a `Solver`. The FFI plumbing (function pointers, `user_data`, raw slices, error codes) is handled by the crate. See [hs015.rs](https://github.com/cvanaret/Uno/blob/main/interfaces/Rust/uno-solver/examples/hs015.rs);
- **[uno-solver-sys](https://crates.io/crates/uno-solver-sys)**: the raw bindings to the C API, generated from [Uno_C_API.h](https://github.com/cvanaret/Uno/blob/main/interfaces/C/Uno_C_API.h). They mirror the [C interface](https://github.com/cvanaret/Uno/blob/main/interfaces/C/README.md) one-to-one, and are re-exported as `uno_solver::ffi`. See [hs015_ffi.rs](https://github.com/cvanaret/Uno/blob/main/interfaces/Rust/uno-solver-sys/examples/hs015_ffi.rs). Use them only if you need full control over the FFI boundary.

### Installation

```toml
[dependencies]
uno-solver = "0.2"
```

That's it: by default (feature `download`), the prebuilt Uno binaries of the [GitHub release](https://github.com/cvanaret/Uno/releases) that matches the bindings are downloaded at build time (Linux x86_64/aarch64, macOS x86_64/aarch64, Windows x86_64). `cargo run` and `cargo test` find them at runtime.

The Uno shared library (libuno) is found in this order:

1. `UNO_LIB_DIR`: the directory (absolute path) that contains libuno, for example your own build of Uno (see the [installation instructions](https://github.com/cvanaret/Uno/blob/main/docs/installation.md)), e.g. with HSL linear solvers;
2. pkg-config: an installed Uno (`uno.pc`, installed with the shared library) whose version is that of the bindings. Set `PKG_CONFIG_PATH` if it is installed in a non-standard prefix;
3. with the `download` feature: the prebuilt binaries, downloaded with `curl`. For an offline build, download the archive `Uno_binaries.<version>.<platform>` of the release manually and set `UNO_BINARIES` to its absolute path.

Otherwise, the build fails and explains how to provide libuno.

To run an executable outside Cargo, the directory of libuno (`uno_solver::ffi::LIBRARY_DIR`) must be in the search path of the dynamic linker: `LD_LIBRARY_PATH` on Linux, `PATH` on Windows (on macOS, the downloaded libuno has an absolute install name).

The crates of this repository are built against your build of Uno: the C API of the development version may differ from that of an installed Uno or of the release with the same version, so pkg-config and the download are disabled (`UNO_BINARIES` is still used):
```bash
cd interfaces/Rust
UNO_LIB_DIR=/path/to/uno/build cargo test --workspace
UNO_LIB_DIR=/path/to/uno/build cargo run -p uno-solver --example hs015
```

### Building an optimization model

All the vectors passed to the closures are slices of the appropriate lengths, and all the indices are 0-based (`usize`). Each setter checks its arguments (lengths, sparsity indices) and returns `Result<&mut Problem, UnoError>`, so that the calls can be chained with `?`.

A model is created with the bounds of its $n$ variables (use `f64::NEG_INFINITY` / `f64::INFINITY` for unbounded variables):
```rust
use uno_solver::{Problem, ProblemType, Sense, Solver, Triangle};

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
    |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
    |x, gradient, _context| {
        gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
        gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
    },
)?;
```

- the $m$ constraints $c_L \le c(x) \le c_U$ and their Jacobian, whose sparsity pattern is given in COOrdinate format (row indices in `0..m`, column indices in `0..n`). The Jacobian closure fills the nonzero values in the order of the pattern:
```rust
problem.set_constraints(
    |x, c, _context| {
        c[0] = x[0] * x[1];
        c[1] = x[0] + x[1] * x[1];
    },
    &[1.0, 0.0],   // c_L
    &[inf, inf],   // c_U
    &[0, 1, 0, 1], // Jacobian row indices
    &[0, 0, 1, 1], // Jacobian column indices
    |x, jacobian, _context| jacobian.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]),
)?;
```

- the Lagrangian Hessian $\rho \nabla^2 f(x) - \sum_j y_j \nabla^2 c_j(x)$ (lower or upper triangle; an empty pattern is the zero matrix), used when the option `hessian_model` is `exact`. The closure receives $x$, the objective multiplier $\rho$ and the constraint multipliers $y$ (of length $m$):
```rust
problem.set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, hessian, _context| {
    hessian[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
    hessian[1] = -400.0 * rho * x[0] - y[0];
    hessian[2] = 200.0 * rho - 2.0 * y[1];
})?;
```

- matrix-free operators: Jacobian-vector products, transposed Jacobian-vector products, and Hessian-vector products:
```rust
problem.set_jacobian_operator(|x, v, result, _context| { /* result = J(x) v */ })?;
problem.set_jacobian_transposed_operator(|x, v, result, _context| { /* result = J(x)ᵀ v */ })?;
problem.set_lagrangian_hessian_operator(|x, rho, y, v, result, _context| { /* result = ∇²L(x, y) v */ })?;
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

Every closure receives as its last argument the evaluation context of the evaluated point (`&mut EvaluationContext`). Uno evaluates the points it holds at the same time (e.g. the current and the trial iterates) in different contexts, and a closure can attach a workspace to a context (`set_workspace`, `workspace_or_insert_with`, `workspace`, `workspace_mut`) to keep the quantities computed at that point and share them with the other closures. A context may be reused for another point: store `x` in the workspace and compare it with the `x` of the evaluation. Closures that do not need the context ignore it (`_context`).

The closures are ordinary Rust closures (or functions): they may capture and borrow data from their environment, for example measurements of a data-fitting problem or an evaluation counter (declared before the `Problem` that borrows them). They are owned by the `Problem`.

A closure may also signal that it cannot evaluate a function at a given point, by returning a `Result`:
```rust
use uno_solver::EvaluationError;

problem.set_objective(
    Sense::Minimize,
    |x, _context| if x[0] > 0.0 { Ok(x[0] - x[0].ln()) } else { Err(EvaluationError::Failed) },
    |x, gradient, _context| { gradient[0] = 1.0 - 1.0 / x[0]; },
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
`uno_solver::available_options()` lists the names and types of all the options.

#### Solver callbacks

A closure can be called at each acceptable iterate, for monitoring, or to stop the optimization by returning `true` (status `OptimizationStatus::UserTermination`):
```rust
solver.set_notify_callback(|iterate| println!("x = {:?}", iterate.primals))?;
solver.set_termination_callback(|iterate| iterate.primal_feasibility < 1e-3)?;
```

#### Logger stream

The output of a solver (its solves and the warnings of its functions) can be redirected to a closure, which may borrow local variables, and reset to the default stream:
```rust
let mut log = String::new();
solver.set_logger_stream(|text| log.push_str(text))?;
// ...
solver.reset_logger_stream()?;
```
The closure may use the API: the output it writes to this stream is passed to it once it returns. A panic in the closure is propagated by the function of the solver during which it occurred (e.g. `solve` or `set_option`).

The default stream (the standard output), used by the solvers without their own stream, can be redirected too:
```rust
uno_solver::set_default_logger_stream(|text| eprint!("{text}"))?;
uno_solver::reset_default_logger_stream()?;
```
The output written to the default stream from within the default logger closure is dropped.

### Solving the model

```rust
let solution = solver.solve(&mut problem)?;
```

`solve` returns an error (`UnoError::Optimize`) if the optimization could not be carried out, for example if the model has neither an objective nor constraints. Otherwise, it returns a `Solution`, whose fields describe the result of the optimization:

- the optimization status (`OptimizationStatus::Success`, `IterationLimit`, `TimeLimit`, `EvaluationError`, `AlgorithmicError`, `UserTermination`, `UserInterruption` or `Stagnation`): `solution.optimization_status`;
- the solution status (`SolutionStatus::FeasibleKktPoint`, `FeasibleFjPoint`, `InfeasibleStationaryPoint`, `FeasibleSmallStep`, `InfeasibleSmallStep`, `DivergingIterate`, `UnboundedObjective` or `NotOptimal`): `solution.solution_status`. `solution.is_optimal()` checks for a successful optimization at a feasible KKT point;
- the objective value: `solution.objective`;
- the primal solution: `solution.primals`;
- the dual solutions associated with the constraints, the lower bounds and the upper bounds: `solution.constraint_duals`, `solution.lower_bound_duals`, `solution.upper_bound_duals`;
- the constraint values: `solution.constraint_values`;
- the primal feasibility, stationarity and complementarity residuals: `solution.primal_feasibility`, `solution.stationarity`, `solution.complementarity`;
- the number of iterations and the wall-clock time (in seconds): `solution.iterations`, `solution.wall_clock_time`;
- the numbers of evaluations and subproblems: `solution.objective_evaluations`, `solution.constraint_evaluations`, `solution.objective_gradient_evaluations`, `solution.jacobian_evaluations`, `solution.hessian_evaluations`, `solution.subproblems_solved`;
- the description of the optimization method: `solution.method_description`.

A solver can solve several problems, and a problem can be solved several times.

### Thread safety

Some subproblem solvers of Uno (BQPD, MUMPS) have global state, so all the calls to the C API are serialized by a global lock: solves running in several threads are carried out one after the other. Each solver has its own logger stream, so the output of solvers used from different threads does not get mixed up. `Problem` and `Solver` are neither `Send` nor `Sync`: create them on the thread that uses them.

The lock is reentrant on the solving thread, so the closures may use the API (e.g. build and drop another `Problem`), with two exceptions:

- a solve cannot be started from a callback (`UnoError::SolveInProgress`);
- a thread spawned by a closure must not use the API while the closure waits for it (e.g. joins it, or a parallel iterator): this deadlocks.

### Regenerating the raw bindings

`uno-solver-sys/src/ffi.rs` is generated from the C header with [bindgen](https://github.com/rust-lang/rust-bindgen), and must not be modified manually. After a change of `Uno_C_API.h`, regenerate it with:
```bash
cargo install bindgen-cli --version 0.73.2 --locked  # requires libclang
cd interfaces/Rust/uno-solver-sys
./generate_bindings.sh
```
The CI checks that the bindings are up to date.
