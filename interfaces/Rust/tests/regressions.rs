// Regression tests for the safe (closure-based) API. Each test exposes a bug of the initial implementation.
// Most of them abort the test process or exhibit undefined behavior before the fix, so they are run one at a time:
// cargo test --test regressions -- --test-threads=1

use uno_rs::{
    uno_int, Problem, Solver, UNO_LOWER_TRIANGLE, UNO_MINIMIZE, UNO_SUCCESS, UNO_ZERO_BASED_INDEXING,
};

fn rosenbrock_objective(x: &[f64], obj: &mut f64) -> Result<(), ()> {
    *obj = 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2);
    Ok(())
}

fn rosenbrock_gradient(x: &[f64], g: &mut [f64]) -> Result<(), ()> {
    g[0] = -400.0 * x[0] * (x[1] - x[0] * x[0]) - 2.0 * (1.0 - x[0]);
    g[1] = 200.0 * (x[1] - x[0] * x[0]);
    Ok(())
}

fn quiet_solver() -> Solver {
    let solver = Solver::new();
    assert!(solver.set_preset("ipopt"));
    assert!(solver.set_string_option("logger", "SILENT"));
    solver
}

// Uno passes a null multiplier pointer when the model has no constraint. The Hessian trampoline built a slice from
// it with std::slice::from_raw_parts, which is undefined behavior (and aborts in debug builds).
#[test]
fn unconstrained_problem_with_exact_hessian() {
    let inf = f64::INFINITY;
    let mut problem = Problem::new("NLP", &[-inf, -inf], &[inf, inf], UNO_ZERO_BASED_INDEXING).unwrap();
    problem.set_objective(UNO_MINIMIZE, rosenbrock_objective, rosenbrock_gradient).unwrap();
    let rows: [uno_int; 3] = [0, 1, 1];
    let columns: [uno_int; 3] = [0, 0, 1];
    problem
        .set_lagrangian_hessian(UNO_LOWER_TRIANGLE, &rows, &columns, |x, rho, _y, h| {
            h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
            h[1] = rho * (-400.0 * x[0]);
            h[2] = rho * 200.0;
            Ok(())
        })
        .unwrap();
    problem.set_initial_primal_iterate(&[-1.2, 1.0]).unwrap();
    let solver = quiet_solver();
    assert!(solver.set_string_option("hessian_model", "exact"));
    let solution = solver.solve(&problem);
    assert_eq!(solution.optimization_status, UNO_SUCCESS);
    assert!((solution.primals[0] - 1.0).abs() < 1e-6);
    assert!((solution.primals[1] - 1.0).abs() < 1e-6);
}

// The C API does not check the sparsity indices: Uno writes out of bounds. The safe API must reject them.
#[test]
fn out_of_range_jacobian_index_is_rejected() {
    let inf = f64::INFINITY;
    let mut problem = Problem::new("NLP", &[-inf, -inf], &[inf, inf], UNO_ZERO_BASED_INDEXING).unwrap();
    let rows: [uno_int; 2] = [0, 7]; // there is a single constraint
    let columns: [uno_int; 2] = [0, 1];
    let result = problem.set_constraints(
        |x, c| {
            c[0] = x[0] + x[1];
            Ok(())
        },
        &[1.0],
        &[1.0],
        &rows,
        &columns,
        |_x, j| {
            j[0] = 1.0;
            j[1] = 1.0;
            Ok(())
        },
    );
    assert!(result.is_err(), "an out-of-range Jacobian row index was accepted");
}

#[test]
fn out_of_range_hessian_index_is_rejected() {
    let inf = f64::INFINITY;
    let mut problem = Problem::new("NLP", &[-inf, -inf], &[inf, inf], UNO_ZERO_BASED_INDEXING).unwrap();
    let rows: [uno_int; 1] = [5];
    let columns: [uno_int; 1] = [0];
    let result = problem.set_lagrangian_hessian(UNO_LOWER_TRIANGLE, &rows, &columns, |_x, _rho, _y, h| {
        h[0] = 1.0;
        Ok(())
    });
    assert!(result.is_err(), "an out-of-range Hessian index was accepted");
}

// Uno reads "number_constraints" values from the pointer: a shorter slice was read out of bounds.
#[test]
fn initial_dual_iterate_of_wrong_length_is_rejected() {
    let inf = f64::INFINITY;
    let mut problem = Problem::new("NLP", &[-inf, -inf], &[inf, inf], UNO_ZERO_BASED_INDEXING).unwrap();
    let rows: [uno_int; 4] = [0, 0, 1, 1];
    let columns: [uno_int; 4] = [0, 1, 0, 1];
    problem
        .set_constraints(
            |x, c| {
                c[0] = x[0];
                c[1] = x[1];
                Ok(())
            },
            &[0.0, 0.0],
            &[1.0, 1.0],
            &rows,
            &columns,
            |_x, j| {
                j.copy_from_slice(&[1.0, 0.0, 0.0, 1.0]);
                Ok(())
            },
        )
        .unwrap();
    // capacity > length, so that the out-of-bounds read stays inside the allocation
    let mut y0 = Vec::with_capacity(8);
    y0.push(1.0);
    assert!(problem.set_initial_dual_iterate(&y0).is_err(), "a dual iterate of wrong length was accepted");
}

// A panic in a closure unwound into the C++ code: since Rust 1.81, this aborts the process. It must be propagated
// to the caller of solve instead.
#[test]
fn panic_in_callback_is_propagated() {
    let inf = f64::INFINITY;
    let mut problem = Problem::new("NLP", &[-inf, -inf], &[inf, inf], UNO_ZERO_BASED_INDEXING).unwrap();
    problem
        .set_objective(UNO_MINIMIZE, |_x, _obj| panic!("user panic"), rosenbrock_gradient)
        .unwrap();
    let solver = quiet_solver();
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        solver.solve(&problem);
    }));
    let payload = result.expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"user panic"));
}

// uno_optimize fails on a model without objective and constraints: there is no result. The default values of the
// solution (optimization status 0 = UNO_SUCCESS) were returned as if the optimization succeeded.
#[test]
fn failed_optimization_is_not_reported_as_success() {
    let problem = Problem::new("NLP", &[0.0], &[1.0], UNO_ZERO_BASED_INDEXING).unwrap();
    let solver = quiet_solver();
    let solution = solver.solve(&problem);
    assert_ne!(solution.optimization_status, UNO_SUCCESS, "a failed optimization was reported as a success");
}
