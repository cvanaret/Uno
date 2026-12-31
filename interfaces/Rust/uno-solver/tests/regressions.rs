// Regression tests for the safe (closure-based) API. Each test exposed a bug of the initial implementation.

use uno_solver::{EvaluationContext, OptimizeErrorKind, Problem, ProblemType, Sense, Solver, Triangle, UnoError};

fn rosenbrock_objective(x: &[f64], _context: &mut EvaluationContext) -> f64 {
    100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2)
}

fn rosenbrock_gradient(x: &[f64], g: &mut [f64], _context: &mut EvaluationContext) {
    g[0] = -400.0 * x[0] * (x[1] - x[0] * x[0]) - 2.0 * (1.0 - x[0]);
    g[1] = 200.0 * (x[1] - x[0] * x[0]);
}

fn quiet_solver<'a>() -> Solver<'a> {
    let mut solver = Solver::new();
    solver.set_preset("ipopt").unwrap().set_option("logger", "SILENT").unwrap();
    solver
}

// Uno passes a null multiplier pointer when the model has no constraint. The Hessian trampoline built a slice from
// it with std::slice::from_raw_parts, which is undefined behavior (and aborts in debug builds).
#[test]
fn unconstrained_problem_with_exact_hessian() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem.set_objective(Sense::Minimize, rosenbrock_objective, rosenbrock_gradient).unwrap();
    problem
        .set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, h, _context| {
            assert!(y.is_empty());
            h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
            h[1] = rho * (-400.0 * x[0]);
            h[2] = rho * 200.0;
        })
        .unwrap();
    problem.set_initial_primal_iterate(&[-1.2, 1.0]).unwrap();
    let mut solver = quiet_solver();
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert!((solution.primals[0] - 1.0).abs() < 1e-6);
    assert!((solution.primals[1] - 1.0).abs() < 1e-6);
    assert!(solution.constraint_duals.is_empty());
}

// The C API does not check the sparsity indices: Uno writes out of bounds. The safe API must reject them.
#[test]
fn out_of_range_jacobian_index_is_rejected() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    let result = problem.set_constraints(
        |x, c, _context| c[0] = x[0] + x[1],
        &[1.0],
        &[1.0],
        &[0, 7], // there is a single constraint
        &[0, 1],
        |_x, j, _context| j.copy_from_slice(&[1.0, 1.0]),
    );
    assert!(matches!(result, Err(UnoError::InvalidArgument(_))), "an out-of-range Jacobian row index was accepted");
    assert_eq!(problem.number_constraints(), 0);
}

#[test]
fn out_of_range_hessian_index_is_rejected() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    let result = problem.set_lagrangian_hessian(Triangle::Lower, &[5], &[0], |_x, _rho, _y, h, _context| h[0] = 1.0);
    assert!(matches!(result, Err(UnoError::InvalidArgument(_))), "an out-of-range Hessian index was accepted");
}

// Uno reads "number_constraints" values from the pointer: a shorter slice was read out of bounds.
#[test]
fn initial_dual_iterate_of_wrong_length_is_rejected() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_constraints(
            |x, c, _context| c.copy_from_slice(x),
            &[0.0, 0.0],
            &[1.0, 1.0],
            &[0, 1],
            &[0, 1],
            |_x, j, _context| j.copy_from_slice(&[1.0, 1.0]),
        )
        .unwrap();
    assert!(matches!(problem.set_initial_dual_iterate(&[1.0]), Err(UnoError::InvalidArgument(_))));
    assert!(problem.set_initial_dual_iterate(&[1.0, 2.0]).is_ok());
}

// A panic in a closure unwound into the C++ code: since Rust 1.81, this aborts the process. It must be propagated
// to the caller of solve instead.
#[test]
fn panic_in_callback_is_propagated() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(Sense::Minimize, |_x: &[f64], _context| -> f64 { panic!("user panic") }, rosenbrock_gradient)
        .unwrap();
    let mut solver = quiet_solver();
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| solver.solve(&mut problem)));
    let payload = result.expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"user panic"));
}

// uno_optimize fails on a model without objective and constraints: there is no result. The default values of the
// solution (optimization status 0 = UNO_SUCCESS) were returned as if the optimization succeeded.
#[test]
fn failed_optimization_is_not_reported_as_success() {
    let mut problem = Problem::new(ProblemType::Nonlinear, &[0.0], &[1.0]).unwrap();
    let mut solver = quiet_solver();
    assert_eq!(solver.solve(&mut problem), Err(UnoError::Optimize(OptimizeErrorKind::InvalidModel)));
}

// With an empty pattern, uno_set_lagrangian_hessian used to set the problem type to LINEAR for good: a Hessian set
// afterwards was silently ignored (zero Hessian), so an empty pattern was rejected. The C API no longer changes the
// problem type: an empty pattern (the zero matrix) is accepted, and a Hessian set afterwards is used.
#[test]
fn hessian_set_after_an_empty_pattern_is_used() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem.set_objective(Sense::Minimize, rosenbrock_objective, rosenbrock_gradient).unwrap();
    problem.set_lagrangian_hessian(Triangle::Lower, &[], &[], |_x, _rho, _y, _h, _context| {}).unwrap();
    problem
        .set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, _y, h, _context| {
            h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
            h[1] = rho * (-400.0 * x[0]);
            h[2] = rho * 200.0;
        })
        .unwrap();
    problem.set_initial_primal_iterate(&[-1.2, 1.0]).unwrap();
    let mut solver = quiet_solver();
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert!(solution.hessian_evaluations > 0);
    assert!((solution.primals[0] - 1.0).abs() < 1e-6 && (solution.primals[1] - 1.0).abs() < 1e-6);
}

// set_constraints called twice with a different number of constraints
#[test]
fn constraints_can_be_replaced() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem.set_objective(Sense::Minimize, rosenbrock_objective, rosenbrock_gradient).unwrap();
    problem
        .set_constraints(
            |x, c, _context| c.copy_from_slice(x),
            &[0.0, 0.0],
            &[1.0, 1.0],
            &[0, 1],
            &[0, 1],
            |_x, j, _context| j.fill(1.0),
        )
        .unwrap();
    assert_eq!(problem.number_constraints(), 2);
    // x0 + x1 <= 1
    problem
        .set_constraints(
            |x, c, _context| c[0] = x[0] + x[1],
            &[f64::NEG_INFINITY],
            &[1.0],
            &[0, 0],
            &[0, 1],
            |_x, j, _context| j.fill(1.0),
        )
        .unwrap();
    assert_eq!(problem.number_constraints(), 1);
    let solution = quiet_solver().solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_eq!(solution.constraint_duals.len(), 1);
    assert_eq!(solution.constraint_values.len(), 1);
    assert!(solution.constraint_values[0] <= 1.0 + 1e-8);
}

// an evaluation failure in the middle of a solve: Uno backtracks and converges
#[test]
fn evaluation_failure_during_the_solve_is_recovered() {
    let evaluations = std::cell::Cell::new(0);
    let failures = std::cell::Cell::new(0);
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, context| {
                evaluations.set(evaluations.get() + 1);
                // the 2nd and 3rd evaluations (trial points) fail
                if (2..=3).contains(&evaluations.get()) {
                    failures.set(failures.get() + 1);
                    Err(uno_solver::EvaluationError::Failed)
                } else {
                    Ok(rosenbrock_objective(x, context))
                }
            },
            rosenbrock_gradient,
        )
        .unwrap()
        .set_initial_primal_iterate(&[-1.2, 1.0])
        .unwrap();
    let solution = quiet_solver().solve(&mut problem).unwrap();
    assert_eq!(failures.get(), 2);
    assert!(solution.is_optimal(), "{solution:?}");
    assert!((solution.primals[0] - 1.0).abs() < 1e-5 && (solution.primals[1] - 1.0).abs() < 1e-5);
}
