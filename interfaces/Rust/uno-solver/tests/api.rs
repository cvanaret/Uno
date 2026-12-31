// Tests of the safe API: solves, closures, errors and options.

use std::cell::Cell;
use std::sync::{Arc, Mutex};

use uno_solver::{
    available_options, EvaluationContext, EvaluationError, LagrangianSignConvention, OptimizationStatus,
    OptionErrorKind, OptionType, Problem, ProblemType, Sense, SolutionStatus, Solver, Triangle, UnoError,
};

const INF: f64 = f64::INFINITY;

fn quiet_solver<'a>(preset: &str) -> Solver<'a> {
    let mut solver = Solver::new();
    solver.set_preset(preset).unwrap().set_option("logger", "SILENT").unwrap();
    solver
}

fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(actual.len(), expected.len());
    for (a, e) in actual.iter().zip(expected) {
        assert!((a - e).abs() <= tolerance, "{actual:?} != {expected:?}");
    }
}

// HS015, with the multipliers of the Lagrangian Hessian following the sign convention
fn hs015<'a>(convention: LagrangianSignConvention, exact_hessian: bool) -> Problem<'a> {
    let mut problem = Problem::new(ProblemType::Nonlinear, &[-INF, -INF], &[0.5, INF]).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
            |x, g, _context| {
                g[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
                g[1] = 200.0 * (x[1] - x[0] * x[0]);
            },
        )
        .unwrap()
        .set_constraints(
            |x, c, _context| {
                c[0] = x[0] * x[1];
                c[1] = x[0] + x[1] * x[1];
            },
            &[1.0, 0.0],
            &[INF, INF],
            &[0, 1, 0, 1],
            &[0, 0, 1, 1],
            |x, j, _context| j.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]),
        )
        .unwrap()
        .set_lagrangian_sign_convention(convention)
        .unwrap()
        .set_initial_primal_iterate(&[-2.0, 1.0])
        .unwrap();
    if exact_hessian {
        // the constraint part of the Hessian is -y (negative convention) or +y (positive convention)
        let sign = if convention == LagrangianSignConvention::Negative { -1.0 } else { 1.0 };
        problem
            .set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], move |x, rho, y, h, _context| {
                h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
                h[1] = -400.0 * rho * x[0] + sign * y[0];
                h[2] = 200.0 * rho + sign * 2.0 * y[1];
            })
            .unwrap();
    }
    problem
}

// ── solves ───────────────────────────────────────────────────────────────

#[test]
fn hs015_exact_hessian() {
    let mut problem = hs015(LagrangianSignConvention::Negative, true);
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::Success);
    assert_eq!(solution.solution_status, SolutionStatus::FeasibleKktPoint);
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
    assert!((solution.objective - 306.5).abs() < 1e-4, "{}", solution.objective);
    assert_close(&solution.constraint_values, &[1.0, 4.5], 1e-6);
    assert_eq!(solution.lower_bound_duals.len(), 2);
    assert_eq!(solution.upper_bound_duals.len(), 2);
    // stationarity of L = f - yᵀc - zᵀx (z = lower + upper bound duals): ∇f(x) - J(x)ᵀy - z = 0
    let (x, y) = (&solution.primals, &solution.constraint_duals);
    let gradient = [400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0, 200.0 * (x[1] - x[0] * x[0])];
    let jacobian_transposed_y = [x[1] * y[0] + y[1], x[0] * y[0] + 2.0 * x[1] * y[1]];
    for i in 0..2 {
        let z = solution.lower_bound_duals[i] + solution.upper_bound_duals[i];
        assert!((gradient[i] - jacobian_transposed_y[i] - z).abs() < 1e-5, "stationarity violated");
    }
    // only the first constraint (x0 x1 >= 1) is active, with a nonnegative multiplier
    assert!(y[0] > 0.0 && y[1].abs() < 1e-6);
    assert!(solution.primal_feasibility < 1e-8 && solution.stationarity < 1e-6);
    assert!(solution.iterations > 0 && solution.wall_clock_time >= 0.0);
    assert!(solution.objective_evaluations > 0 && solution.objective_gradient_evaluations > 0);
    assert!(solution.constraint_evaluations > 0 && solution.jacobian_evaluations > 0);
    assert!(solution.hessian_evaluations > 0);
    assert!(solution.method_description.contains("exact Hessian"), "{}", solution.method_description);
    assert_eq!(solver.get_string_option("hessian_model").unwrap(), "exact");
}

#[test]
fn hs015_lbfgs() {
    let mut problem = hs015(LagrangianSignConvention::Negative, false);
    let mut solver = quiet_solver("ipopt");
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
    assert_eq!(solution.hessian_evaluations, 0);
    // the Hessian model picked by Uno
    assert_eq!(solver.get_string_option("hessian_model").unwrap(), "LBFGS");
}

#[test]
fn hs015_filtersqp() {
    let mut problem = hs015(LagrangianSignConvention::Negative, true);
    let mut solver = quiet_solver("filtersqp");
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
}

#[test]
fn sign_convention_flips_the_constraint_duals() {
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap();
    let negative = solver.solve(&mut hs015(LagrangianSignConvention::Negative, true)).unwrap();
    let positive = solver.solve(&mut hs015(LagrangianSignConvention::Positive, true)).unwrap();
    assert!(negative.is_optimal() && positive.is_optimal());
    assert_close(&positive.primals, &negative.primals, 1e-8);
    let flipped: Vec<f64> = negative.constraint_duals.iter().map(|y| -y).collect();
    assert_close(&positive.constraint_duals, &flipped, 1e-8);
}

#[test]
fn maximization() {
    // max 5 - (x0 - 1)^2 - (x1 + 2)^2
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(
            Sense::Maximize,
            |x, _context| 5.0 - (x[0] - 1.0).powi(2) - (x[1] + 2.0).powi(2),
            |x, g, _context| {
                g[0] = -2.0 * (x[0] - 1.0);
                g[1] = -2.0 * (x[1] + 2.0);
            },
        )
        .unwrap()
        .set_lagrangian_hessian(Triangle::Lower, &[0, 1], &[0, 1], |_x, rho, _y, h, _context| {
            h[0] = -2.0 * rho;
            h[1] = -2.0 * rho;
        })
        .unwrap();
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[1.0, -2.0], 1e-6);
    // the objective value is that of the original (maximized) objective
    assert!((solution.objective - 5.0).abs() < 1e-8, "{}", solution.objective);
}

#[test]
fn equality_constraint_and_upper_triangle() {
    // HS006: min (1 - x0)^2 s.t. 10 (x1 - x0^2) = 0. Solution: (1, 1)
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| (1.0 - x[0]).powi(2),
            |x, g, _context| {
                g[0] = -2.0 * (1.0 - x[0]);
                g[1] = 0.0;
            },
        )
        .unwrap()
        .set_constraints(
            |x, c, _context| c[0] = 10.0 * (x[1] - x[0] * x[0]),
            &[0.0],
            &[0.0],
            &[0, 0],
            &[0, 1],
            |x, j, _context| {
                j[0] = -20.0 * x[0];
                j[1] = 10.0;
            },
        )
        .unwrap()
        // a single (diagonal) entry, given as the upper triangle
        .set_lagrangian_hessian(Triangle::Upper, &[0], &[0], |_x, rho, y, h, _context| h[0] = 2.0 * rho + 20.0 * y[0])
        .unwrap()
        .set_initial_primal_iterate(&[-1.2, 1.0])
        .unwrap();
    let mut solver = quiet_solver("filtersqp");
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert_close(&solution.primals, &[1.0, 1.0], 1e-6);
    assert!(solution.constraint_values[0].abs() < 1e-8);
}

#[test]
fn hessian_operator_without_hessian_matrix() {
    // HS015 with Hessian-vector products only (used by BQPD in filtersqp)
    // borrowed by the problem: declared before it
    let products = Cell::new(0);
    let mut problem = hs015(LagrangianSignConvention::Negative, false);
    problem
        .set_lagrangian_hessian_operator(|x, rho, y, v, result, _context| {
            products.set(products.get() + 1);
            let h00 = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
            let h10 = -400.0 * rho * x[0] - y[0];
            let h11 = 200.0 * rho - 2.0 * y[1];
            result[0] = h00 * v[0] + h10 * v[1];
            result[1] = h10 * v[0] + h11 * v[1];
        })
        .unwrap();
    let mut solver = quiet_solver("filtersqp");
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
    assert!(products.get() > 0, "the Hessian operator was not used");
}

#[test]
fn linear_problem() {
    // min -x0 - x1 s.t. x0 + 2 x1 <= 4, 3 x0 + x1 <= 6, x >= 0. Solution: (1.6, 1.2)
    let mut problem = Problem::new(ProblemType::Linear, &[0.0, 0.0], &[INF, INF]).unwrap();
    problem
        .set_objective(Sense::Minimize, |x, _context| -x[0] - x[1], |_x, g, _context| g.copy_from_slice(&[-1.0, -1.0]))
        .unwrap()
        .set_constraints(
            |x, c, _context| {
                c[0] = x[0] + 2.0 * x[1];
                c[1] = 3.0 * x[0] + x[1];
            },
            &[-INF, -INF],
            &[4.0, 6.0],
            &[0, 0, 1, 1],
            &[0, 1, 0, 1],
            |_x, j, _context| j.copy_from_slice(&[1.0, 2.0, 3.0, 1.0]),
        )
        .unwrap();
    let mut solver = quiet_solver("filtersqp");
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert_close(&solution.primals, &[1.6, 1.2], 1e-6);
}

#[test]
fn infeasible_problem() {
    // x0 >= 1 and x0 <= 0 (as two constraints)
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(Sense::Minimize, |x, _context| x[0] * x[0], |x, g, _context| g[0] = 2.0 * x[0])
        .unwrap()
        .set_constraints(
            |x, c, _context| c.copy_from_slice(&[x[0], x[0]]),
            &[1.0, -INF],
            &[INF, 0.0],
            &[0, 1],
            &[0, 0],
            |_x, j, _context| j.copy_from_slice(&[1.0, 1.0]),
        )
        .unwrap()
        .set_lagrangian_hessian(Triangle::Lower, &[0], &[0], |_x, rho, _y, h, _context| h[0] = 2.0 * rho)
        .unwrap();
    let mut solver = quiet_solver("filtersqp");
    let solution = solver.solve(&mut problem).unwrap();
    assert_eq!(solution.solution_status, SolutionStatus::InfeasibleStationaryPoint, "{solution:?}");
    assert!(!solution.is_optimal());
}

#[test]
fn iteration_limit() {
    let mut problem = hs015(LagrangianSignConvention::Negative, true);
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap().set_option("max_iterations", 2).unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::IterationLimit);
    assert!(!solution.is_optimal());
}

#[test]
fn solver_and_problem_are_reusable() {
    let mut solver = quiet_solver("ipopt");
    let mut first = hs015(LagrangianSignConvention::Negative, false);
    let mut second = hs015(LagrangianSignConvention::Negative, false);
    second.set_initial_primal_iterate(&[0.4, 3.0]).unwrap();
    for problem in [&mut first, &mut second] {
        let solution = solver.solve(problem).unwrap();
        assert!(solution.is_optimal());
        assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
    }
    let solution = solver.solve(&mut first).unwrap();
    assert!(solution.is_optimal());
    // the same problem with another solver
    let solution = quiet_solver("filtersqp").solve(&mut first).unwrap();
    assert!(solution.is_optimal());
}

// ── closures ─────────────────────────────────────────────────────────────

#[test]
fn closures_borrow_their_environment() {
    // least squares: fit y = a t + b to borrowed data, and count the evaluations in a borrowed Cell
    let t = vec![0.0, 1.0, 2.0, 3.0];
    let y = vec![1.0, 3.0, 5.0, 7.0];
    let evaluations = Cell::new(0);
    let residuals = |p: &[f64]| -> Vec<f64> { t.iter().zip(&y).map(|(ti, yi)| p[0] * ti + p[1] - yi).collect() };
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |p, _context| {
                evaluations.set(evaluations.get() + 1);
                0.5 * residuals(p).iter().map(|r| r * r).sum::<f64>()
            },
            |p, g, _context| {
                let r = residuals(p);
                g[0] = r.iter().zip(&t).map(|(r, ti)| r * ti).sum();
                g[1] = r.iter().sum();
            },
        )
        .unwrap();
    let solution = quiet_solver("ipopt").solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[2.0, 1.0], 1e-6);
    assert_eq!(evaluations.get(), solution.objective_evaluations);
}

#[test]
fn fallible_closures_and_function_items() {
    fn objective(x: &[f64], _context: &mut EvaluationContext) -> Result<f64, EvaluationError> {
        if x[0] <= 0.0 {
            Err(EvaluationError::Failed)
        } else {
            Ok(x[0] - x[0].ln())
        }
    }
    fn gradient(x: &[f64], g: &mut [f64], _context: &mut EvaluationContext) -> Result<(), EvaluationError> {
        if x[0] <= 0.0 {
            return Err(EvaluationError::Failed);
        }
        g[0] = 1.0 - 1.0 / x[0];
        Ok(())
    }
    // min x - ln(x): solution x = 1. A long first step leaves the domain
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(Sense::Minimize, objective, gradient)
        .unwrap()
        .set_lagrangian_hessian(Triangle::Lower, &[0], &[0], |x, rho, _y, h, _context| -> Result<(), EvaluationError> {
            if x[0] <= 0.0 {
                return Err(EvaluationError::Failed);
            }
            h[0] = rho / (x[0] * x[0]);
            Ok(())
        })
        .unwrap()
        .set_initial_primal_iterate(&[3.0])
        .unwrap();
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert_close(&solution.primals, &[1.0], 1e-6);
}

#[test]
fn evaluation_failure_at_the_initial_point() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |_x, _context| Err(EvaluationError::Failed),
            |_x, _g, _context| Err(EvaluationError::Failed),
        )
        .unwrap();
    let solution = quiet_solver("ipopt").solve(&mut problem).unwrap();
    assert!(!solution.is_optimal());
    assert_ne!(solution.optimization_status, OptimizationStatus::Success, "{solution:?}");
}

#[test]
fn closure_requests_termination() {
    let evaluations = Cell::new(0);
    let mut problem = hs015(LagrangianSignConvention::Negative, false);
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| {
                evaluations.set(evaluations.get() + 1);
                if evaluations.get() > 3 {
                    Err(EvaluationError::Terminate)
                } else {
                    Ok(100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2))
                }
            },
            |x, g, _context| {
                g[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
                g[1] = 200.0 * (x[1] - x[0] * x[0]);
            },
        )
        .unwrap();
    let solution = quiet_solver("ipopt").solve(&mut problem).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::UserTermination);
    assert_eq!(evaluations.get(), 4);
}

#[test]
fn panics_in_other_closures_are_propagated() {
    for closure in ["gradient", "constraints", "jacobian", "hessian"] {
        let mut problem = hs015(LagrangianSignConvention::Negative, false);
        let panicking = move |name: &str| {
            if name == closure {
                panic!("panic in {name}");
            }
        };
        problem
            .set_objective(
                Sense::Minimize,
                |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
                move |x, g, _context| {
                    panicking("gradient");
                    g[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
                    g[1] = 200.0 * (x[1] - x[0] * x[0]);
                },
            )
            .unwrap()
            .set_constraints(
                move |x, c, _context| {
                    panicking("constraints");
                    c[0] = x[0] * x[1];
                    c[1] = x[0] + x[1] * x[1];
                },
                &[1.0, 0.0],
                &[INF, INF],
                &[0, 1, 0, 1],
                &[0, 0, 1, 1],
                move |x, j, _context| {
                    panicking("jacobian");
                    j.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]);
                },
            )
            .unwrap()
            .set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], move |x, rho, y, h, _context| {
                panicking("hessian");
                h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
                h[1] = -400.0 * rho * x[0] - y[0];
                h[2] = 200.0 * rho - 2.0 * y[1];
            })
            .unwrap();
        let mut solver = quiet_solver("ipopt");
        solver.set_option("hessian_model", "exact").unwrap();
        let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| solver.solve(&mut problem)))
            .expect_err("the panic was not propagated");
        assert_eq!(payload.downcast_ref::<String>().map(String::as_str), Some(format!("panic in {closure}").as_str()));
    }
}

#[test]
fn problem_is_reusable_after_a_panic() {
    let panic_once = Cell::new(true);
    let mut problem = hs015(LagrangianSignConvention::Negative, false);
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| {
                if panic_once.replace(false) {
                    panic!("first evaluation");
                }
                100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2)
            },
            |x, g, _context| {
                g[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
                g[1] = 200.0 * (x[1] - x[0] * x[0]);
            },
        )
        .unwrap();
    let mut solver = quiet_solver("ipopt");
    assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| solver.solve(&mut problem))).is_err());
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
}

// ── solver callbacks ─────────────────────────────────────────────────────

#[test]
fn notify_and_termination_callbacks() {
    let notifications = Arc::new(Mutex::new(Vec::new()));
    let mut solver = quiet_solver("ipopt");
    let recorded = Arc::clone(&notifications);
    solver
        .set_notify_callback(move |iterate| {
            assert_eq!(iterate.primals.len(), 2);
            assert_eq!(iterate.lower_bound_multipliers.len(), 2);
            assert_eq!(iterate.upper_bound_multipliers.len(), 2);
            assert_eq!(iterate.constraint_multipliers.len(), 2);
            recorded.lock().unwrap().push(iterate.primals.to_vec());
        })
        .unwrap();
    // without termination: the full solve
    let solution = solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap();
    assert!(solution.is_optimal());
    let full = notifications.lock().unwrap().len();
    assert!(full > 3);

    // stop after the third acceptable iterate
    notifications.lock().unwrap().clear();
    let mut calls = 0;
    solver
        .set_termination_callback(move |_iterate| {
            calls += 1;
            calls >= 3
        })
        .unwrap();
    let solution = solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::UserTermination);
    assert_eq!(notifications.lock().unwrap().len(), 3);

    // without callbacks
    solver.clear_callbacks().unwrap();
    notifications.lock().unwrap().clear();
    let solution = solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap();
    assert!(solution.is_optimal());
    assert!(notifications.lock().unwrap().is_empty());
}

#[test]
fn notify_callback_of_unconstrained_problem() {
    // empty constraint multipliers (null pointer in C)
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(Sense::Minimize, |x, _context| (x[0] - 3.0).powi(2), |x, g, _context| g[0] = 2.0 * (x[0] - 3.0))
        .unwrap();
    let mut solver = quiet_solver("ipopt");
    solver
        .set_notify_callback(|iterate| assert!(iterate.constraint_multipliers.is_empty()))
        .unwrap()
        .set_termination_callback(|iterate| {
            assert!(iterate.constraint_multipliers.is_empty());
            false
        })
        .unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[3.0], 1e-6);
}

#[test]
fn panics_in_solver_callbacks_are_propagated() {
    let mut solver = quiet_solver("ipopt");
    solver.set_notify_callback(|_iterate| panic!("panic in notify")).unwrap();
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        solver.solve(&mut hs015(LagrangianSignConvention::Negative, false))
    }))
    .expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"panic in notify"));

    let mut solver = quiet_solver("ipopt");
    solver.set_termination_callback(|_iterate| panic!("panic in termination")).unwrap();
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        solver.solve(&mut hs015(LagrangianSignConvention::Negative, false))
    }))
    .expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"panic in termination"));
}

// ── reentrancy and threads ───────────────────────────────────────────────

#[test]
fn solve_from_a_callback_is_rejected() {
    let inner_result = Cell::new(None);
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| {
                if inner_result.get().is_none() {
                    // the API can be used from a callback (the lock is reentrant)...
                    let mut inner = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
                    inner
                        .set_objective(Sense::Minimize, |x, _context| x[0] * x[0], |x, g, _context| g[0] = 2.0 * x[0])
                        .unwrap();
                    // ...but not to solve
                    inner_result.set(Some(Solver::new().solve(&mut inner) == Err(UnoError::SolveInProgress)));
                }
                (x[0] - 1.0).powi(2)
            },
            |x, g, _context| g[0] = 2.0 * (x[0] - 1.0),
        )
        .unwrap();
    let solution = quiet_solver("ipopt").solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_eq!(inner_result.get(), Some(true));
}

#[test]
fn concurrent_solves() {
    let handles: Vec<_> = (0..4)
        .map(|_| {
            std::thread::spawn(|| {
                let mut solver = quiet_solver("ipopt");
                (0..3)
                    .map(|_| solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap())
                    .all(|solution| solution.is_optimal() && (solution.primals[0] - 0.5).abs() < 1e-6)
            })
        })
        .collect();
    for handle in handles {
        assert!(handle.join().unwrap());
    }
}

// ── model errors ─────────────────────────────────────────────────────────

#[test]
fn invalid_model_arguments() {
    let invalid = |result: Result<_, UnoError>| matches!(result, Err(UnoError::InvalidArgument(_)));
    assert!(invalid(Problem::new(ProblemType::Nonlinear, &[], &[]).map(|_| ())));
    assert!(invalid(Problem::new(ProblemType::Nonlinear, &[0.0, 0.0], &[1.0]).map(|_| ())));
    assert!(invalid(Problem::unbounded(ProblemType::Nonlinear, 0).map(|_| ())));

    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    let constraints = |x: &[f64], c: &mut [f64], _context: &mut EvaluationContext| c[0] = x[0];
    let jacobian = |_x: &[f64], j: &mut [f64], _context: &mut EvaluationContext| j[0] = 1.0;
    // no constraint
    assert!(invalid(problem.set_constraints(constraints, &[], &[], &[], &[], jacobian).map(|_| ())));
    // bounds of different lengths
    assert!(invalid(problem.set_constraints(constraints, &[0.0], &[1.0, 2.0], &[0], &[0], jacobian).map(|_| ())));
    // row and column indices of different lengths
    assert!(invalid(problem.set_constraints(constraints, &[0.0], &[1.0], &[0, 0], &[0], jacobian).map(|_| ())));
    // column index out of range
    assert!(invalid(problem.set_constraints(constraints, &[0.0], &[1.0], &[0], &[2], jacobian).map(|_| ())));
    assert_eq!(problem.number_constraints(), 0);
    problem.set_constraints(constraints, &[0.0], &[1.0], &[0], &[0], jacobian).unwrap();
    assert_eq!(problem.number_constraints(), 1);

    let hessian = |_x: &[f64], _rho: f64, _y: &[f64], h: &mut [f64], _context: &mut EvaluationContext| h.fill(1.0);
    // an entry in the other triangle is mirrored, but not given with its mirror (both triangles)
    assert!(problem.set_lagrangian_hessian(Triangle::Lower, &[0], &[1], hessian).is_ok());
    assert!(problem.set_lagrangian_hessian(Triangle::Upper, &[1], &[0], hessian).is_ok());
    assert!(invalid(problem.set_lagrangian_hessian(Triangle::Lower, &[1, 0], &[0, 1], hessian).map(|_| ())));
    assert!(invalid(problem.set_lagrangian_hessian(Triangle::Upper, &[0, 1, 1], &[1, 1, 0], hessian).map(|_| ())));
    // duplicate entries of the same triangle are summed by Uno: accepted
    assert!(problem.set_lagrangian_hessian(Triangle::Upper, &[0, 0], &[1, 1], hessian).is_ok());

    // lengths and indices
    assert!(invalid(problem.set_initial_primal_iterate(&[1.0]).map(|_| ())));
    assert!(invalid(problem.set_initial_dual_iterate(&[1.0, 2.0]).map(|_| ())));
    assert!(invalid(problem.set_initial_primal_component(2, 1.0).map(|_| ())));
    assert!(invalid(problem.set_initial_dual_component(1, 1.0).map(|_| ())));
    assert!(invalid(problem.set_variables_lower_bounds(&[0.0]).map(|_| ())));
    assert!(invalid(problem.set_variables_upper_bounds(&[0.0; 3]).map(|_| ())));
    assert!(invalid(problem.set_variable_lower_bound(2, 0.0).map(|_| ())));
    assert!(invalid(problem.set_variable_upper_bound(usize::MAX, 0.0).map(|_| ())));
    assert!(invalid(problem.set_constraints_lower_bounds(&[]).map(|_| ())));
    assert!(invalid(problem.set_constraints_upper_bounds(&[0.0, 0.0]).map(|_| ())));
    assert!(invalid(problem.set_constraint_lower_bound(1, 0.0).map(|_| ())));
    assert!(invalid(problem.set_constraint_upper_bound(1, 0.0).map(|_| ())));
    assert!(invalid(problem.set_name("a\0b").map(|_| ())));
}

#[test]
fn bound_and_iterate_setters() {
    // min (x0 - 3)^2 + (x1 + 3)^2 + (x2 - 1)^2 with bounds and a constraint x0 + x1 + x2 <= c_U, set one by one
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 3).unwrap();
    problem
        .set_name("bounds")
        .unwrap()
        .set_objective(
            Sense::Minimize,
            |x, _context| (x[0] - 3.0).powi(2) + (x[1] + 3.0).powi(2) + (x[2] - 1.0).powi(2),
            |x, g, _context| g.copy_from_slice(&[2.0 * (x[0] - 3.0), 2.0 * (x[1] + 3.0), 2.0 * (x[2] - 1.0)]),
        )
        .unwrap()
        .set_constraints(
            |x, c, _context| c[0] = x[0] + x[1] + x[2],
            &[-INF],
            &[INF],
            &[0, 0, 0],
            &[0, 1, 2],
            |_x, j, _context| j.fill(1.0),
        )
        .unwrap()
        .set_variables_lower_bounds(&[-INF, -1.0, -INF])
        .unwrap()
        .set_variables_upper_bounds(&[2.0, INF, INF])
        .unwrap()
        .set_variable_lower_bound(2, -10.0)
        .unwrap()
        .set_variable_upper_bound(2, 10.0)
        .unwrap()
        .set_constraints_lower_bounds(&[-5.0])
        .unwrap()
        .set_constraints_upper_bounds(&[5.0])
        .unwrap()
        .set_constraint_upper_bound(0, 0.5)
        .unwrap()
        .set_constraint_lower_bound(0, -0.5)
        .unwrap()
        .set_initial_primal_component(0, 1.0)
        .unwrap()
        .set_initial_dual_component(0, 0.0)
        .unwrap();
    let solution = quiet_solver("ipopt").solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    // x1 = -1 (lower bound active), and (x0, x2) is the projection of (3, 1) onto x0 + x2 = 1.5 (the constraint
    // x0 + x1 + x2 <= 0.5 is active, the upper bound x0 <= 2 is not)
    assert_close(&solution.primals, &[1.75, -1.0, -0.25], 1e-6);
    assert!(solution.lower_bound_duals[1].abs() > 1e-3 && solution.upper_bound_duals[0].abs() < 1e-6);
    assert!((solution.constraint_values[0] - 0.5).abs() < 1e-6);
}

// ── options ──────────────────────────────────────────────────────────────

#[test]
fn options() {
    let mut solver = Solver::new();
    solver
        .set_option("max_iterations", 123)
        .unwrap()
        .set_option("primal_tolerance", 1e-5)
        .unwrap()
        .set_option("print_solution", true)
        .unwrap()
        .set_option("hessian_model", &String::from("exact"))
        .unwrap();
    assert_eq!(solver.get_integer_option("max_iterations").unwrap(), 123);
    assert_eq!(solver.get_double_option("primal_tolerance").unwrap(), 1e-5);
    assert!(solver.get_bool_option("print_solution").unwrap());
    assert_eq!(solver.get_string_option("hessian_model").unwrap(), "exact");

    assert_eq!(solver.option_type("max_iterations"), Some(OptionType::Integer));
    assert_eq!(solver.option_type("primal_tolerance"), Some(OptionType::Double));
    assert_eq!(solver.option_type("print_solution"), Some(OptionType::Bool));
    assert_eq!(solver.option_type("hessian_model"), Some(OptionType::String));
    assert_eq!(solver.option_type("not_an_option"), None);

    let kind = |result: Result<&mut Solver, UnoError>| match result {
        Err(UnoError::Option { kind, .. }) => Some(kind),
        _ => None,
    };
    assert_eq!(kind(solver.set_option("not_an_option", 1)), Some(OptionErrorKind::NotFound));
    assert_eq!(kind(solver.set_option("max_iterations", 1.5)), Some(OptionErrorKind::WrongType));
    assert_eq!(kind(solver.set_option("hessian_model", "not_a_model")), Some(OptionErrorKind::InvalidValue));
    assert_eq!(kind(solver.set_preset("not_a_preset")), Some(OptionErrorKind::InvalidValue));
    assert_eq!(kind(solver.load_option_file("/nonexistent/uno.opt")), Some(OptionErrorKind::InvalidFile));
    assert!(matches!(solver.set_option("max\0iterations", 1), Err(UnoError::InvalidArgument(_))));
    assert!(matches!(
        solver.get_integer_option("primal_tolerance"),
        Err(UnoError::Option { kind: OptionErrorKind::WrongType, .. })
    ));
    // a failed setter leaves the options unchanged
    assert_eq!(solver.get_integer_option("max_iterations").unwrap(), 123);
    assert_eq!(solver.get_string_option("hessian_model").unwrap(), "exact");
}

#[test]
fn option_file() {
    let path = std::env::temp_dir().join(format!("uno_solver_options_{}.opt", std::process::id()));
    std::fs::write(&path, "max_iterations 77\nprimal_tolerance 1e-7\n").unwrap();
    let mut solver = Solver::new();
    solver.load_option_file(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    assert_eq!(solver.get_integer_option("max_iterations").unwrap(), 77);
    assert_eq!(solver.get_double_option("primal_tolerance").unwrap(), 1e-7);
}

// on Unix, the path is passed as is: a file name that is not valid UTF-8 is opened (not a lossy copy of its name)
#[cfg(unix)]
#[test]
fn option_file_with_a_non_utf8_name() {
    use std::os::unix::ffi::OsStrExt;
    // "é" in Latin-1 (0xE9): not valid UTF-8
    let mut name = b"uno_solver_options_\xE9_".to_vec();
    name.extend_from_slice(format!("{}.opt", std::process::id()).as_bytes());
    let path = std::env::temp_dir().join(std::ffi::OsStr::from_bytes(&name));
    assert!(path.to_str().is_none());
    std::fs::write(&path, "max_iterations 78\n").unwrap();
    let mut solver = Solver::new();
    let result = solver.load_option_file(&path).map(|_| ());
    std::fs::remove_file(&path).unwrap();
    result.unwrap();
    assert_eq!(solver.get_integer_option("max_iterations").unwrap(), 78);
}

// an entry of the Hessian given in the other triangle is mirrored: HS015 with the lower triangle declared and its
// off-diagonal entry given as (0, 1)
#[test]
fn hessian_entry_in_the_other_triangle_is_mirrored() {
    let mut problem = hs015(LagrangianSignConvention::Negative, false);
    problem
        .set_lagrangian_hessian(Triangle::Lower, &[0, 0, 1], &[0, 1, 1], |x, rho, y, h, _context| {
            h[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
            h[1] = -400.0 * rho * x[0] - y[0];
            h[2] = 200.0 * rho - 2.0 * y[1];
        })
        .unwrap();
    let mut solver = quiet_solver("ipopt");
    solver.set_option("hessian_model", "exact").unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal(), "{solution:?}");
    assert!(solution.hessian_evaluations > 0);
    assert_close(&solution.primals, &[0.5, 2.0], 1e-6);
}

#[test]
fn available_options_and_their_values() {
    let options = available_options();
    assert!(options.contains(&("max_iterations".to_string(), OptionType::Integer)));
    assert!(options.contains(&("hessian_model".to_string(), OptionType::String)));
    // every option has a type that matches its getter, and a value or none (UNO_STATUS_NOT_SET)
    let solver = Solver::new();
    for (name, option_type) in &options {
        assert_eq!(solver.option_type(name), Some(*option_type), "{name}");
        let status = match option_type {
            OptionType::Integer => solver.get_integer_option(name).map(|_| ()),
            OptionType::Double => solver.get_double_option(name).map(|_| ()),
            OptionType::Bool => solver.get_bool_option(name).map(|_| ()),
            OptionType::String => solver.get_string_option(name).map(|_| ()),
        };
        assert!(
            matches!(status, Ok(()) | Err(UnoError::Option { kind: OptionErrorKind::NotSet, .. })),
            "{name}: {status:?}"
        );
    }
}

#[test]
fn version() {
    let (major, minor, patch) = uno_solver::version();
    assert_eq!(
        (major, minor, patch),
        (
            uno_solver::ffi::UNO_VERSION_MAJOR as uno_solver::uno_int,
            uno_solver::ffi::UNO_VERSION_MINOR as uno_solver::uno_int,
            uno_solver::ffi::UNO_VERSION_PATCH as uno_solver::uno_int
        )
    );
}

// the closures are dropped outside the global lock: their Drop may use the API, even from another thread
#[test]
fn closure_drop_may_use_the_api_from_another_thread() {
    struct UsesApiOnDrop;
    impl Drop for UsesApiOnDrop {
        fn drop(&mut self) {
            std::thread::spawn(|| {
                let mut solver = Solver::new();
                solver.set_option("max_iterations", 5).unwrap();
            })
            .join()
            .unwrap();
        }
    }
    let on_drop = UsesApiOnDrop;
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            move |x, _context| {
                let _ = &on_drop;
                x[0] * x[0]
            },
            |x, g, _context| g[0] = 2.0 * x[0],
        )
        .unwrap();
    let on_drop = UsesApiOnDrop;
    let mut solver = quiet_solver("ipopt");
    solver
        .set_notify_callback(move |_iterate| {
            let _ = &on_drop;
        })
        .unwrap();
    assert!(solver.solve(&mut problem).unwrap().is_optimal());
    drop(problem);
    drop(solver);
}

// a Problem and a Solver created and dropped inside a callback
#[test]
fn problem_and_solver_dropped_inside_a_callback() {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, _context| {
                let mut inner = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
                inner.set_objective(Sense::Minimize, |x, _context| x[0], |_x, g, _context| g[0] = 1.0).unwrap();
                let mut solver = Solver::new();
                solver.set_notify_callback(|_| {}).unwrap();
                drop(inner);
                drop(solver);
                (x[0] - 1.0).powi(2)
            },
            |x, g, _context| g[0] = 2.0 * (x[0] - 1.0),
        )
        .unwrap();
    assert!(quiet_solver("ipopt").solve(&mut problem).unwrap().is_optimal());
}

// the solver callbacks may borrow their environment (Solver<'a>)
#[test]
fn solver_callbacks_borrow_their_environment() {
    let iterates = std::cell::RefCell::new(Vec::new());
    let stop_after = 3;
    let mut solver = quiet_solver("ipopt");
    solver
        .set_notify_callback(|iterate| iterates.borrow_mut().push(iterate.primals.to_vec()))
        .unwrap()
        .set_termination_callback(|_iterate| iterates.borrow().len() >= stop_after)
        .unwrap();
    let solution = solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::UserTermination);
    drop(solver);
    assert_eq!(iterates.into_inner().len(), stop_after);
}

// with tolerances that cannot be reached, Uno stagnates at the solution: no solution is certified, the status is
// stagnation (not success)
#[test]
fn stagnation() {
    let mut solver = quiet_solver("ipopt");
    for option in ["primal_tolerance", "dual_tolerance", "acceptable_tolerance"] {
        solver.set_option(option, 0.0).unwrap();
    }
    solver.set_option("acceptable_iteration_threshold", 0).unwrap().set_option("max_iterations", 1000).unwrap();
    let solution = solver.solve(&mut hs015(LagrangianSignConvention::Negative, false)).unwrap();
    assert_eq!(solution.optimization_status, OptimizationStatus::Stagnation, "{solution:?}");
    assert_eq!(solution.optimization_status.to_string(), "stagnation");
    assert!(
        matches!(solution.solution_status, SolutionStatus::FeasibleSmallStep | SolutionStatus::InfeasibleSmallStep),
        "{solution:?}"
    );
    assert!(solution.iterations < 1000);
    assert!(!solution.is_optimal());
}

// ── evaluation contexts ──────────────────────────────────────────────────

#[test]
fn evaluation_context_workspaces() {
    use std::rc::Rc;

    // the workspace of a context: the point and the residual r(x) = x₀ − 2 computed at that point
    struct Workspace {
        x: Vec<f64>,
        residual: f64,
        alive: Rc<Cell<i64>>,
    }
    impl Drop for Workspace {
        fn drop(&mut self) {
            self.alive.set(self.alive.get() - 1);
        }
    }

    let alive = Rc::new(Cell::new(0_i64));
    let created = Cell::new(0_usize);
    let reused = Cell::new(0_usize);
    // the residual at x, from the workspace of the context if it was computed at x
    let residual = |x: &[f64], context: &mut EvaluationContext| -> f64 {
        let workspace = context.workspace_or_insert_with(|| {
            created.set(created.get() + 1);
            alive.set(alive.get() + 1);
            Workspace { x: Vec::new(), residual: f64::NAN, alive: Rc::clone(&alive) }
        });
        if workspace.x == x {
            reused.set(reused.get() + 1);
        } else {
            workspace.x = x.to_vec();
            workspace.residual = x[0] - 2.0;
        }
        workspace.residual
    };

    // min (x₀ − 2)² + x₁²: solution (2, 0)
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 2).unwrap();
    problem
        .set_objective(
            Sense::Minimize,
            |x, context| residual(x, context).powi(2) + x[1] * x[1],
            |x, gradient, context| {
                gradient[0] = 2.0 * residual(x, context);
                gradient[1] = 2.0 * x[1];
            },
        )
        .unwrap()
        .set_lagrangian_hessian(Triangle::Lower, &[0, 1], &[0, 1], |_x, rho, _y, hessian, context| {
            // another type than the workspace of the other closures is not attached
            assert!(context.workspace::<String>().is_none());
            hessian.copy_from_slice(&[2.0 * rho, 2.0 * rho]);
        })
        .unwrap()
        .set_initial_primal_iterate(&[0.0, 1.0])
        .unwrap();
    let mut solver = Solver::new();
    solver
        .set_preset("ipopt")
        .unwrap()
        .set_option("hessian_model", "exact")
        .unwrap()
        .set_option("logger", "SILENT")
        .unwrap();
    let solution = solver.solve(&mut problem).unwrap();
    assert!(solution.is_optimal());
    assert_close(&solution.primals, &[2.0, 0.0], 1e-6);
    assert!(created.get() > 0);
    // the gradient is evaluated at points where the objective was evaluated in the same context
    assert!(reused.get() > 0);
    // all the workspaces were dropped when Uno destroyed its contexts
    assert_eq!(alive.get(), 0);
}
