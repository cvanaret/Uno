// Tests of the logger stream (global: in their own test binary).

use std::sync::{Arc, Mutex};

use uno_rs::{reset_logger_stream, set_logger_stream, Problem, ProblemType, Sense, Solver, UnoError};

fn problem<'a>() -> Problem<'a> {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem.set_objective(Sense::Minimize, |x| (x[0] - 2.0).powi(2), |x, g| g[0] = 2.0 * (x[0] - 2.0)).unwrap();
    problem
}

#[test]
fn logger_stream() {
    let output = Arc::new(Mutex::new(String::new()));
    let captured = Arc::clone(&output);
    set_logger_stream(move |text| captured.lock().unwrap().push_str(text)).unwrap();

    let mut solver = Solver::new();
    solver.set_preset("ipopt").unwrap().set_option("logger", "INFO").unwrap();
    let solution = solver.solve(&mut problem()).unwrap();
    assert!(solution.is_optimal());
    let log = output.lock().unwrap().clone();
    assert!(log.contains("Optimization status"), "{log}");

    // warnings of the C API go to the logger too
    assert!(solver.set_option("not_an_option", 1).is_err());
    assert!(output.lock().unwrap().contains("not_an_option"));

    // the logger cannot be replaced from a callback during a solve
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    let replaced = Arc::new(Mutex::new(None));
    let result = Arc::clone(&replaced);
    problem
        .set_objective(
            Sense::Minimize,
            move |x| {
                result.lock().unwrap().get_or_insert_with(|| set_logger_stream(|_| {}));
                x[0] * x[0]
            },
            |x, g| g[0] = 2.0 * x[0],
        )
        .unwrap();
    solver.solve(&mut problem).unwrap();
    assert_eq!(*replaced.lock().unwrap(), Some(Err(UnoError::SolveInProgress)));

    // back to the standard output: nothing is captured anymore
    reset_logger_stream().unwrap();
    output.lock().unwrap().clear();
    solver.solve(&mut self::problem()).unwrap();
    assert!(output.lock().unwrap().is_empty());
}
