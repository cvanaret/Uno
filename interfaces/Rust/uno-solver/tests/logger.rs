// Tests of the logger stream (global: in their own test binary).

use std::sync::{Arc, Mutex};

use uno_solver::{reset_logger_stream, set_logger_stream, Problem, ProblemType, Sense, Solver, UnoError};

// the logger is global: the tests of this file run one at a time
static SERIAL: Mutex<()> = Mutex::new(());

fn problem<'a>() -> Problem<'a> {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem.set_objective(Sense::Minimize, |x| (x[0] - 2.0).powi(2), |x, g| g[0] = 2.0 * (x[0] - 2.0)).unwrap();
    problem
}

#[test]
fn logger_stream() {
    let _serial = SERIAL.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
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

// the previous logger closure is dropped after the locks are released: its Drop may replace the logger
#[test]
fn logger_closure_drop_may_replace_the_logger() {
    let _serial = SERIAL.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    struct ResetsOnDrop;
    impl Drop for ResetsOnDrop {
        fn drop(&mut self) {
            reset_logger_stream().unwrap();
        }
    }
    let on_drop = ResetsOnDrop;
    set_logger_stream(move |_text| {
        let _ = &on_drop;
    })
    .unwrap();
    set_logger_stream(|_text| {}).unwrap();
    reset_logger_stream().unwrap();
}

// A call to the API from the logger closure re-entered the C++ stream while it was flushing (heap corruption): it
// must be rejected (it panics, the panic is caught by the logger and the output dropped)
#[test]
fn logger_closure_cannot_use_the_api() {
    let _serial = SERIAL.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    let outcomes = Arc::new(Mutex::new(Vec::new()));
    let recorded = Arc::clone(&outcomes);
    set_logger_stream(move |_text| {
        let rejected = std::panic::catch_unwind(|| {
            let mut solver = Solver::new();
            let _ = solver.set_option("not_an_option", 1);
        })
        .is_err();
        recorded.lock().unwrap().push(rejected);
    })
    .unwrap();
    // writes a warning to the logger
    assert!(Solver::new().set_option("not_an_option", 1).is_err());
    reset_logger_stream().unwrap();
    let outcomes = outcomes.lock().unwrap();
    assert!(!outcomes.is_empty() && outcomes.iter().all(|&rejected| rejected), "{outcomes:?}");
}
