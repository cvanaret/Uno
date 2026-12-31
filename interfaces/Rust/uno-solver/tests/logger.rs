// Tests of the logger streams: the logger stream of each solver, and the default logger stream (global: these tests
// are in their own test binary, and serialized).

use std::cell::RefCell;
use std::sync::{Arc, Mutex};

use uno_solver::{
    reset_default_logger_stream, set_default_logger_stream, Problem, ProblemType, Sense, Solver, UnoError,
};

// the default logger stream is global: the tests of this file run one at a time
static SERIAL: Mutex<()> = Mutex::new(());

fn serial() -> std::sync::MutexGuard<'static, ()> {
    SERIAL.lock().unwrap_or_else(|poisoned| poisoned.into_inner())
}

fn problem<'a>() -> Problem<'a> {
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    problem
        .set_objective(Sense::Minimize, |x, _context| (x[0] - 2.0).powi(2), |x, g, _context| g[0] = 2.0 * (x[0] - 2.0))
        .unwrap();
    problem
}

fn logged_solver<'a>() -> Solver<'a> {
    let mut solver = Solver::new();
    solver.set_preset("ipopt").unwrap().set_option("logger", "INFO").unwrap();
    solver
}

// the end of the output of an optimization
const SUMMARY: &str = "Optimization status";

// captures the default logger stream for the lifetime of the object
struct DefaultCapture {
    output: Arc<Mutex<String>>,
}

impl DefaultCapture {
    fn new() -> Self {
        let output = Arc::new(Mutex::new(String::new()));
        let captured = Arc::clone(&output);
        set_default_logger_stream(move |text| captured.lock().unwrap().push_str(text)).unwrap();
        Self { output }
    }

    fn text(&self) -> String {
        self.output.lock().unwrap().clone()
    }
}

impl Drop for DefaultCapture {
    fn drop(&mut self) {
        reset_default_logger_stream().unwrap();
    }
}

// ── logger stream of a solver ────────────────────────────────────────────

#[test]
fn solver_stream_receives_the_output_of_its_solves() {
    let _serial = serial();
    let default = DefaultCapture::new();
    // borrowed by the solver's closure (no 'static bound): declared before the solver
    let log = RefCell::new(String::new());
    let mut solver = logged_solver();
    solver.set_logger_stream(|text| log.borrow_mut().push_str(text)).unwrap();
    assert!(solver.solve(&mut problem()).unwrap().is_optimal());
    // warnings of the functions of the solver
    assert!(solver.set_option("not_an_option", 1).is_err());
    drop(solver);
    let log = log.into_inner();
    assert_eq!(log.matches(SUMMARY).count(), 1, "{log}");
    assert!(log.contains("not_an_option"), "{log}");
    assert_eq!(default.text(), "");
}

#[test]
fn solvers_have_their_own_streams() {
    let _serial = serial();
    let default = DefaultCapture::new();
    let (first_log, second_log) = (RefCell::new(String::new()), RefCell::new(String::new()));
    let mut first = logged_solver();
    let mut second = logged_solver();
    first.set_logger_stream(|text| first_log.borrow_mut().push_str(text)).unwrap();
    second.set_logger_stream(|text| second_log.borrow_mut().push_str(text)).unwrap();
    first.solve(&mut problem()).unwrap();
    assert_eq!(first_log.borrow().matches(SUMMARY).count(), 1);
    assert_eq!(*second_log.borrow(), "");
    second.solve(&mut problem()).unwrap();
    second.solve(&mut problem()).unwrap();
    assert_eq!(first_log.borrow().matches(SUMMARY).count(), 1);
    assert_eq!(second_log.borrow().matches(SUMMARY).count(), 2);
    assert_eq!(default.text(), "");
}

#[test]
fn replaced_and_reset_solver_streams() {
    let _serial = serial();
    let default = DefaultCapture::new();
    let (first_log, second_log) = (RefCell::new(String::new()), RefCell::new(String::new()));
    let mut solver = logged_solver();
    solver.set_logger_stream(|text| first_log.borrow_mut().push_str(text)).unwrap();
    solver.set_logger_stream(|text| second_log.borrow_mut().push_str(text)).unwrap();
    solver.solve(&mut problem()).unwrap();
    assert_eq!(*first_log.borrow(), "");
    assert_eq!(second_log.borrow().matches(SUMMARY).count(), 1);
    // back to the default stream
    solver.reset_logger_stream().unwrap();
    solver.solve(&mut problem()).unwrap();
    assert_eq!(second_log.borrow().matches(SUMMARY).count(), 1);
    assert_eq!(default.text().matches(SUMMARY).count(), 1);
}

// solves on different threads, each solver with its own stream: no output goes to another stream
#[test]
fn concurrent_solvers_with_their_own_streams() {
    let _serial = serial();
    let default = DefaultCapture::new();
    let handles: Vec<_> = (0..4)
        .map(|_| {
            std::thread::spawn(|| {
                let log = RefCell::new(String::new());
                let mut solver = logged_solver();
                solver.set_logger_stream(|text| log.borrow_mut().push_str(text)).unwrap();
                for _ in 0..3 {
                    solver.solve(&mut problem()).unwrap();
                }
                drop(solver);
                log.into_inner().matches(SUMMARY).count()
            })
        })
        .collect();
    for handle in handles {
        assert_eq!(handle.join().unwrap(), 3);
    }
    assert_eq!(default.text(), "");
}

// the closure may use the API. A solver without stream writes to the default stream, also from the closure of another
// solver
#[test]
fn solver_logger_closure_can_use_the_api() {
    let _serial = serial();
    let default = DefaultCapture::new();
    let log = RefCell::new(String::new());
    let first_call = std::cell::Cell::new(true);
    let mut solver = logged_solver();
    solver
        .set_logger_stream(|text| {
            log.borrow_mut().push_str(text);
            if first_call.replace(false) {
                let mut other = Solver::new();
                assert!(other.set_option("option_of_the_other_solver", 1).is_err());
            }
        })
        .unwrap();
    solver.solve(&mut problem()).unwrap();
    drop(solver);
    let log = log.into_inner();
    assert_eq!(log.matches(SUMMARY).count(), 1);
    assert!(!log.contains("option_of_the_other_solver"), "{log}");
    assert_eq!(default.text().matches("option_of_the_other_solver").count(), 1, "{}", default.text());
}

// the output written to the stream of a solver by its own closure (here, a function of the raw API that is not a
// function of a solver: it writes to the current stream) is passed to the closure once it returns
#[test]
fn output_of_the_solver_logger_closure_is_queued() {
    let _serial = serial();
    let default = DefaultCapture::new();
    let log = RefCell::new(String::new());
    let first_call = std::cell::Cell::new(true);
    let mut solver = logged_solver();
    solver
        .set_logger_stream(|text| {
            log.borrow_mut().push_str(text);
            if first_call.replace(false) {
                // invalid number of variables: "Please specify a positive number of variables."
                // SAFETY: the C API checks its arguments; no model is created
                let mut model: *mut uno_solver::ffi::uno_model = std::ptr::null_mut();
                let status = unsafe {
                    uno_solver::ffi::uno_create_model(
                        uno_solver::ffi::UNO_PROBLEM_NONLINEAR,
                        0,
                        std::ptr::null(),
                        std::ptr::null(),
                        uno_solver::ffi::UNO_ZERO_BASED_INDEXING,
                        &mut model,
                    )
                };
                assert_eq!(status, uno_solver::ffi::UNO_STATUS_INVALID_ARGUMENT);
                assert!(model.is_null());
            }
        })
        .unwrap();
    solver.solve(&mut problem()).unwrap();
    drop(solver);
    let log = log.into_inner();
    assert_eq!(log.matches(SUMMARY).count(), 1);
    assert_eq!(log.matches("positive number of variables").count(), 1, "{log}");
    assert!(!default.text().contains("positive number of variables"));
}

// a panic of the logger closure is propagated by the function of the solver during which it occurred
#[test]
fn panic_in_solver_logger_is_propagated_by_the_function() {
    let _serial = serial();
    let log = RefCell::new(String::new());
    let panicked = std::cell::Cell::new(false);
    let mut solver = Solver::new();
    solver
        .set_logger_stream(|text| {
            if !panicked.replace(true) {
                panic!("panic in logger");
            }
            log.borrow_mut().push_str(text);
        })
        .unwrap();
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _ = solver.set_option("first_option", 1);
    }))
    .expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"panic in logger"));
    // the following output is delivered, and the output passed to the closure that panicked is not delivered again
    assert!(solver.set_option("second_option", 1).is_err());
    assert!(solver.solve(&mut problem()).unwrap().is_optimal());
    drop(solver);
    let log = log.into_inner();
    assert!(log.contains("second_option"), "{log}");
    assert!(!log.contains("first_option"), "{log}");
}

#[test]
fn panic_in_solver_logger_is_propagated_by_solve() {
    let _serial = serial();
    let mut solver = logged_solver();
    solver.set_logger_stream(|_text| panic!("panic in logger")).unwrap();
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| solver.solve(&mut problem())))
        .expect_err("the panic was not propagated");
    assert_eq!(payload.downcast_ref::<&str>(), Some(&"panic in logger"));
    // the solver remains usable
    solver.reset_logger_stream().unwrap().set_option("logger", "SILENT").unwrap();
    assert!(solver.solve(&mut problem()).unwrap().is_optimal());
}

// ── default logger stream ────────────────────────────────────────────────

#[test]
fn default_logger_stream() {
    let _serial = serial();
    let output = Arc::new(Mutex::new(String::new()));
    let captured = Arc::clone(&output);
    set_default_logger_stream(move |text| captured.lock().unwrap().push_str(text)).unwrap();

    let mut solver = logged_solver();
    let solution = solver.solve(&mut problem()).unwrap();
    assert!(solution.is_optimal());
    let log = output.lock().unwrap().clone();
    assert!(log.contains(SUMMARY), "{log}");

    // warnings of the C API go to the logger too
    assert!(solver.set_option("not_an_option", 1).is_err());
    assert!(output.lock().unwrap().contains("not_an_option"));

    // the default logger cannot be replaced from a callback during a solve
    let mut problem = Problem::unbounded(ProblemType::Nonlinear, 1).unwrap();
    let replaced = Arc::new(Mutex::new(None));
    let result = Arc::clone(&replaced);
    problem
        .set_objective(
            Sense::Minimize,
            move |x, _context| {
                result.lock().unwrap().get_or_insert_with(|| set_default_logger_stream(|_| {}));
                x[0] * x[0]
            },
            |x, g, _context| g[0] = 2.0 * x[0],
        )
        .unwrap();
    solver.solve(&mut problem).unwrap();
    assert_eq!(*replaced.lock().unwrap(), Some(Err(UnoError::SolveInProgress)));

    // back to the standard output: nothing is captured anymore
    reset_default_logger_stream().unwrap();
    output.lock().unwrap().clear();
    solver.solve(&mut self::problem()).unwrap();
    assert!(output.lock().unwrap().is_empty());
}

// the previous default logger closure is dropped after the locks are released: its Drop may replace the logger
#[test]
fn default_logger_closure_drop_may_replace_the_logger() {
    let _serial = serial();
    struct ResetsOnDrop;
    impl Drop for ResetsOnDrop {
        fn drop(&mut self) {
            reset_default_logger_stream().unwrap();
        }
    }
    let on_drop = ResetsOnDrop;
    set_default_logger_stream(move |_text| {
        let _ = &on_drop;
    })
    .unwrap();
    set_default_logger_stream(|_text| {}).unwrap();
    reset_default_logger_stream().unwrap();
}

// the default logger closure may use the API (its own output is dropped); a call to the C API from the logger closure
// used to re-enter the C++ stream while it was flushing (heap corruption)
#[test]
fn default_logger_closure_can_use_the_api() {
    let _serial = serial();
    let calls = Arc::new(Mutex::new(0));
    let counted = Arc::clone(&calls);
    set_default_logger_stream(move |_text| {
        *counted.lock().unwrap() += 1;
        let mut solver = Solver::new();
        let _ = solver.set_option("not_an_option", 1);
    })
    .unwrap();
    // writes a warning to the default logger
    assert!(Solver::new().set_option("not_an_option", 1).is_err());
    reset_default_logger_stream().unwrap();
    assert!(*calls.lock().unwrap() > 0);
}
