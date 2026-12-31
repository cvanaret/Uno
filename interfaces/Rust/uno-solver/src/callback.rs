// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Plumbing shared by the trampolines (the extern "C" functions that Uno calls, and that call the user closures).

use std::any::Any;
use std::cell::Cell;
use std::panic::{self, AssertUnwindSafe};
use std::sync::{Mutex, MutexGuard};

use crate::error::{Result, UnoError};
use crate::ffi::uno_int;
use crate::types::EvaluationError;

pub(crate) type PanicPayload = Box<dyn Any + Send + 'static>;

/// Return code of a C evaluation callback that asks Uno to stop (UNO_USER_TERMINATION).
pub(crate) const TERMINATE: uno_int = -1;

/// Builds a slice from a pointer and a length given by Uno.
///
/// Uno passes a null pointer for an empty vector (e.g. the multipliers of a model without constraints), which
/// `std::slice::from_raw_parts` does not allow.
///
/// # Safety
/// If `pointer` is not null and `length` is positive, `pointer` must be valid for reads of `length` values for `'a`.
pub(crate) unsafe fn slice<'a>(pointer: *const f64, length: uno_int) -> &'a [f64] {
    if pointer.is_null() || length <= 0 {
        &[]
    } else {
        std::slice::from_raw_parts(pointer, length as usize)
    }
}

/// Mutable counterpart of [`slice`].
///
/// # Safety
/// If `pointer` is not null and `length` is positive, `pointer` must be valid for reads and writes of `length`
/// values for `'a`, and not aliased.
pub(crate) unsafe fn slice_mut<'a>(pointer: *mut f64, length: uno_int) -> &'a mut [f64] {
    if pointer.is_null() || length <= 0 {
        &mut []
    } else {
        std::slice::from_raw_parts_mut(pointer, length as usize)
    }
}

/// Stores the first panic raised by a user closure during a solve. A panic must not unwind into the C++ code (this
/// aborts the process): it is caught, Uno is asked to stop, and the panic is resumed once `uno_optimize` returns.
#[derive(Default)]
pub(crate) struct PanicSlot(Option<PanicPayload>);

impl PanicSlot {
    pub(crate) fn is_set(&self) -> bool {
        self.0.is_some()
    }

    pub(crate) fn take(&mut self) -> Option<PanicPayload> {
        self.0.take()
    }

    /// Runs a user closure and converts its outcome into the return code of a C evaluation callback.
    pub(crate) fn evaluate(&mut self, closure: impl FnOnce() -> std::result::Result<(), EvaluationError>) -> uno_int {
        if self.is_set() {
            // a previous closure panicked: stop as soon as possible
            return TERMINATE;
        }
        match panic::catch_unwind(AssertUnwindSafe(closure)) {
            Ok(Ok(())) => 0,
            Ok(Err(error)) => error.to_c(),
            Err(payload) => {
                self.0 = Some(payload);
                TERMINATE
            }
        }
    }

    /// Runs a closure that must run even after a panic (e.g. a destructor); stores its panic if none is stored.
    pub(crate) fn run_always(&mut self, closure: impl FnOnce()) {
        if let Err(payload) = panic::catch_unwind(AssertUnwindSafe(closure)) {
            self.0.get_or_insert(payload);
        }
    }

    /// Runs a user closure that returns a value; on panic, stores the payload and returns `on_panic`.
    pub(crate) fn run<T>(&mut self, on_panic: T, closure: impl FnOnce() -> T) -> T {
        if self.is_set() {
            return on_panic;
        }
        match panic::catch_unwind(AssertUnwindSafe(closure)) {
            Ok(value) => value,
            Err(payload) => {
                self.0 = Some(payload);
                on_panic
            }
        }
    }
}

// Uno has global state: some subproblem solvers (BQPD: common blocks, MUMPS: module variables) and the default logger
// stream, shared by the solvers without their own stream. Concurrent solves from several threads would race in this
// code: all the calls to the C API are therefore serialized by a global lock. The lock is reentrant on the thread that
// holds it, so that the closures called during a solve can use the API (e.g. build another problem).
static UNO_LOCK: Mutex<()> = Mutex::new(());

thread_local! {
    // the current thread holds UNO_LOCK
    static HOLDS_LOCK: Cell<bool> = const { Cell::new(false) };
    // the current thread is inside uno_optimize
    static IN_SOLVE: Cell<bool> = const { Cell::new(false) };
    // the current thread is inside the logger closure
    static IN_LOGGER: Cell<bool> = const { Cell::new(false) };
}

/// Exclusive access to Uno's global state. Released on drop.
pub(crate) struct UnoLock {
    guard: Option<MutexGuard<'static, ()>>,
}

impl UnoLock {
    pub(crate) fn acquire() -> Self {
        if HOLDS_LOCK.with(Cell::get) {
            return Self { guard: None };
        }
        // a poisoned lock protects no Rust data: recover it
        let guard = UNO_LOCK.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        HOLDS_LOCK.with(|holds| holds.set(true));
        Self { guard: Some(guard) }
    }
}

impl Drop for UnoLock {
    fn drop(&mut self) {
        if self.guard.take().is_some() {
            HOLDS_LOCK.with(|holds| holds.set(false));
        }
    }
}

/// Runs a function (typically a call to the C API) while holding the global lock.
pub(crate) fn locked<T>(function: impl FnOnce() -> T) -> T {
    let _lock = UnoLock::acquire();
    function()
}

/// Marks the current thread as solving. Fails if it is already solving (solve called from a callback).
pub(crate) struct SolveGuard {
    _lock: UnoLock,
}

impl SolveGuard {
    pub(crate) fn acquire() -> Result<Self> {
        if IN_SOLVE.with(Cell::get) || IN_LOGGER.with(Cell::get) {
            return Err(UnoError::SolveInProgress);
        }
        let lock = UnoLock::acquire();
        IN_SOLVE.with(|in_solve| in_solve.set(true));
        Ok(Self { _lock: lock })
    }
}

impl Drop for SolveGuard {
    fn drop(&mut self) {
        IN_SOLVE.with(|in_solve| in_solve.set(false));
    }
}

/// Whether the default logger stream can be replaced: not during a solve, nor from the default logger closure (the
/// C++ stream in use would be destroyed).
pub(crate) fn can_replace_logger() -> bool {
    !IN_SOLVE.with(Cell::get) && !IN_LOGGER.with(Cell::get)
}

/// Marks the current thread as running the default logger closure.
pub(crate) fn in_logger<T>(function: impl FnOnce() -> T) -> T {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            IN_LOGGER.with(|in_logger| in_logger.set(false));
        }
    }
    IN_LOGGER.with(|in_logger| in_logger.set(true));
    let _reset = Reset;
    function()
}
