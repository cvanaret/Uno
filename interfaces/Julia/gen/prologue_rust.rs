// Copyright (c) 2026 Alexis Montoison and Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

#![allow(non_camel_case_types)]

use std::ffi::CStr;
#[allow(unused_imports)]
use std::os::raw::{c_char, c_int, c_void};

//--- UNO_INT_TYPE ---

// ─────────────────────────────────────────────
// Opaque types
// ─────────────────────────────────────────────

pub type uno_options_iterator = *mut c_void;

// ─────────────────────────────────────────────
// Callback type aliases
// ─────────────────────────────────────────────

pub type uno_objective_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    x: *const f64,
    objective_value: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_constraints_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    constraint_values: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_objective_gradient_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    x: *const f64,
    gradient: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_constraints_jacobian_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_jacobian_nonzeros: uno_int,
    x: *const f64,
    jacobian_values: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_lagrangian_hessian_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    number_hessian_nonzeros: uno_int,
    x: *const f64,
    objective_multiplier: f64,
    multipliers: *const f64,
    hessian_values: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_constraints_jacobian_operator_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    evaluate_at_x: bool,
    vector: *const f64,
    result: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_constraints_jacobian_transposed_operator_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    evaluate_at_x: bool,
    vector: *const f64,
    result: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_lagrangian_hessian_operator_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    x: *const f64,
    evaluate_at_x: bool,
    objective_multiplier: f64,
    multipliers: *const f64,
    vector: *const f64,
    result: *mut f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_notify_acceptable_iterate_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    primals: *const f64,
    lower_bound_multipliers: *const f64,
    upper_bound_multipliers: *const f64,
    constraint_multipliers: *const f64,
    objective_multiplier: f64,
    primal_feasibility_residual: f64,
    stationarity_residual: f64,
    complementarity_residual: f64,
    user_data: *mut c_void,
);

pub type uno_termination_callback = unsafe extern "C" fn(
    number_variables: uno_int,
    number_constraints: uno_int,
    primals: *const f64,
    lower_bound_multipliers: *const f64,
    upper_bound_multipliers: *const f64,
    constraint_multipliers: *const f64,
    objective_multiplier: f64,
    primal_feasibility_residual: f64,
    stationarity_residual: f64,
    complementarity_residual: f64,
    user_data: *mut c_void,
) -> uno_int;

pub type uno_logger_stream_callback = unsafe extern "C" fn(
    buffer: *const c_char,
    length: uno_int,
    user_data: *mut c_void,
) -> uno_int;
