// HS015 with the raw bindings to the C API (uno-solver-sys): a port of interfaces/C/example/example_hs015.c.
// Prefer the safe API (the hs015 example of uno-solver); use the raw bindings only if you need full control over the
// FFI boundary.
//
// HS015: min  100 (x1 - x0^2)^2 + (1 - x0)^2
//        s.t. x0 x1 >= 1
//             x0 + x1^2 >= 0
//             x0 <= 0.5
// Solution: x = (0.5, 2)

use std::ffi::CStr;
use std::os::raw::{c_char, c_void};

use uno_solver_sys::{self as ffi, uno_int};

// SAFETY (all callbacks): Uno passes vectors of the sizes of the model (2 variables, 2 constraints, 4 Jacobian and 3
// Hessian nonzeros)

unsafe extern "C" fn objective_function(
    _n: uno_int,
    x: *const f64,
    objective_value: *mut f64,
    _user_data: *mut c_void,
) -> uno_int {
    let x = std::slice::from_raw_parts(x, 2);
    *objective_value = 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2);
    0
}

unsafe extern "C" fn objective_gradient(
    _n: uno_int,
    x: *const f64,
    gradient: *mut f64,
    _user_data: *mut c_void,
) -> uno_int {
    let x = std::slice::from_raw_parts(x, 2);
    let gradient = std::slice::from_raw_parts_mut(gradient, 2);
    gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
    gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
    0
}

unsafe extern "C" fn constraint_functions(
    _n: uno_int,
    _m: uno_int,
    x: *const f64,
    constraint_values: *mut f64,
    _user_data: *mut c_void,
) -> uno_int {
    let x = std::slice::from_raw_parts(x, 2);
    let c = std::slice::from_raw_parts_mut(constraint_values, 2);
    c[0] = x[0] * x[1];
    c[1] = x[0] + x[1] * x[1];
    0
}

// COO pattern (rows, columns) = (0, 0), (1, 0), (0, 1), (1, 1)
unsafe extern "C" fn jacobian(
    _n: uno_int,
    _nnz: uno_int,
    x: *const f64,
    jacobian_values: *mut f64,
    _user_data: *mut c_void,
) -> uno_int {
    let x = std::slice::from_raw_parts(x, 2);
    let values = std::slice::from_raw_parts_mut(jacobian_values, 4);
    values.copy_from_slice(&[x[1], 1.0, x[0], 2.0 * x[1]]);
    0
}

// lower triangle of L = rho f(x) - y^T c(x) (UNO_MULTIPLIER_NEGATIVE)
#[allow(clippy::too_many_arguments)]
unsafe extern "C" fn lagrangian_hessian(
    _n: uno_int,
    _m: uno_int,
    _nnz: uno_int,
    x: *const f64,
    rho: f64,
    multipliers: *const f64,
    hessian_values: *mut f64,
    _user_data: *mut c_void,
) -> uno_int {
    let x = std::slice::from_raw_parts(x, 2);
    let y = std::slice::from_raw_parts(multipliers, 2);
    let values = std::slice::from_raw_parts_mut(hessian_values, 3);
    values[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
    values[1] = -400.0 * rho * x[0] - y[0];
    values[2] = 200.0 * rho - 2.0 * y[1];
    0
}

fn check_result(status: uno_int, function: &str) {
    assert_eq!(status, ffi::UNO_RESULT_SUCCESS, "{function} failed with status {status}");
}

fn check_option(status: uno_int, function: &str) {
    assert_eq!(status, ffi::UNO_OPTIONS_SUCCESS, "{function} failed with status {status}");
}

unsafe fn method_description(solver: *mut c_void) -> String {
    let mut description: *const c_char = std::ptr::null();
    check_result(ffi::uno_get_method_description(solver, &mut description), "uno_get_method_description");
    CStr::from_ptr(description).to_string_lossy().into_owned()
}

unsafe fn check_solution(solver: *mut c_void) -> f64 {
    let mut optimization_status: uno_int = -1;
    check_result(ffi::uno_get_optimization_status(solver, &mut optimization_status), "uno_get_optimization_status");
    assert_eq!(optimization_status, ffi::UNO_SUCCESS);
    let mut solution_status: uno_int = -1;
    check_result(ffi::uno_get_solution_status(solver, &mut solution_status), "uno_get_solution_status");
    assert_eq!(solution_status, ffi::UNO_FEASIBLE_KKT_POINT);
    let mut objective = 0.0;
    check_result(ffi::uno_get_solution_objective(solver, &mut objective), "uno_get_solution_objective");
    objective
}

fn main() {
    let (mut major, mut minor, mut patch): (uno_int, uno_int, uno_int) = (0, 0, 0);
    unsafe { ffi::uno_get_version(&mut major, &mut minor, &mut patch) };
    println!("Uno v{major}.{minor}.{patch}");

    let inf = f64::INFINITY;
    let variables_lower_bounds = [-inf, -inf];
    let variables_upper_bounds = [0.5, inf];
    let constraints_lower_bounds = [1.0, 0.0];
    let constraints_upper_bounds = [inf, inf];
    let jacobian_rows: [uno_int; 4] = [0, 1, 0, 1];
    let jacobian_columns: [uno_int; 4] = [0, 0, 1, 1];
    let hessian_rows: [uno_int; 3] = [0, 1, 1];
    let hessian_columns: [uno_int; 3] = [0, 0, 1];
    let x0 = [-2.0, 1.0];

    // SAFETY: the arrays have the sizes given to Uno (which copies them); the callbacks match their types
    unsafe {
        let model = ffi::uno_create_model(
            ffi::UNO_PROBLEM_NONLINEAR.as_ptr(),
            2,
            variables_lower_bounds.as_ptr(),
            variables_upper_bounds.as_ptr(),
            ffi::UNO_ZERO_BASED_INDEXING,
        );
        assert!(!model.is_null());
        assert!(ffi::uno_set_model_name(model, c"hs015".as_ptr()));
        assert!(ffi::uno_set_objective(model, ffi::UNO_MINIMIZE, Some(objective_function), Some(objective_gradient)));
        assert!(ffi::uno_set_constraints(
            model,
            2,
            Some(constraint_functions),
            constraints_lower_bounds.as_ptr(),
            constraints_upper_bounds.as_ptr(),
            4,
            jacobian_rows.as_ptr(),
            jacobian_columns.as_ptr(),
            Some(jacobian),
        ));
        assert!(ffi::uno_set_initial_primal_iterate(model, x0.as_ptr()));

        let solver = ffi::uno_create_solver();
        assert!(!solver.is_null());
        check_option(ffi::uno_set_solver_preset(solver, c"ipopt".as_ptr()), "uno_set_solver_preset");
        check_option(
            ffi::uno_set_solver_bool_option(solver, c"print_solution".as_ptr(), true),
            "uno_set_solver_bool_option",
        );

        // run 1: no Hessian. Uno defaults to an L-BFGS Hessian for NLPs
        assert_eq!(ffi::uno_optimize(solver, model), ffi::UNO_OPTIMIZE_SUCCESS);
        println!("Method used: {}", method_description(solver));
        println!("Solution objective = {}", check_solution(solver));
        let mut hessian_model: *const c_char = std::ptr::null();
        check_option(
            ffi::uno_get_solver_string_option(solver, c"hessian_model".as_ptr(), &mut hessian_model),
            "uno_get_solver_string_option",
        );
        let hessian_model = CStr::from_ptr(hessian_model).to_string_lossy();
        println!("Hessian model picked by Uno = {hessian_model}");
        assert_eq!(hessian_model, "LBFGS");

        // run 2: exact Hessian
        assert!(ffi::uno_set_lagrangian_hessian(
            model,
            3,
            ffi::UNO_LOWER_TRIANGLE,
            hessian_rows.as_ptr(),
            hessian_columns.as_ptr(),
            Some(lagrangian_hessian),
        ));
        assert!(ffi::uno_set_lagrangian_sign_convention(model, ffi::UNO_MULTIPLIER_NEGATIVE));
        assert_eq!(ffi::uno_optimize(solver, model), ffi::UNO_OPTIMIZE_SUCCESS);
        println!("\nMethod used: {}", method_description(solver));
        println!("Solution objective = {}", check_solution(solver));
        let mut primals = [0.0; 2];
        check_result(ffi::uno_get_primal_solution(solver, primals.as_mut_ptr()), "uno_get_primal_solution");
        let mut constraint_duals = [0.0; 2];
        check_result(
            ffi::uno_get_constraint_dual_solution(solver, constraint_duals.as_mut_ptr()),
            "uno_get_constraint_dual_solution",
        );
        let mut iterations: uno_int = 0;
        check_result(ffi::uno_get_number_iterations(solver, &mut iterations), "uno_get_number_iterations");
        println!("Primal solution: {primals:?}");
        println!("Constraint dual solution: {constraint_duals:?}");
        println!("Iterations: {iterations}");
        assert!((primals[0] - 0.5).abs() < 1e-6 && (primals[1] - 2.0).abs() < 1e-6);

        ffi::uno_destroy_solver(solver);
        ffi::uno_destroy_model(model);
    }
}
