// HS015 with the safe API of uno_solver: the model is described by ordinary Rust closures.
//
// HS015: min  100 (x1 - x0^2)^2 + (1 - x0)^2
//        s.t. x0 x1 >= 1
//             x0 + x1^2 >= 0
//             x0 <= 0.5
// Solution: x = (0.5, 2)

use uno_solver::{Problem, ProblemType, Sense, Solver, Triangle, UnoError};

fn main() -> Result<(), UnoError> {
    let (major, minor, patch) = uno_solver::version();
    println!("Uno v{major}.{minor}.{patch}");

    let inf = f64::INFINITY;
    let mut problem = Problem::new(ProblemType::Nonlinear, &[-inf, -inf], &[0.5, inf])?;
    problem.set_name("hs015")?;

    // objective f(x) = 100 (x1 - x0^2)^2 + (1 - x0)^2, and its gradient
    problem.set_objective(
        Sense::Minimize,
        |x, _context| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
        |x, gradient, _context| {
            gradient[0] = 400.0 * x[0].powi(3) - 400.0 * x[0] * x[1] + 2.0 * x[0] - 2.0;
            gradient[1] = 200.0 * (x[1] - x[0] * x[0]);
        },
    )?;

    // constraints c0 = x0 x1 >= 1, c1 = x0 + x1^2 >= 0, and their Jacobian in COOrdinate format
    problem.set_constraints(
        |x, c, _context| {
            c[0] = x[0] * x[1];
            c[1] = x[0] + x[1] * x[1];
        },
        &[1.0, 0.0],
        &[inf, inf],
        &[0, 1, 0, 1],
        &[0, 0, 1, 1],
        |x, jacobian, _context| {
            jacobian[0] = x[1]; // (0, 0)
            jacobian[1] = 1.0; // (1, 0)
            jacobian[2] = x[0]; // (0, 1)
            jacobian[3] = 2.0 * x[1]; // (1, 1)
        },
    )?;
    problem.set_initial_primal_iterate(&[-2.0, 1.0])?;

    let mut solver = Solver::new();
    solver.set_preset("ipopt")?.set_option("print_solution", true)?;

    // run 1: no Hessian. Uno defaults to an L-BFGS Hessian for NLPs
    let solution = solver.solve(&mut problem)?;
    println!("Method used: {}", solution.method_description);
    println!("Hessian model picked by Uno = {}", solver.get_string_option("hessian_model")?);
    println!("{} ({}), objective = {}", solution.optimization_status, solution.solution_status, solution.objective);
    assert!(solution.is_optimal());

    // run 2: exact Hessian (lower triangle of L = rho f(x) - y^T c(x))
    problem.set_lagrangian_hessian(Triangle::Lower, &[0, 1, 1], &[0, 0, 1], |x, rho, y, hessian, _context| {
        hessian[0] = rho * (1200.0 * x[0] * x[0] - 400.0 * x[1] + 2.0);
        hessian[1] = -400.0 * rho * x[0] - y[0];
        hessian[2] = 200.0 * rho - 2.0 * y[1];
    })?;
    solver.set_option("hessian_model", "exact")?;
    let solution = solver.solve(&mut problem)?;
    println!("\nMethod used: {}", solution.method_description);
    println!("{} ({}), objective = {}", solution.optimization_status, solution.solution_status, solution.objective);
    println!("Primal solution: {:?}", solution.primals);
    println!("Constraint dual solution: {:?}", solution.constraint_duals);
    println!("Lower bound dual solution: {:?}", solution.lower_bound_duals);
    println!("Upper bound dual solution: {:?}", solution.upper_bound_duals);
    println!("Constraints at solution: {:?}", solution.constraint_values);
    println!(
        "Primal feasibility = {:e}, stationarity = {:e}, complementarity = {:e}",
        solution.primal_feasibility, solution.stationarity, solution.complementarity
    );
    println!("Iterations: {}, wall-clock time: {:.4} s", solution.iterations, solution.wall_clock_time);
    assert!(solution.is_optimal());
    assert!((solution.primals[0] - 0.5).abs() < 1e-6 && (solution.primals[1] - 2.0).abs() < 1e-6);

    // run 3: filterSQP (trust-region filter SQP) with the active-set QP solver BQPD, exact Hessian
    let mut solver = Solver::new();
    solver
        .set_preset("filtersqp")?
        .set_option("QP_solver", "BQPD")?
        .set_option("hessian_model", "exact")?
        .set_option("print_solution", true)?;
    let solution = solver.solve(&mut problem)?;
    println!("\nMethod used: {}", solution.method_description);
    println!("{} ({}), objective = {}", solution.optimization_status, solution.solution_status, solution.objective);
    println!("Primal solution: {:?}", solution.primals);
    println!("Constraint dual solution: {:?}", solution.constraint_duals);
    println!(
        "Iterations: {}, QP subproblems solved: {}, wall-clock time: {:.4} s",
        solution.iterations, solution.subproblems_solved, solution.wall_clock_time
    );
    assert!(solution.is_optimal());
    assert!((solution.primals[0] - 0.5).abs() < 1e-6 && (solution.primals[1] - 2.0).abs() < 1e-6);
    Ok(())
}
