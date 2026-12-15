# hs71
# min x1 * x4 * (x1 + x2 + x3) + x3
# st  x1 * x2 * x3 * x4 >= 25
#     x1^2 + x2^2 + x3^2 + x4^2 = 40
#     1 <= x1, x2, x3, x4 <= 5
# Start at (1, 5, 5, 1)
# End at (1.000..., 4.743..., 3.821..., 1.379...)

function c_objective_hs71(userdata::Nothing, x::Vector{Float64}, _context)
  f = x[1] * x[4] * (x[1] + x[2] + x[3]) + x[3]
  return f
end

function c_constraints_hs71(userdata::Nothing, c::Vector{Float64}, x::Vector{Float64}, _context)
  c[1] = x[1] * x[2] * x[3] * x[4]
  c[2] = x[1]^2 + x[2]^2 + x[3]^2 + x[4]^2
  return c
end

function c_objective_gradient_hs71(userdata::Nothing, g::Vector{Float64}, x::Vector{Float64}, _context)
  g[1] = x[1] * x[4] + x[4] * (x[1] + x[2] + x[3])
  g[2] = x[1] * x[4]
  g[3] = x[1] * x[4] + 1
  g[4] = x[1] * (x[1] + x[2] + x[3])
  return g
end

function c_jacobian_hs71(userdata::Nothing, jvals::Vector{Float64}, x::Vector{Float64}, _context)
  # Constraint (row) 1
  jvals[1] = x[2] * x[3] * x[4]  # 1,1
  jvals[2] = x[1] * x[3] * x[4]  # 1,2
  jvals[3] = x[1] * x[2] * x[4]  # 1,3
  jvals[4] = x[1] * x[2] * x[3]  # 1,4
  # Constraint (row) 2
  jvals[5] = 2 * x[1]  # 2,1
  jvals[6] = 2 * x[2]  # 2,2
  jvals[7] = 2 * x[3]  # 2,3
  jvals[8] = 2 * x[4]  # 2,4
  return jvals
end

function c_lagrangian_hessian_hs71(
  userdata::Nothing,
  hvals::Vector{Float64},
  x::Vector{Float64},
  multipliers::Vector{Float64},
  objective_multiplier::Float64,
  _context,
)
  # Only store the lower triangle part of the Hessian of the Lagrangian
  # Objective
  hvals[1] = objective_multiplier * (2 * x[4])                # 1,1
  hvals[2] = objective_multiplier * (x[4])                    # 2,1
  hvals[3] = 0                                                # 2,2
  hvals[4] = objective_multiplier * (x[4])                    # 3,1
  hvals[5] = 0                                                # 3,2
  hvals[6] = 0                                                # 3,3
  hvals[7] = objective_multiplier * (2 * x[1] + x[2] + x[3])  # 4,1
  hvals[8] = objective_multiplier * (x[1])                    # 4,2
  hvals[9] = objective_multiplier * (x[1])                    # 4,3
  hvals[10] = 0                                               # 4,4

  # First constraint
  hvals[2] += multipliers[1] * (x[3] * x[4])  # 2,1
  hvals[4] += multipliers[1] * (x[2] * x[4])  # 3,1
  hvals[5] += multipliers[1] * (x[1] * x[4])  # 3,2
  hvals[7] += multipliers[1] * (x[2] * x[3])  # 4,1
  hvals[8] += multipliers[1] * (x[1] * x[3])  # 4,2
  hvals[9] += multipliers[1] * (x[1] * x[2])  # 4,3

  # Second constraint
  hvals[1]  += multipliers[2] * 2  # 1,1
  hvals[3]  += multipliers[2] * 2  # 2,2
  hvals[6]  += multipliers[2] * 2  # 3,3
  hvals[10] += multipliers[2] * 2  # 4,4
  return hvals
end

function c_jacobian_operator_hs71(
  userdata::Nothing,
  Jv::Vector{Float64},
  x::Vector{Float64},
  v::Vector{Float64},
  _context,
)
  Jv[1] = (x[2] * x[3] * x[4]) * v[1] + (x[1] * x[3] * x[4]) * v[2] + (x[1] * x[2] * x[4]) * v[3] + (x[1] * x[2] * x[3]) * v[4]
  Jv[2] = 2 * (x[1] * v[1] + x[2] * v[2] + x[3] * v[3] + x[4] * v[4])
  return Jv
end

function c_jacobian_transposed_operator_hs71(
  userdata::Nothing,
  Jtv::Vector{Float64},
  x::Vector{Float64},
  v::Vector{Float64},
  _context,
)
  Jtv[1] = (x[2] * x[3] * x[4]) * v[1] + 2 * x[1] * v[2]
  Jtv[2] = (x[1] * x[3] * x[4]) * v[1] + 2 * x[2] * v[2]
  Jtv[3] = (x[1] * x[2] * x[4]) * v[1] + 2 * x[3] * v[2]
  Jtv[4] = (x[1] * x[2] * x[3]) * v[1] + 2 * x[4] * v[2]
  return Jtv
end

function c_lagrangian_hessian_operator_hs71(
  userdata::Nothing,
  Hv::Vector{Float64},
  x::Vector{Float64},
  objective_multiplier::Float64,
  multipliers::Vector{Float64},
  v::Vector{Float64},
  _context,
)
  # Objective
  Hv[1] = objective_multiplier * (2*x[4]*v[1] + x[4]*v[2] + x[4]*v[3] + (2*x[1] + x[2] + x[3])*v[4])
  Hv[2] = objective_multiplier * (x[4]*v[1] + 0*v[2] + 0*v[3] + x[1]*v[4])
  Hv[3] = objective_multiplier * (x[4]*v[1] + 0*v[2] + 0*v[3] + x[1]*v[4])
  Hv[4] = objective_multiplier * ((2*x[1] + x[2] + x[3])*v[1] + x[1]*v[2] + x[1]*v[3] + 0*v[4])

  # First constraint
  Hv[1] += multipliers[1] * (x[3]*x[4]*v[2] + x[2]*x[4]*v[3] + x[2]*x[3]*v[4])
  Hv[2] += multipliers[1] * (x[3]*x[4]*v[1] + x[1]*x[4]*v[3] + x[1]*x[3]*v[4])
  Hv[3] += multipliers[1] * (x[2]*x[4]*v[1] + x[1]*x[4]*v[2] + x[1]*x[2]*v[4])
  Hv[4] += multipliers[1] * (x[2]*x[3]*v[1] + x[1]*x[3]*v[2] + x[1]*x[2]*v[3])

  # Second constraint
  Hv[1] += multipliers[2] * (2*v[1])
  Hv[2] += multipliers[2] * (2*v[2])
  Hv[3] += multipliers[2] * (2*v[3])
  Hv[4] += multipliers[2] * (2*v[4])
  return Hv
end

# Sparsity pattern of the Jacobian
function sparsity_pattern_jacobian_hs71()
  nnzj = 8
  jrows = Vector{Cint}(undef, nnzj)
  jcols = Vector{Cint}(undef, nnzj)
  # Constraint (row) 1
  jrows[1] = 1
  jcols[1] = 1
  jrows[2] = 1
  jcols[2] = 2
  jrows[3] = 1
  jcols[3] = 3
  jrows[4] = 1
  jcols[4] = 4
  # Constraint (row) 2
  jrows[5] = 2
  jcols[5] = 1
  jrows[6] = 2
  jcols[6] = 2
  jrows[7] = 2
  jcols[7] = 3
  jrows[8] = 2
  jcols[8] = 4
  return jrows, jcols, nnzj
end

# Sparsity pattern of the Hessian of the Lagrangian
function sparsity_pattern_lagrangian_hessian_hs71()
  nnzh = 10
  hrows = Vector{Cint}(undef, nnzh)
  hcols = Vector{Cint}(undef, nnzh)
  # Symmetric matrix, fill the lower left triangle only
  idx = 1
  for row in 1:4
    for col in 1:row
      hrows[idx] = row
      hcols[idx] = col
      idx += 1
    end
  end
  return hrows, hcols, nnzh
end

@testset "hs71" begin
  nvar = 4
  lvar = Float64[1.0, 1.0, 1.0, 1.0]
  uvar = Float64[5.0, 5.0, 5.0, 5.0]

  ncon = 2
  lcon = Float64[25.0, 40.0]
  ucon = Float64[2.0e19, 40.0]

  jrows, jcols, nnzj = sparsity_pattern_jacobian_hs71()
  hrows, hcols, nnzh = sparsity_pattern_lagrangian_hessian_hs71()

  x0 = Float64[1.0, 5.0, 5.0, 1.0]
  y0 = zeros(Float64, ncon)

  @testset "uno_model -- uno_solver -- uno_optimize" begin
    model = uno_model(
      "NLP",
      true,
      nvar,
      ncon,
      lvar,
      uvar,
      lcon,
      ucon,
      jrows,
      jcols,
      nnzj,
      hrows,
      hcols,
      nnzh,
      c_objective_hs71,
      c_constraints_hs71,
      c_objective_gradient_hs71,
      c_jacobian_hs71,
      c_lagrangian_hessian_hs71,
      c_jacobian_operator_hs71,
      c_jacobian_transposed_operator_hs71,
      c_lagrangian_hessian_operator_hs71,
    )

    uno_set_initial_primal_iterate(model, x0)
    uno_set_initial_dual_iterate(model, y0)

    # code coverage
    uno_set_variables_lower_bounds(model, lvar)
    uno_set_variables_upper_bounds(model, uvar)
    for i = 1:nvar
      UnoSolver.uno_set_variable_lower_bound(model, i, lvar[i])
      UnoSolver.uno_set_variable_upper_bound(model, i, uvar[i])
    end
    uno_set_constraints_lower_bounds(model, lcon)
    uno_set_constraints_upper_bounds(model, ucon)
    for i = 1:ncon
      UnoSolver.uno_set_constraint_lower_bound(model, i, lcon[i])
      UnoSolver.uno_set_constraint_upper_bound(model, i, ucon[i])
    end

    solver = uno_solver()
    @test uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

    @test UnoSolver.uno_get_method_description(solver) == "TR Fletcher-filter restoration inequality-constrained SQP method with exact Hessian and no inertia correction"

    # with the "auto" preset, the options picked by the preset can be read after the solve, until an option is modified
    uno_set_initial_primal_iterate(model, x0)
    uno_set_initial_dual_iterate(model, y0)
    solver_auto = uno_solver(logger="SILENT")
    @test UnoSolver.uno_get_solver_string_option(solver_auto, "globalization_mechanism") === nothing
    @test uno_optimize(solver_auto, model) == UnoSolver.UNO_STATUS_SUCCESS
    @test UnoSolver.uno_get_solver_string_option(solver_auto, "globalization_mechanism") in ("LS", "TR")
    @test UnoSolver.uno_get_solver_string_option(solver_auto, "hessian_model") == "exact"
    @test uno_set_solver_integer_option(solver_auto, "max_iterations", 100) == UnoSolver.UNO_STATUS_SUCCESS
    @test UnoSolver.uno_get_solver_string_option(solver_auto, "globalization_mechanism") === nothing
    # the getters are exported. uno_get_solver_option returns the value of an option of any type
    @test uno_get_solver_option(solver_auto, "max_iterations") == 100
    @test uno_get_solver_integer_option(solver_auto, "max_iterations") == 100
    @test uno_get_solver_option(solver_auto, "globalization_mechanism") === nothing
    @test uno_get_solver_option(solver_auto, "preset") == "auto"
    @test_throws ErrorException uno_get_solver_option(solver_auto, "max_iteration")

    optimization_status = UnoSolver.uno_get_optimization_status(solver)
    solution_status = UnoSolver.uno_get_solution_status(solver)
    solution_objective = UnoSolver.uno_get_solution_objective(solver)
    solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
    solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
    solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)
    hessian_model = UnoSolver.uno_get_solver_string_option(solver, "hessian_model")

    primal_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_primal_solution(solver, primal_solution)

    constraint_dual_solution = Vector{Float64}(undef, ncon)
    UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

    lower_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

    upper_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

    @test optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test primal_solution[1] ≈ 1.0000000000000000 atol = 1e-5
    @test primal_solution[2] ≈ 4.7429996418092970 atol = 1e-5
    @test primal_solution[3] ≈ 3.8211499817883077 atol = 1e-5
    @test primal_solution[4] ≈ 1.3794082897556983 atol = 1e-5
    @test solution_objective ≈ 17.014017145179164 atol = 1e-5
    @test solution_primal_feasibility ≈ 0.0 atol = 1e-5
    @test solution_stationarity ≈ 0.0 atol = 1e-5
    @test solution_complementarity ≈ 0.0 atol = 1e-5
    @test hessian_model == "exact"
  end

  @testset "L-BFGS with preset=filtersqp" begin
    model = uno_model(
      "NLP",
      true,
      nvar,
      ncon,
      lvar,
      uvar,
      lcon,
      ucon,
      jrows,
      jcols,
      nnzj,
      hrows,
      hcols,
      nnzh,
      c_objective_hs71,
      c_constraints_hs71,
      c_objective_gradient_hs71,
      c_jacobian_hs71,
      nothing,
      c_jacobian_operator_hs71,
      c_jacobian_transposed_operator_hs71,
      nothing,
    )

    uno_set_initial_primal_iterate(model, x0)
    uno_set_initial_dual_iterate(model, y0)

    solver = uno_solver()
    @test uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_string_option(solver, "hessian_model", "LBFGS") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

    optimization_status = UnoSolver.uno_get_optimization_status(solver)
    solution_status = UnoSolver.uno_get_solution_status(solver)
    solution_objective = UnoSolver.uno_get_solution_objective(solver)
    solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
    solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
    solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)
    hessian_model = UnoSolver.uno_get_solver_string_option(solver, "hessian_model")

    primal_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_primal_solution(solver, primal_solution)

    constraint_dual_solution = Vector{Float64}(undef, ncon)
    UnoSolver.uno_get_constraint_dual_solution(solver, constraint_dual_solution)

    lower_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

    upper_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

    @test optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test primal_solution[1] ≈ 1.0000000000000000 atol = 1e-5
    @test primal_solution[2] ≈ 4.7429996418092970 atol = 1e-5
    @test primal_solution[3] ≈ 3.8211499817883077 atol = 1e-5
    @test primal_solution[4] ≈ 1.3794082897556983 atol = 1e-5
    @test solution_objective ≈ 17.014017145179164 atol = 1e-5
    @test solution_primal_feasibility ≈ 0.0 atol = 1e-5
    @test solution_stationarity ≈ 0.0 atol = 1e-5
    @test solution_complementarity ≈ 0.0 atol = 1e-5
    @test hessian_model == "LBFGS"
  end

  @testset "uno" begin
    stats = uno(
      "NLP",
      true,
      nvar,
      ncon,
      lvar,
      uvar,
      lcon,
      ucon,
      jrows,
      jcols,
      nnzj,
      hrows,
      hcols,
      nnzh,
      c_objective_hs71,
      c_constraints_hs71,
      c_objective_gradient_hs71,
      c_jacobian_hs71,
      c_lagrangian_hessian_hs71,
      c_jacobian_operator_hs71,
      c_jacobian_transposed_operator_hs71,
      c_lagrangian_hessian_operator_hs71,
      nothing,
      'L',
      1,
      x0,
      y0;
      preset="filtersqp",
      print_solution=true,
    )

    @test stats.optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test stats.solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test stats.solution[1] ≈ 1.0000000000000000 atol = 1e-5
    @test stats.solution[2] ≈ 4.7429996418092970 atol = 1e-5
    @test stats.solution[3] ≈ 3.8211499817883077 atol = 1e-5
    @test stats.solution[4] ≈ 1.3794082897556983 atol = 1e-5
    @test stats.objective ≈ 17.014017145179164 atol = 1e-5
    @test stats.primal_feas ≈ 0.0 atol = 1e-5
    @test stats.dual_feas ≈ 0.0 atol = 1e-5
    @test stats.complementarity_feas ≈ 0.0 atol = 1e-5
  end
end

# hs5
# min sin(x1 + x2) + (x1 - x2)^2 - 1.5 * x1 + 2.5 * x2 + 1
# st  -1.5 <= x1 <= -3, 4 <= x2 <= 3
# Start at (0, 0)
# End at (-0.547..., -1.547...)

function c_objective_hs5(userdata::Nothing, x::Vector{Float64}, _context)
  f = sin(x[1] + x[2]) + (x[1] - x[2])^2 - 1.5 * x[1] + 2.5 * x[2] + 1.0
  return f
end

function c_objective_gradient_hs5(userdata::Nothing, g::Vector{Float64}, x::Vector{Float64}, _context)
  g[1] = cos(x[1] + x[2]) + 2 * (x[1] - x[2]) - 1.5
  g[2] = cos(x[1] + x[2]) - 2 * (x[1] - x[2]) + 2.5
  return g
end

function c_objective_hessian_hs5(
  userdata::Nothing,
  hvals::Vector{Float64},
  x::Vector{Float64},
  multipliers::Vector{Float64}, # ignored
  objective_multiplier::Float64,
  _context,
)
  # Only store the upper triangle part of the Hessian of the objective
  # Objective
  hvals[1] = objective_multiplier * (-sin(x[1] + x[2]) + 2)  # 1,1
  hvals[2] = objective_multiplier * (-sin(x[1] + x[2]) - 2)  # 1,2
  hvals[3] = objective_multiplier * (-sin(x[1] + x[2]) + 2)  # 2,2
  return hvals
end

function c_objective_hessian_operator_hs5(
  userdata::Nothing,
  Hv::Vector{Float64},
  x::Vector{Float64},
  objective_multiplier::Float64,
  multipliers::Vector{Float64}, # ignored
  v::Vector{Float64},
  _context,
)
  # Objective
  Hv[1] = (-sin(x[1] + x[2]) * (v[1] + v[2]) + 2 * (v[1] - v[2])) * objective_multiplier
  Hv[2] = (-sin(x[1] + x[2]) * (v[1] + v[2]) + 2 * (v[2] - v[1])) * objective_multiplier
  return Hv
end

# Sparsity pattern of the Hessian of the objective
function sparsity_pattern_objective_hessian_hs5()
  nnzh = 3
  hrows = Vector{Cint}(undef, nnzh)
  hcols = Vector{Cint}(undef, nnzh)
  # Symmetric matrix, fill the upper right triangle only
  idx = 1
  for row in 1:2
    for col in row:2
      hrows[idx] = row
      hcols[idx] = col
      idx += 1
    end
  end
  return hrows, hcols, nnzh
end

@testset "hs5" begin
  nvar = 2
  lvar = Float64[-1.5, -3.0]
  uvar = Float64[4.0, 3.0]

  hrows, hcols, nnzh = sparsity_pattern_objective_hessian_hs5()

  x0 = Float64[0.0, 0.0]

  @testset "uno_model -- uno_solver -- uno_optimize" begin
    model = uno_model(
      "NLP",
      true,
      nvar,
      lvar,
      uvar,
      hrows,
      hcols,
      nnzh,
      c_objective_hs5,
      c_objective_gradient_hs5,
      c_objective_hessian_hs5,
      c_objective_hessian_operator_hs5,
      nothing,
      'U',
      1,
    )

    uno_set_initial_primal_iterate(model, x0)

    # code coverage
    uno_set_variables_lower_bounds(model, lvar)
    uno_set_variables_upper_bounds(model, uvar)
    for i = 1:nvar
      UnoSolver.uno_set_variable_lower_bound(model, i, lvar[i])
      UnoSolver.uno_set_variable_upper_bound(model, i, uvar[i])
    end

    solver = uno_solver()
    @test uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

    optimization_status = UnoSolver.uno_get_optimization_status(solver)
    solution_status = UnoSolver.uno_get_solution_status(solver)
    solution_objective = UnoSolver.uno_get_solution_objective(solver)
    solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
    solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
    solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)
    hessian_model = UnoSolver.uno_get_solver_string_option(solver, "hessian_model")

    primal_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_primal_solution(solver, primal_solution)

    lower_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

    upper_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

    @test optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test primal_solution[1] ≈ -0.5471975484809134 atol = 1e-5
    @test primal_solution[2] ≈ -1.5471975484809133 atol = 1e-5
    @test solution_objective ≈ -1.9132229549810362 atol = 1e-5
    @test solution_primal_feasibility ≈ 0.0 atol = 1e-5
    @test solution_stationarity ≈ 0.0 atol = 1e-5
    @test solution_complementarity ≈ 0.0 atol = 1e-5
    @test hessian_model == "exact"
  end

  @testset "L-BFGS with preset=filtersqp" begin
    model = uno_model(
      "NLP",
      true,
      nvar,
      lvar,
      uvar,
      hrows,
      hcols,
      nnzh,
      c_objective_hs5,
      c_objective_gradient_hs5,
      nothing,
      nothing,
      nothing,
      'U',
      1,
    )

    uno_set_initial_primal_iterate(model, x0)

    solver = uno_solver()
    @test uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_set_solver_string_option(solver, "hessian_model", "LBFGS") == UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS

    optimization_status = UnoSolver.uno_get_optimization_status(solver)
    solution_status = UnoSolver.uno_get_solution_status(solver)
    solution_objective = UnoSolver.uno_get_solution_objective(solver)
    solution_primal_feasibility = UnoSolver.uno_get_solution_primal_feasibility(solver)
    solution_stationarity = UnoSolver.uno_get_solution_stationarity(solver)
    solution_complementarity = UnoSolver.uno_get_solution_complementarity(solver)
    hessian_model = UnoSolver.uno_get_solver_string_option(solver, "hessian_model")

    primal_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_primal_solution(solver, primal_solution)

    lower_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_lower_bound_dual_solution(solver, lower_bound_dual_solution)

    upper_bound_dual_solution = Vector{Float64}(undef, nvar)
    UnoSolver.uno_get_upper_bound_dual_solution(solver, upper_bound_dual_solution)

    @test optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test primal_solution[1] ≈ -0.5471975484809134 atol = 1e-5
    @test primal_solution[2] ≈ -1.5471975484809133 atol = 1e-5
    @test solution_objective ≈ -1.9132229549810362 atol = 1e-5
    @test solution_primal_feasibility ≈ 0.0 atol = 1e-5
    @test solution_stationarity ≈ 0.0 atol = 1e-5
    @test solution_complementarity ≈ 0.0 atol = 1e-5
    @test hessian_model == "LBFGS"
  end

  @testset "uno" begin
    stats = uno(
      "NLP",
      true,
      nvar,
      lvar,
      uvar,
      hrows,
      hcols,
      nnzh,
      c_objective_hs5,
      c_objective_gradient_hs5,
      c_objective_hessian_hs5,
      c_objective_hessian_operator_hs5,
      nothing,
      'U',
      1,
      x0,
      preset="filtersqp",
      print_solution=true,
    )

    @test stats.optimization_status == 0  # UNO_OPTIMIZATION_SUCCESS
    @test stats.solution_status == 1      # UNO_SOLUTION_FEASIBLE_KKT_POINT
    @test stats.solution[1] ≈ -0.5471975484809134 atol = 1e-5
    @test stats.solution[2] ≈ -1.5471975484809133 atol = 1e-5
    @test stats.objective ≈ -1.9132229549810362 atol = 1e-5
    @test stats.primal_feas ≈ 0.0 atol = 1e-5
    @test stats.dual_feas ≈ 0.0 atol = 1e-5
    @test stats.complementarity_feas ≈ 0.0 atol = 1e-5
  end
end

@testset "Options -- status codes" begin
  solver = uno_solver()
  @test uno_set_solver_integer_option(solver, "max_iterations", Cint(50)) == UnoSolver.UNO_STATUS_SUCCESS
  @test uno_set_solver_double_option(solver, "primal_tolerance", 1e-6) == UnoSolver.UNO_STATUS_SUCCESS
  @test uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
  @test uno_set_solver_string_option(solver, "hessian_model", "LBFGS") == UnoSolver.UNO_STATUS_SUCCESS
  @test uno_set_solver_integer_option(solver, "max_iteration", Cint(50)) == UnoSolver.UNO_STATUS_NOT_FOUND
  @test uno_set_solver_double_option(solver, "max_iterations", 50.0) == UnoSolver.UNO_STATUS_WRONG_TYPE
  @test uno_set_solver_string_option(solver, "logger", "SOLENT") == UnoSolver.UNO_STATUS_INVALID_VALUE
  @test uno_set_solver_preset(solver, "snopt") == UnoSolver.UNO_STATUS_INVALID_VALUE
  @test UnoSolver.uno_load_solver_option_file(solver, "this_option_file_does_not_exist.opt") == UnoSolver.UNO_STATUS_INVALID_FILE
  @test uno_set_solver_integer_option(C_NULL, "max_iterations", Cint(50)) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT
  option_type = Ref{Cint}(-2)
  @test UnoSolver.uno_get_option_type("logger", option_type) == UnoSolver.UNO_STATUS_SUCCESS
  @test option_type[] == UnoSolver.UNO_OPTION_TYPE_STRING
  @test UnoSolver.uno_get_option_type("loger", option_type) == UnoSolver.UNO_STATUS_NOT_FOUND
  # the creation functions return a status code and write the handle
  c_model = Ref{Ptr{Cvoid}}(C_NULL)
  @test UnoSolver.uno_create_unconstrained_model(Cint(-1), Cint(1), UnoSolver.UNO_ONE_BASED_INDEXING, c_model) ==
    UnoSolver.UNO_STATUS_INVALID_VALUE
  @test c_model[] == C_NULL
end

# https://github.com/cvanaret/Uno/issues/1070: a typo in an option value used to abort the Julia process
@testset "Options -- invalid value (issue 1070)" begin
  @test_throws ErrorException uno_solver(logger="SOLENT")
  @test_throws ErrorException uno_solver(loger="SILENT")
  @test_throws ErrorException uno_solver(preset="snopt")
  @test_throws ErrorException uno_solver(max_iterations=1.5)
  solver = uno_solver(logger="SILENT", max_iterations=100)
  @test UnoSolver.uno_get_solver_string_option(solver, "logger") == "SILENT"
end

@testset "Strings -- maximum length" begin
  max_length = UnoSolver.UNO_MAX_STRING_LENGTH
  solver = uno_solver()
  @test uno_set_solver_string_option(solver, "libhsl_path", "a"^max_length) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_solver_string_option(solver, "libhsl_path") == "a"^max_length
  @test uno_set_solver_string_option(solver, "libhsl_path", "a"^(max_length + 1)) == UnoSolver.UNO_STATUS_INVALID_VALUE
  @test uno_set_solver_integer_option(solver, "a"^(max_length + 1), Cint(1)) == UnoSolver.UNO_STATUS_NOT_FOUND
  @test UnoSolver.uno_get_solver_string_option(solver, "libhsl_path") == "a"^max_length # unchanged
  # a null character would truncate the string: rejected by the conversion to Cstring
  @test_throws ArgumentError uno_set_solver_string_option(solver, "libhsl_path", "lib\0hsl.so")
  # the error message does not echo a long value
  message = try
    uno_solver(libhsl_path="a"^1_000_000)
    ""
  catch exception
    sprint(showerror, exception)
  end
  @test 0 < length(message) < 300

  # the model name is checked before the C model is created
  objective(userdata, x, _context) = (x[1] - 1.0)^2
  function gradient(userdata, g, x, _context)
    g[1] = 2.0 * (x[1] - 1.0)
    return g
  end
  named_model(name) = uno_model("NLP", true, 1, 0, [-Inf], [Inf], Float64[], Float64[], Cint[], Cint[], 0, Cint[], Cint[],
                                0, objective, nothing, gradient, nothing, nothing, nothing, nothing, nothing, nothing, 'L',
                                1, nothing, nothing, name)
  @test named_model("a"^max_length) isa UnoSolver.Model
  @test_throws ArgumentError named_model("a"^(max_length + 1))
  @test_throws ArgumentError named_model("a\0b")
end

# https://github.com/cvanaret/Uno/issues/925: the getters used to throw for the options without a value
@testset "Options -- getters (issue 925)" begin
  solver = uno_solver()
  @test uno_set_solver_integer_option(solver, "max_iterations", Cint(50)) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_solver_integer_option(solver, "max_iterations") == 50
  @test UnoSolver.uno_get_solver_double_option(solver, "primal_tolerance") > 0.0
  @test UnoSolver.uno_get_solver_bool_option(solver, "print_solution") isa Bool
  @test UnoSolver.uno_get_solver_string_option(solver, "logger") == "INFO"
  @test UnoSolver.uno_get_solver_option(solver, "max_iterations") == 50

  # the options set by the "auto" preset have no value before the solve
  @test UnoSolver.uno_get_solver_string_option(solver, "globalization_mechanism") === nothing
  @test UnoSolver.uno_get_solver_string_option(solver, "option_file") === nothing
  @test uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_solver_string_option(solver, "globalization_mechanism") == "TR"

  # errors
  @test_throws ErrorException UnoSolver.uno_get_solver_integer_option(solver, "max_iteration")
  @test_throws ErrorException UnoSolver.uno_get_solver_double_option(solver, "max_iterations")
  @test_throws ErrorException UnoSolver.uno_get_solver_option(solver, "max_iteration")

  # every option can be queried
  number_options = UnoSolver.uno_get_number_options()
  @test number_options > 0
  option_name = Ref{Cstring}(C_NULL)
  option_type = Ref{Cint}(UnoSolver.UNO_OPTION_TYPE_NOT_FOUND)
  for index in 0:number_options-1
    @test UnoSolver.uno_get_option(Cint(index), option_name, option_type) == UnoSolver.UNO_STATUS_SUCCESS
    name = unsafe_string(option_name[])
    type = Ref{Cint}(UnoSolver.UNO_OPTION_TYPE_NOT_FOUND)
    @test UnoSolver.uno_get_option_type(name, type) == UnoSolver.UNO_STATUS_SUCCESS
    @test option_type[] == type[]
    UnoSolver.uno_get_solver_option(solver, name)
  end
  @test UnoSolver.uno_get_option(Cint(number_options), option_name, option_type) == UnoSolver.UNO_STATUS_INVALID_INDEX
  # high-level listing: name => Julia type, sorted by name
  options = uno_options()
  @test length(options) == number_options
  @test issorted(first.(options))
  @test allunique(first.(options))
  option_types = Dict(options)
  @test option_types["max_iterations"] == Cint
  @test option_types["primal_tolerance"] == Cdouble
  @test option_types["print_solution"] == Bool
  @test option_types["preset"] == String
  for (name, type) in options
    value = UnoSolver.uno_get_solver_option(solver, name)
    @test value === nothing || value isa type
  end

  # low-level status codes: the value is untouched if the getter fails
  value = Ref{Cint}(-1)
  @test UnoSolver.uno_get_solver_integer_option(C_NULL, "max_iterations", value) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT
  @test UnoSolver.uno_get_solver_integer_option(solver, "max_iteration", value) == UnoSolver.UNO_STATUS_NOT_FOUND
  @test UnoSolver.uno_get_solver_integer_option(solver, "primal_tolerance", value) == UnoSolver.UNO_STATUS_WRONG_TYPE
  @test value[] == -1
  string_value = Ref{Cstring}(C_NULL)
  solver_auto = uno_solver()
  @test UnoSolver.uno_get_solver_string_option(solver_auto, "hessian_model", string_value) == UnoSolver.UNO_STATUS_NOT_SET
  @test string_value[] == C_NULL
end

@testset "Result -- status codes" begin
  # min (x1 - 1)^2 + (x2 - 2)^2
  objective(userdata, x, _context) = (x[1] - 1.0)^2 + (x[2] - 2.0)^2
  function gradient(userdata, g, x, _context)
    g[1] = 2.0 * (x[1] - 1.0)
    g[2] = 2.0 * (x[2] - 2.0)
    return g
  end
  function hessian(userdata, hvals, x, multipliers, objective_multiplier, _context)
    hvals[1] = 2.0 * objective_multiplier
    hvals[2] = 2.0 * objective_multiplier
    return hvals
  end
  model = uno_model("NLP", true, 2, [-Inf, -Inf], [Inf, Inf], Cint[1, 2], Cint[1, 2], 2, objective, gradient, hessian,
                    nothing)
  solver = uno_solver(logger="SILENT", preset="filtersqp")

  # no result before the solve
  @test !UnoSolver.uno_has_result(solver)
  @test_throws ErrorException UnoSolver.uno_get_solution_objective(solver)
  @test_throws ErrorException UnoSolver.uno_get_primal_solution(solver, zeros(2))
  @test_throws ErrorException uno_get_method_description(solver)
  value = Ref{Cdouble}(-1.0)
  @test UnoSolver.uno_get_solution_objective(solver.c_solver, value) == UnoSolver.UNO_STATUS_NOT_AVAILABLE
  @test value[] == -1.0
  @test UnoSolver.uno_get_solution_objective(C_NULL, value) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT

  # uno_optimize returns a status code
  @test uno_optimize(C_NULL, model) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT
  @test uno_optimize(solver, C_NULL) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT
  @test !UnoSolver.uno_has_result(solver)
  @test UnoSolver.uno_status_string(UnoSolver.UNO_STATUS_INVALID_MODEL) ==
    "the model is incomplete or invalid"
  @test_throws ErrorException("Uno could not optimize the model: invalid argument.") UnoSolver._uno_check_optimize_status(
    UnoSolver.UNO_STATUS_INVALID_ARGUMENT)
  @test UnoSolver._uno_check_optimize_status(UnoSolver.UNO_STATUS_SUCCESS) === nothing

  # successful solve
  @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_has_result(solver)
  @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_SUCCESS
  @test UnoSolver.uno_get_solution_objective(solver) ≈ 0.0 atol = 1e-8
  x = UnoSolver.uno_get_primal_solution(solver, zeros(2))
  @test x ≈ [1.0, 2.0] atol = 1e-6
  # 1-based indexing in Julia
  @test UnoSolver.uno_get_primal_solution_component(solver, 2) == x[2]
  @test_throws ErrorException UnoSolver.uno_get_primal_solution_component(solver, 3)
  @test UnoSolver.uno_get_primal_solution_component(solver.c_solver, Cint(3), value) == UnoSolver.UNO_STATUS_INVALID_INDEX
  @test UnoSolver.uno_get_number_iterations(solver) > 0
  @test !isempty(uno_get_method_description(solver))
end

@testset "Result -- array sizes" begin
  # a solver reused for models of different dimensions: the vector getters check the size of the destination array
  # against the dimensions of the result, and uno_statistics allocates from the result
  objective2(userdata, x, _context) = (x[1] - 1.0)^2 + (x[2] - 2.0)^2
  function gradient2(userdata, g, x, _context)
    g[1] = 2.0 * (x[1] - 1.0)
    g[2] = 2.0 * (x[2] - 2.0)
    return g
  end
  function hessian2(userdata, hvals, x, multipliers, objective_multiplier, _context)
    hvals[1] = 2.0 * objective_multiplier
    hvals[2] = 2.0 * objective_multiplier
    return hvals
  end
  model2 = uno_model("NLP", true, 2, [-Inf, -Inf], [Inf, Inf], Cint[1, 2], Cint[1, 2], 2, objective2, gradient2,
                     hessian2, nothing)
  objective1(userdata, x, _context) = (x[1] - 3.0)^2
  function gradient1(userdata, g, x, _context)
    g[1] = 2.0 * (x[1] - 3.0)
    return g
  end
  function hessian1(userdata, hvals, x, multipliers, objective_multiplier, _context)
    hvals[1] = 2.0 * objective_multiplier
    return hvals
  end
  model1 = uno_model("NLP", true, 1, [-Inf], [Inf], Cint[1], Cint[1], 1, objective1, gradient1, hessian1, nothing)
  solver = uno_solver(logger="SILENT", preset="filtersqp")

  @test uno_optimize(solver, model2) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_solution_number_variables(solver) == 2
  @test UnoSolver.uno_get_solution_number_constraints(solver) == 0
  # a larger array is rejected before the copy, and left untouched
  oversized = fill(42.0, 3)
  @test_throws DimensionMismatch UnoSolver.uno_get_primal_solution(solver, oversized)
  @test oversized == fill(42.0, 3)
  @test_throws DimensionMismatch UnoSolver.uno_get_lower_bound_dual_solution(solver, zeros(1))
  @test UnoSolver.uno_get_primal_solution(solver, zeros(2)) ≈ [1.0, 2.0] atol = 1e-6
  # the C getter rejects a size that differs from the dimension of the result
  @test UnoSolver.uno_get_primal_solution(solver.c_solver, Cint(3), oversized) == UnoSolver.UNO_STATUS_INVALID_ARGUMENT
  @test oversized == fill(42.0, 3)

  # the solver is reused for the smaller model: a model of other dimensions is rejected by uno_statistics
  @test uno_optimize(solver, model1) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_solution_number_variables(solver) == 1
  @test_throws DimensionMismatch UnoSolver.uno_get_primal_solution(solver, zeros(2))
  @test_throws DimensionMismatch UnoSolver.uno_statistics(model2, solver)
  stats = UnoSolver.uno_statistics(model1, solver)
  @test length(stats.solution) == 1
  @test stats.solution[1] ≈ 3.0 atol = 1e-6
  @test isempty(stats.multipliers)
  @test UnoSolver.uno_get_constraint_dual_solution(solver, Float64[]) == Float64[]
end

@testset "Model -- no native model leaked by a failed construction" begin
  # the C model is created before the callbacks, the derivatives and the sign convention are set: a failure in between
  # must destroy it
  objective(userdata, x, _context) = (x[1] - 1.0)^2
  function gradient(userdata, g, x, _context)
    g[1] = 2.0 * (x[1] - 1.0)
    return g
  end
  function hessian(userdata, hvals, x, multipliers, objective_multiplier, _context)
    hvals[1] = 2.0 * objective_multiplier
    return hvals
  end
  GC.gc()
  live_models = UnoSolver.uno_number_live_models()
  for _ in 1:20
    # invalid Lagrangian sign convention (rejected by uno_set_lagrangian_sign_convention)
    @test_throws ErrorException uno_model("NLP", true, 1, [-Inf], [Inf], Cint[1], Cint[1], 1, objective, gradient,
                                          hessian, nothing, nothing, 'L', 0)
    # invalid Hessian triangle (rejected by uno_set_lagrangian_hessian)
    @test_throws ErrorException uno_model("NLP", true, 1, [-Inf], [Inf], Cint[1], Cint[1], 1, objective, gradient,
                                          hessian, nothing, nothing, 'X')
  end
  # the failed constructions destroyed their native models immediately (no finalizer needed)
  @test UnoSolver.uno_number_live_models() == live_models
  model = uno_model("NLP", true, 1, [-Inf], [Inf], Cint[1], Cint[1], 1, objective, gradient, hessian, nothing)
  @test UnoSolver.uno_number_live_models() == live_models + 1
  UnoSolver.uno_destroy_model(model)
  @test UnoSolver.uno_number_live_models() == live_models
end

# the solver callbacks of the C API receive an opaque iterate that is queried with uno_iterate_get_*.
# user_data is a vector of counters: [notify calls, termination calls, termination call at which to stop (0: never)]
function _notify_iterate(iterate::Ptr{Cvoid}, user_data::Ptr{Cvoid})::Cvoid
  counts = unsafe_pointer_to_objref(user_data)::Vector{Int}
  number_variables = Ref{Cint}(0)
  if UnoSolver.uno_iterate_get_number_variables(iterate, number_variables) == UnoSolver.UNO_STATUS_SUCCESS
    primals = zeros(number_variables[])
    if UnoSolver.uno_iterate_get_primals(iterate, primals) == UnoSolver.UNO_STATUS_SUCCESS
      counts[1] += 1
    end
  end
  return nothing
end

function _terminate_iterate(iterate::Ptr{Cvoid}, user_data::Ptr{Cvoid})::Cint
  counts = unsafe_pointer_to_objref(user_data)::Vector{Int}
  stationarity = Ref{Cdouble}(-1.0)
  UnoSolver.uno_iterate_get_stationarity(iterate, stationarity) == UnoSolver.UNO_STATUS_SUCCESS || return Cint(1)
  counts[2] += 1
  return (counts[2] == counts[3]) ? Cint(1) : Cint(0)
end

@testset "Evaluation contexts" begin
  # Rosenbrock function with exact Hessian: the callbacks attach a workspace (the last point) to their context
  workspaces = Ref(0)
  hessian_evaluations = Ref(0)
  hessian_evaluations_at_last_point = Ref(0)
  function record(x, context)
    @test context isa UnoSolver.EvaluationContext
    if isnothing(context.workspace)
      context.workspace = Ref(Float64[])
      workspaces[] += 1
    end
    context.workspace[] = copy(x)
    return
  end
  function objective(userdata, x, context)
    record(x, context)
    return (1.0 - x[1])^2 + 100.0 * (x[2] - x[1]^2)^2
  end
  function gradient(userdata, g, x, context)
    record(x, context)
    g[1] = -2.0 * (1.0 - x[1]) - 400.0 * x[1] * (x[2] - x[1]^2)
    g[2] = 200.0 * (x[2] - x[1]^2)
    return g
  end
  function hessian(userdata, hvals, x, multipliers, objective_multiplier, context)
    # on this problem, the Hessian is evaluated at the current iterate in the context in which it was evaluated: the
    # point of the previous evaluation in the context is the same, even when trial iterates were evaluated in between
    # (in another context). This is the expected behavior here, not a guarantee of the API: the callbacks must still
    # check x
    hessian_evaluations[] += 1
    if !isnothing(context.workspace) && context.workspace[] == x
      hessian_evaluations_at_last_point[] += 1
    end
    record(x, context)
    hvals[1] = objective_multiplier * (2.0 - 400.0 * x[2] + 1200.0 * x[1]^2)
    hvals[2] = objective_multiplier * (-400.0 * x[1])
    hvals[3] = objective_multiplier * 200.0
    return hvals
  end
  model = uno_model("NLP", true, 2, [-Inf, -Inf], [Inf, Inf], Cint[1, 2, 2], Cint[1, 1, 2], 3, objective, gradient,
                    hessian, nothing, nothing, 'L', 1, [-1.2, 1.0])
  solver = uno_solver(logger="SILENT", preset="filtersqp")
  @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_SUCCESS
  # at least the contexts of the current and the trial iterates
  @test workspaces[] >= 2
  @test hessian_evaluations[] > 0
  @test hessian_evaluations_at_last_point[] == hessian_evaluations[]
  # the Julia contexts are released when Uno destroys its contexts (before uno_optimize returns)
  @test isempty(model.contexts)
end

@testset "Solver callbacks" begin
  # Rosenbrock function without Hessian (L-BFGS): several iterations
  objective(userdata, x, _context) = (1.0 - x[1])^2 + 100.0 * (x[2] - x[1]^2)^2
  function gradient(userdata, g, x, _context)
    g[1] = -2.0 * (1.0 - x[1]) - 400.0 * x[1] * (x[2] - x[1]^2)
    g[2] = 200.0 * (x[2] - x[1]^2)
    return g
  end
  model = uno_model("NLP", true, 2, [-Inf, -Inf], [Inf, Inf], Cint[], Cint[], 0, objective, gradient, nothing, nothing,
                    nothing, 'L', 1, [-1.2, 1.0])
  solver = uno_solver(logger="SILENT", preset="filtersqp")
  notify = @cfunction(_notify_iterate, Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}))
  terminate = @cfunction(_terminate_iterate, Cint, (Ptr{Cvoid}, Ptr{Cvoid}))

  # both callbacks are called
  counts = [0, 0, 0]
  GC.@preserve counts begin
    @test UnoSolver.uno_set_solver_callbacks(solver.c_solver, notify, terminate, pointer_from_objref(counts)) ==
      UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
  end
  @test counts[1] > 0
  @test counts[2] > 0
  @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_SUCCESS

  # a nonzero return value of the termination callback stops the optimization
  counts = [0, 0, 1]
  GC.@preserve counts begin
    @test UnoSolver.uno_set_solver_callbacks(solver.c_solver, C_NULL, terminate, pointer_from_objref(counts)) ==
      UnoSolver.UNO_STATUS_SUCCESS
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
  end
  @test counts[1] == 0
  @test counts[2] == 1
  @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_USER_TERMINATION
  @test UnoSolver.uno_set_solver_callbacks(solver.c_solver, C_NULL, C_NULL, C_NULL) == UnoSolver.UNO_STATUS_SUCCESS
end

@testset "Exceptions thrown by the evaluation callbacks" begin
  # Rosenbrock function without Hessian (L-BFGS). The objective throws "exception" at its "fail_at"-th call
  function rosenbrock_model(exception, fail_at)
    calls = Ref(0)
    function objective(userdata, x, _context)
      calls[] += 1
      calls[] == fail_at && throw(exception)
      return (1.0 - x[1])^2 + 100.0 * (x[2] - x[1]^2)^2
    end
    function gradient(userdata, g, x, _context)
      g[1] = -2.0 * (1.0 - x[1]) - 400.0 * x[1] * (x[2] - x[1]^2)
      g[2] = 200.0 * (x[2] - x[1]^2)
      return g
    end
    model = uno_model("NLP", true, 2, [-Inf, -Inf], [Inf, Inf], Cint[], Cint[], 0, objective, gradient, nothing,
                      nothing, nothing, 'L', 1, [-1.2, 1.0])
    return model, calls
  end

  solver = uno_solver(logger="SILENT", preset="filtersqp")

  # evaluation errors: Uno recovers (e.g. by backtracking), no exception crosses uno_optimize
  for exception in (DomainError(-1.0, "log of a negative number"), OverflowError("overflow"), DivideError(),
                    UnoSolver.EvaluationError("cannot evaluate"))
    model, calls = rosenbrock_model(exception, 3)
    @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
    @test calls[] > 3
    @test UnoSolver.uno_get_optimization_status(solver) != UnoSolver.UNO_OPTIMIZATION_USER_TERMINATION
  end

  # any other exception stops the optimization and is rethrown by uno_optimize
  for exception in (ErrorException("bug in the callback"), ArgumentError("bad argument"), InterruptException())
    model, calls = rosenbrock_model(exception, 3)
    @test_throws typeof(exception) uno_optimize(solver, model)
    @test calls[] == 3
    @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_USER_TERMINATION
    @test isnothing(model.callback_error)
  end

  # the solver and the model remain usable: the exception did not unwind through Uno (which would leave the solver
  # busy, i.e. UNO_STATUS_BUSY)
  model, calls = rosenbrock_model(ErrorException("bug in the callback"), 3)
  @test_throws ErrorException uno_optimize(solver, model)
  @test uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
  @test UnoSolver.uno_get_optimization_status(solver) == UnoSolver.UNO_OPTIMIZATION_SUCCESS
end
