# UnoSolver.jl

[UnoSolver.jl](https://juliahub.com/ui/Packages/General/UnoSolver) is a Julia wrapper for Uno. The package has three components:

* a thin wrapper around the complete C API,
* an interface to [NLPModels.jl](https://github.com/JuliaSmoothOptimizers/NLPModels.jl) for solving any optimization problem following the API, such as [CUTEst](https://github.com/JuliaSmoothOptimizers/CUTEst.jl) problems,
* an interface to [MathOptInterface.jl](https://github.com/jump-dev/MathOptInterface.jl) for handling [JuMP](https://github.com/jump-dev/JuMP.jl) models.

This Julia interface is developed and maintained by [Alexis Montoison](https://github.com/amontoison) and [Charlie Vanaret](https://github.com/cvanaret).

## Installation

`UnoSolver.jl` is a registered Julia package, it can be installed and tested through the Julia package manager.

```julia
julia> using Pkg
julia> Pkg.add("UnoSolver")
julia> Pkg.test("UnoSolver")
```

## Getting started

To get started with Uno, check out the [official documentation](https://unosolver.readthedocs.io/en/latest).

## Examples

Below are examples showing how to use `UnoSolver.jl` with the interfaces for `NLPModels.jl` and `MathOptInterface.jl`.

```julia
using UnoSolver, CUTEst

nlp = CUTEstModel{Float64}("HS15")
stats = uno(nlp, preset="filtersqp", print_solution=true, logger="INFO")
model, solver = stats.model, stats.solver

primal_solution = stats.solution
constraint_dual_solution = stats.multipliers
lower_bound_dual_solution = stats.multipliers_L
upper_bound_dual_solution = stats.multipliers_U

timer = stats.elapsed_time
solution_objective = stats.objective
solution_primal_feasibility = stats.primal_feas
solution_stationarity = stats.dual_feas
solution_complementarity = stats.complementarity_feas

niter = stats.iter
nsub = stats.number_subproblem_solved_evaluations

optimization_status = stats.optimization_status
solution_status = stats.solution_status

number_objective_evaluations = stats.number_objective_evaluations
number_constraint_evaluations = stats.number_constraint_evaluations
number_objective_gradient_evaluations = stats.number_objective_gradient_evaluations
number_jacobian_evaluations = stats.number_jacobian_evaluations
number_hessian_evaluations = stats.number_hessian_evaluations
```

```julia
using UnoSolver, JuMP

jump_model = Model(() -> UnoSolver.Optimizer(preset="filtersqp"))
x0 = [-2, 1]
uvar = [0.5, Inf]
@variable(jump_model, x[i = 1:2] ≤ uvar[i], start = x0[i])
@objective(jump_model, Min, 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2)
@constraint(jump_model, x[1] * x[2] - 1 ≥ 0)
@constraint(jump_model, x[1] + x[2]^2 ≥ 0)

optimize!(jump_model)

termination_status(jump_model)  # solver termination status
objective_value(jump_model)     # objective value
value.(x)                       # primal solution
```

If you encounter any issues with the interface for JuMP problems, please [open an issue](https://github.com/cvanaret/Uno/issues) so we can fix it.
As a temporary workaround, you can use [NLPModelsJuMP.jl](https://github.com/JuliaSmoothOptimizers/NLPModelsJuMP.jl) to wrap a JuMP model into a `MathOptNLPModel`:

```julia
using UnoSolver, NLPModelsJuMP

nlp = MathOptNLPModel(jump_model)

model = uno_model(nlp)
solver = uno_solver()
@assert uno_set_solver_preset(solver, "filtersqp") == UnoSolver.UNO_STATUS_SUCCESS
@assert uno_set_solver_bool_option(solver, "print_solution", true) == UnoSolver.UNO_STATUS_SUCCESS
@assert uno_optimize(solver, model) == UnoSolver.UNO_STATUS_SUCCESS
stats = uno_statistics(model, solver)
```

## Evaluation contexts

The evaluation callbacks passed to `uno_model` receive the evaluation context of the evaluated point
(`UnoSolver.EvaluationContext`) as their last argument, e.g. `eval_objective(user_model, x, context)` or
`eval_gradient(user_model, g, x, context)`. The points that Uno holds at the same time (e.g. the current iterate and
the trial iterate) are evaluated in different contexts: a callback can keep the quantities computed at a point (e.g. a
simulation, or subexpressions shared by several functions) in `context.workspace` (`nothing` in a new context), and the
evaluation of a trial iterate does not overwrite those of the current iterate.

**The callbacks must check whether `x` is new.** A context is not bound to a point: it may be reused for another point
(e.g. the next trial iterate), and a point copied by Uno (e.g. an accepted trial iterate, or an iterate to which Uno
reverts) may be evaluated in a context that holds the quantities of another point. Store the point with the quantities,
compare `x` with it, and recompute the quantities if `x` is new (`x` is owned by Uno: store a copy). The order of the
callbacks is not specified either: mark all the stored quantities invalid when `x` is new, and mark each one valid once
it is computed successfully. The other inputs (the multipliers, the vector of the operators) may change while `x` does
not:
```julia
function eval_objective(user_model, x, context)
  if isnothing(context.workspace) || context.workspace.x != x
    context.workspace = (x = copy(x), objective = Ref{Union{Nothing, Float64}}(nothing))
  end
  if isnothing(context.workspace.objective[])
    context.workspace.objective[] = expensive_objective(x) # user function
  end
  return context.workspace.objective[]
end
```
Uno destroys its contexts before `uno_optimize` returns: the Julia contexts are then no longer used by Uno.

## Exceptions thrown by the callbacks

An exception thrown by an evaluation callback (objective, constraints, derivatives) never unwinds through Uno:
- a `DomainError` (e.g. `log(-1.0)`), an `OverflowError`, a `DivideError` or a `UnoSolver.EvaluationError` is an
  evaluation error: Uno recovers, for example by backtracking to a closer point;
- any other exception (e.g. an `InterruptException`) stops the optimization (optimization status
  `UNO_OPTIMIZATION_USER_TERMINATION`), and is rethrown by `uno_optimize`.

## Listing the options

`uno_options()` returns the Uno options as a vector of `option_name => option_type` pairs, sorted by name. The type is the Julia type of the values of the option (`Cint`, `Cdouble`, `Bool` or `String`):

```julia
using UnoSolver

for (option_name, option_type) in uno_options()
  println(option_name, ": ", option_type)
end

option_types = Dict(uno_options())  # option name => type
option_types["max_iterations"]      # Int32
```

`uno_get_solver_option(solver, option_name)` returns the value of an option, or `nothing` if the option has no value (the typed getters `uno_get_solver_integer_option`, `uno_get_solver_double_option`, `uno_get_solver_bool_option` and `uno_get_solver_string_option` are also available). Before an optimization, it is the value set by the user, then the value of the preset, then the default value. After an optimization, and until an option is set, it is the value used by the optimization: this includes the values picked by the `auto` preset for the model and the options overridden by the solver (e.g. `constraint_relaxation_strategy` for an unconstrained model):

```julia
for (option_name, _) in uno_options()
  println(option_name, ": ", uno_get_solver_option(solver, option_name))
end
```

With JuMP, `get_attribute(jump_model, "max_iterations")` (or `MOI.get(model, MOI.RawOptimizerAttribute("max_iterations"))`) returns the value of an option: after `optimize!`, and until an option is set (including with `set_silent`/`unset_silent` or `set_time_limit_sec`) or the model is modified, the value used by the optimization. Otherwise, the value set with `set_attribute`, as given, then the value that `optimize!` would use (the logger given by `set_silent`, the value of the preset, then the default value). After `optimize!`, the values have the types listed by `uno_options()` (e.g. `Int32` for `max_iterations`).

## Linear solvers

`UnoSolver.jl` supports a number of linear solvers. If not specified by the user, the default linear solver is picked in this order (if available): MA57, MA27, MA86, MUMPS, SSIDS, HiPO, smf.

### LibHSL

We highly recommend downloading the latest release of [libHSL](https://licences.stfc.ac.uk/products/Software/HSL/LibHSL) and installing the official version of `HSL_jll.jl` into your current environment using:
```julia
import Pkg
Pkg.develop(path = "/full/path/to/HSL_jll.jl")
```

This optional dependency provides access to more reliable and powerful linear solvers. Currently, `UnoSolver.jl` supports `MA27`, `MA57`, and `MA86`.
Pick a linear solver by setting the `linear_solver` attribute:
```julia
using JuMP, UnoSolver
import HSL_jll
model = Model(() -> UnoSolver.Optimizer(preset="ipopt"))
set_attribute(model, "linear_solver", "MA57")
```

### MUMPS

MUMPS can be used by setting the `linear_solver` attribute:
```julia
using JuMP, UnoSolver
model = Model(() -> UnoSolver.Optimizer(preset="ipopt"))
set_attribute(model, "linear_solver", "MUMPS")
```

### SSIDS

SPRAL's SSIDS solver can be used by setting the `linear_solver` attribute:
```julia
using JuMP, UnoSolver
model = Model(() -> UnoSolver.Optimizer(preset="ipopt"))
set_attribute(model, "linear_solver", "SSIDS")
```

`SPRAL_jll` was compiled with OpenMP and requires the following environment variables to be set:
```
OMP_CANCELLATION=TRUE
OMP_PROC_BIND=TRUE
```

## QP solvers

If not specified by the user, the default QP solver is BQPD.

### BQPD

BQPD can be used by setting the `QP_solver` attribute:
```julia
using JuMP, UnoSolver
model = Model(() -> UnoSolver.Optimizer(preset="filtersqp"))
set_attribute(model, "QP_solver", "BQPD")
```

## LP solvers

If not specified by the user, the default LP solver is BQPD.

### BQPD

BQPD can be used by setting the `LP_solver` attribute:
```julia
using JuMP, UnoSolver
model = Model(() -> UnoSolver.Optimizer(preset="filterslp"))
set_attribute(model, "LP_solver", "BQPD")
```

### HiGHS

HiGHS can be used by setting the `LP_solver` attribute:
```julia
using JuMP, UnoSolver
model = Model(() -> UnoSolver.Optimizer(preset="filterslp"))
set_attribute(model, "LP_solver", "HIGHS")
```

## BLAS and LAPACK demuxer

`Uno_jll.jl` is compiled with [libblastrampoline](https://github.com/JuliaLinearAlgebra/libblastrampoline) (LBT), a library that can switch between BLAS and LAPACK backends at runtime, such as Intel MKL (Intel CPUs), AOCL (AMD CPUs), and Apple Accelerate (Apple Silicon).
Because Uno and the linear solvers heavily rely on BLAS and LAPACK routines, using an optimized backend for a particular platform can improve the performance.
The default BLAS and LAPACK backend used in the Julia interface `UnoSolver.jl` is [OpenBLAS](https://github.com/OpenMathLib/OpenBLAS).

### Display backends

You can check which backends are currently loaded with:

```julia
import LinearAlgebra
LinearAlgebra.BLAS.lbt_get_config()
```
If no `BLAS` or `LAPACK` library compiled with 32-bit integers (`LP64`) is available, `UnoSolver.jl` will automatically load a compatible version of `OpenBLAS`.
You can run the command again after `using UnoSolver` to verify which backend is in use.

### Sequential BLAS and LAPACK

If you have the LP64 reference versions of [BLAS and LAPACK](https://github.com/Reference-LAPACK/lapack) installed, you can switch to the sequential backends by running:

```julia
using ReferenceBLAS32_jll, LAPACK32_jll
LinearAlgebra.BLAS.lbt_forward(libblas32)
LinearAlgebra.BLAS.lbt_forward(liblapack32)
using UnoSolver
```

### MKL

If you have [MKL.jl](https://github.com/JuliaLinearAlgebra/MKL.jl) installed,
switch to MKL by adding `using MKL` to your code:

```julia
using MKL
using UnoSolver
```

### AOCL

If you have [AOCL.jl](https://github.com/JuliaLinearAlgebra/AOCL.jl) installed,
switch to AOCL by adding `using AOCL` to your code:

```julia
using AOCL
using UnoSolver
```

### AppleAccelerate

If you are using macOS v13.4 or later and you have [AppleAccelerate.jl](https://github.com/JuliaLinearAlgebra/AppleAccelerate.jl) installed, add `using AppleAccelerate` to your code:

```julia
using AppleAccelerate
using UnoSolver
```
