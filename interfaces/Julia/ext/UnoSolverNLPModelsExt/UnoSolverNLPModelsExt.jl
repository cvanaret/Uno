module UnoSolverNLPModelsExt

import UnoSolver
import NLPModels
import NLPModels: AbstractNLPModel

function nlpmodels_objective(nlp::AbstractNLPModel{Float64, Vector{Float64}}, x::Vector{Float64}, _context)
  f = NLPModels.obj(nlp, x)
  return f
end

function nlpmodels_constraints(nlp::AbstractNLPModel{Float64, Vector{Float64}}, c::Vector{Float64}, x::Vector{Float64}, _context)
  NLPModels.cons!(nlp, x, c)
  return c
end

function nlpmodels_objective_gradient(nlp::AbstractNLPModel{Float64, Vector{Float64}}, g::Vector{Float64}, x::Vector{Float64},
                                      _context)
  NLPModels.grad!(nlp, x, g)
  return g
end

function nlpmodels_jacobian(nlp::AbstractNLPModel{Float64, Vector{Float64}}, jvals::Vector{Float64}, x::Vector{Float64}, _context)
  NLPModels.jac_coord!(nlp, x, jvals)
  return jvals
end

function nlpmodels_lagrangian_hessian(nlp::AbstractNLPModel{Float64, Vector{Float64}}, hvals::Vector{Float64}, x::Vector{Float64},
                                      multipliers::Vector{Float64}, objective_multiplier::Float64, _context)
  if nlp.meta.ncon == 0
    NLPModels.hess_coord!(nlp, x, hvals; obj_weight=objective_multiplier)
  else
    NLPModels.hess_coord!(nlp, x, multipliers, hvals; obj_weight=objective_multiplier)
  end
  return hvals
end

function nlpmodels_jacobian_operator(nlp::AbstractNLPModel{Float64, Vector{Float64}}, Jv::Vector{Float64}, x::Vector{Float64},
                                     v::Vector{Float64}, _context)
  NLPModels.jprod!(nlp, x, v, Jv)
  return Jv
end

function nlpmodels_jacobian_transposed_operator(nlp::AbstractNLPModel{Float64, Vector{Float64}}, Jtv::Vector{Float64},
                                                x::Vector{Float64}, v::Vector{Float64}, _context)
  NLPModels.jtprod!(nlp, x, v, Jtv)
  return Jtv
end

function nlpmodels_lagrangian_hessian_operator(nlp::AbstractNLPModel{Float64, Vector{Float64}}, Hv::Vector{Float64},
                                               x::Vector{Float64}, objective_multiplier::Float64, multipliers::Vector{Float64},
                                               v::Vector{Float64}, _context)
  if nlp.meta.ncon == 0
    NLPModels.hprod!(nlp, x, v, Hv; obj_weight=objective_multiplier)
  else
    NLPModels.hprod!(nlp, x, multipliers, v, Hv; obj_weight=objective_multiplier)
  end
  return Hv
end

function UnoSolver.uno_model(nlp::AbstractNLPModel{Float64, Vector{Float64}})
  @assert nlp.meta.grad_available && (nlp.meta.ncon == 0 || nlp.meta.jac_available)
  # without constraints, the Jacobian is not needed (its structure may not be implemented)
  jac_available = nlp.meta.jac_available && nlp.meta.ncon > 0
  if jac_available
    jrows, jcols = NLPModels.jac_structure(nlp)
  end
  if nlp.meta.hess_available
    hrows, hcols = NLPModels.hess_structure(nlp)
  end
  islp = nlp.meta.islp || (nlp.meta.hess_available && nlp.meta.nnzh == 0)
  problem_type = islp ? "LP" : "NLP"
  model = UnoSolver.uno_model(
    problem_type,
    nlp.meta.minimize,
    nlp.meta.nvar,
    nlp.meta.ncon,
    nlp.meta.lvar,
    nlp.meta.uvar,
    nlp.meta.lcon,
    nlp.meta.ucon,
    jac_available ? Cint.(jrows) : Cint[],
    jac_available ? Cint.(jcols) : Cint[],
    # the counts of the structures actually passed: the metadata keeps nominal counts (e.g. a dense lower triangle for
    # nnzh) even when a matrix is not available
    jac_available ? length(jrows) : 0,
    nlp.meta.hess_available ? Cint.(hrows) : Cint[],
    nlp.meta.hess_available ? Cint.(hcols) : Cint[],
    nlp.meta.hess_available ? length(hrows) : 0,
    nlpmodels_objective,
    nlp.meta.ncon > 0 ? nlpmodels_constraints : nothing,
    nlpmodels_objective_gradient,
    jac_available ? nlpmodels_jacobian : nothing,
    nlp.meta.hess_available ? nlpmodels_lagrangian_hessian : nothing,
    nlp.meta.jprod_available ? nlpmodels_jacobian_operator : nothing,
    nlp.meta.jtprod_available ? nlpmodels_jacobian_transposed_operator : nothing,
    nlp.meta.hprod_available ? nlpmodels_lagrangian_hessian_operator : nothing,
    nlp,
    'L',
    1,
    nlp.meta.x0,
    nlp.meta.y0,
    nlp.meta.name,
  )
  return model
end

function UnoSolver.uno(nlp::AbstractNLPModel{Float64, Vector{Float64}}; kwargs...)
  model = UnoSolver.uno_model(nlp)
  solver = UnoSolver.uno_solver(; kwargs...)
  UnoSolver._uno_check_optimize_status(UnoSolver.uno_optimize(solver, model))
  stats = UnoSolver.uno_statistics(model, solver)
  return stats
end

end  # module UnoSolverNLPModelsExt
