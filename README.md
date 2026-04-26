# Uno

Check out the [official documentation](https://unosolver.readthedocs.io) for instructions on how to compile Uno from source or use the precompiled libraries, and to get started with Uno.

## Unifying Nonlinear Optimization

Uno (Unifying Nonlinear Optimization) is a C++ framework for solving nonlinearly constrained optimization problems of the form:

$$
\begin{align}
\min_{x \in \mathbb{R}^n}  & ~f(x) \\
\text{s.t.}                & ~c_L \le c(x) \le c_U \\
                           & ~x_L \le x \le x_U \\
\end{align}
$$

where $f: \mathbb{R}^n \rightarrow \mathbb{R}$ and $c: \mathbb{R}^n \rightarrow \mathbb{R}^m$ are (ideally twice) continuously differentiable.

Uno unifies Lagrange-Newton methods that iteratively solve the optimality (KKT) conditions with Newton's method. The following methods are currently supported:

- Sequential (convex and nonconvex) Quadratic Programming (SQP) method
- primal-dual Interior-Point Method (IPM)
- Sequential Linear Programming (SLP)
- Newton's method for unconstrained optimization

Uno breaks down these methods into a set of common building blocks that interact with one another, such as constraint reformulation, step computation, and globalization. These strategies can be combined at runtime in various ways.

<p align="center">
   <img src="docs/figures/wheel.png" alt="Uno's wheel of strategies" width="40%" />
</p>

Uno can be used via its [AMPL/nl](interfaces/AMPL/README.md), [Julia](interfaces/Julia/README.md), [Python](interfaces/Python/README.md), [GEMSEO](interfaces/Python/README.md#scipy-and-gemseo-interfaces), [C](interfaces/C/README.md), and [Fortran](interfaces/Fortran/README.md) interfaces.

## How to support Uno

### Cite Uno

Our [theory paper](https://link.springer.com/article/10.1007/s12532-026-00310-9) published in Mathematical Programming Computation may be cited with the following BibTeX entry:

```
@article{VanaretLeyffer2026,
  author  = {Vanaret, Charlie and Leyffer, Sven},
  title   = {Implementing a unified solver for nonlinearly constrained optimization},
  journal = {Mathematical Programming Computation},
  year    = {2026},
  doi     = {10.1007/s12532-026-00310-9}
}
```

Our [software article](https://joss.theoj.org/papers/10.21105/joss.10229) published in the Journal of Open Source Software (JOSS) may be cited with the following BibTeX entry:

```
@article{VanaretMontoison2026,
  author    = {Vanaret, Charlie and Montoison, Alexis},
  title     = {Uno: a composable framework for nonlinearly constrained optimization},
  journal   = {Journal of Open Source Software},
  publisher = {The Open Journal},
  year      = {2026},
  volume    = {11},
  number    = {123},
  pages     = {10229},
  doi       = {10.21105/joss.10229}
}
```

## Who uses Uno?

Uno is currently used as a nonlinear optimization solver in: 
- [JuMP.jl](https://jump.dev/JuMP.jl/stable/installation/#Supported-solvers)
- [pyOptSparse](https://github.com/mdolab/pyoptsparse), an object-oriented framework for formulating and solving nonlinear constrained optimization problems in an efficient, reusable, and portable manner
- [DNLP](https://github.com/cvxgrp/DNLP/pull/119), an extension of [CVXPY](https://www.cvxpy.org/) to general nonlinear programming
- [Vecchia.jl](https://github.com/cgeoga/Vecchia.jl), a package for Gaussian processes approximation
- [control-toolbox](https://github.com/control-toolbox), a collection of Julia packages for mathematical control and its applications
- [FelooPy](https://www.linkedin.com/posts/k-tafakkori_optimization101-operationsresearch-decisionscience-activity-7397646574035697664-AzmK), a user-friendly tool for coding, modeling, and solving decision problems
- [IMPL &copy; /IMPL-DATA &copy;](https://www.linkedin.com/posts/jeffrey-dean-kelly-a5420a6a_releases-cvanaretuno-activity-7388564004585160704-WSxz/) by [Industrial Algorithms Limited](https://www.industrialgorithms.ca/), a modeling and solving platform used in the process industries especially suited for economic, efficiency and emissions optimization and estimation

and more to come:
- [CasADi](https://github.com/casadi/casadi/issues/3908)
- [Pyomo](https://github.com/cvanaret/Uno/issues/319)
- [Minotaur](https://github.com/cvanaret/Uno/issues/107)
- [NEOS Server](https://neos-server.org/neos/solvers/)

## Installation instructions

See the [INSTALL](INSTALL.md) file for instructions on how to compile Uno from source or use the precompiled libraries and executables.

## Interfaces

### AMPL/nl files
Uno's AMPL executable can be compiled via the command `make uno_ampl` and requires the [AMPL Solver Library (ASL)](https://www.netlib.org/ampl/solvers/). For more details, see the [README.md](interfaces/AMPL/README.md).

### Julia
Uno can be used from Julia in two ways:

1. **Pure Julia interface**:
   [UnoSolver.jl](https://github.com/cvanaret/Uno/tree/main/interfaces/Julia) is the native Julia interface to [Uno](https://github.com/cvanaret/Uno).
   It provides direct integration with the Julia optimization ecosystem through:
   - a thin wrapper around the full C API,
   - an interface to [NLPModels.jl](https://github.com/JuliaSmoothOptimizers/NLPModels.jl) for solving problems following the NLPModels API, such as [CUTEst](https://github.com/JuliaSmoothOptimizers/CUTEst.jl), [ADNLPModels.jl](https://github.com/JuliaSmoothOptimizers/ADNLPModels.jl), or [ExaModels.jl](https://github.com/exanauts/ExaModels.jl),
   - an interface to [MathOptInterface.jl](https://github.com/jump-dev/MathOptInterface.jl) for handling [JuMP](https://github.com/jump-dev/JuMP.jl) models.

   Under the hood, `UnoSolver.jl` uses precompiled shared libraries from [Uno_jll.jl](https://github.com/JuliaBinaryWrappers/Uno_jll.jl) while exposing a high-level Julia API.
   More details can be found in the [README](https://github.com/cvanaret/Uno/tree/main/interfaces/Julia) of `UnoSolver.jl`.
   This is the recommended way of using Uno in Julia.

2. **AMPL interface**:
   Alternatively, the executable `uno_ampl` can be installed via [Uno_jll.jl](https://github.com/JuliaBinaryWrappers/Uno_jll.jl) and used through [AmplNLWriter.jl](https://juliahub.com/ui/Packages/General/AmplNLWriter.jl).
   An example can be found [here](https://discourse.julialang.org/t/the-uno-unifying-nonconvex-optimization-solver/115883/21).

### Python
[unopy](https://pypi.org/project/unopy/) is Uno's registered Python package. For more details, see [README.md](interfaces/Python/README.md).

### C
Uno's C interface is compiled as part of the Uno library. For more details, see its [README.md](interfaces/C/README.md).
It may be modified in future minor releases.

### Fortran
Uno provides a native Fortran interface built on top of its C API using `iso_c_binding`.
It closely mirrors the C interface and is designed as a lightweight wrapper with minimal overhead, making it suitable for integration into existing Fortran codes while retaining full access to Uno's features.
For more details, see its [README.md](interfaces/Fortran/README.md).

### Rust
Uno provides a Rust interface (`uno_rs`) built on top of its C API using Rust's FFI.
It exposes high-level wrappers over the raw bindings in `ffi.rs`.
For more details, see its [README.md](interfaces/Rust/README.md).

## Latest results (August 13, 2025)

Uno presets have been tested against state-of-the-art solvers on 429 small problems of the [CUTEst benchmark](https://arnold-neumaier.at/glopt/coconut/Benchmark/Library2_new_v1.html).
The figure below is a performance profile of Uno and state-of-the-art solvers filterSQP, IPOPT, SNOPT, MINOS, LANCELOT, LOQO and CONOPT; it shows how many problems are solved for a given budget of function evaluations (1 time, 2 times, 4 times, ..., $2^x$ times the number of objective evaluations of the best solver for each instance).

<p align="center">
   <img src="docs/figures/uno_performance_profile.png" alt="Performance profile of Uno" width="75%" />
</p>

All log files can be found [here](https://github.com/cvanaret/nonconvex_solver_comparison).

## How to cite Uno

We have submitted our paper to the Mathematical Programming Computation journal. The preprint is available on [ResearchGate](https://www.researchgate.net/publication/397446552_Implementing_a_unified_solver_for_nonlinearly_constrained_optimization).

Until it is published, you can use the following bibtex entry:
>>>>>>> a51fc855e (Add a generator for the Rust interface)

```
@article{VanaretLeyffer2026,
  author  = {Vanaret, Charlie and Leyffer, Sven},
  title   = {Implementing a unified solver for nonlinearly constrained optimization},
  journal = {Mathematical Programming Computation},
  year    = {2026},
  doi     = {10.1007/s12532-026-00310-9}
}
```

Our [software article](https://joss.theoj.org/papers/10.21105/joss.10229) published in the Journal of Open Source Software (JOSS) may be cited with the following BibTeX entry:

```
@article{VanaretMontoison2026,
  author    = {Vanaret, Charlie and Montoison, Alexis},
  title     = {Uno: a composable framework for nonlinearly constrained optimization},
  journal   = {Journal of Open Source Software},
  publisher = {The Open Journal},
  year      = {2026},
  volume    = {11},
  number    = {123},
  pages     = {10229},
  doi       = {10.21105/joss.10229}
}
```

### Sponsor Uno

Uno is a [generic cake recipe for nonlinear optimization](https://youtu.be/hDPCVBQm8TE?is=ftCKIdDEYfiHK7ja): one set of instructions, ingredients you swap for your own. If it's useful to you, [sponsor it on GitHub](https://github.com/sponsors/cvanaret) and help keep the baking going.

## Credits

The theoretical unification framework was developed by [Charlie Vanaret](https://github.com/cvanaret/) (Argonne National Laboratory & Zuse-Institut Berlin) and [Sven Leyffer](https://wiki.mcs.anl.gov/leyffer/index.php/Sven_Leyffer) (Argonne National Laboratory).
The interfaces and continuous integration infrastructure for Uno were developed and are maintained by [Alexis Montoison](https://github.com/amontoison) (Argonne National Laboratory) and Charlie Vanaret.
Uno itself was designed and implemented by Charlie Vanaret.
It is released under the [MIT license](LICENSE).

The contributors are (in alphabetical order):
[Oscar Dowson](https://github.com/odow), [François Gallard](https://github.com/FrancoisGallard), [Joris Gillis](https://github.com/jgillis), [Alasdair Gray](https://github.com/A-CGray), [Ping He](https://github.com/friedenhe), [Marcel Jacobse](https://github.com/mjacobse), [Arnav Kapoor](https://github.com/arnavk23), [David Kiessling](https://github.com/david0oo), [Benoît Legat](https://github.com/blegat), [Rujia Liu](https://github.com/rujialiu), [Stefano Lovato](https://github.com/stefphd), [Alexander Neverov](https://github.com/Nevsky12), [Manuel Schaich](https://github.com/worc4021), [Silvio Traversaro](https://github.com/traversaro).

The Uno logo was created by Charlie Vanaret based on a [saddle point icon by luimonts](https://thenounproject.com/icon/saddle-point-258207/) (CC BY 3.0).
