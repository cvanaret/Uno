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

Uno can be used via its [AMPL/nl](interfaces/AMPL/README.md), [Julia](interfaces/Julia/README.md), [Rust](interfaces/Rust/README.md), [Python](interfaces/Python/README.md), [GEMSEO](interfaces/Python/README.md#scipy-and-gemseo-interfaces), [C](interfaces/C/README.md), and [Fortran](interfaces/Fortran/README.md) interfaces.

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
