# JosephsonLoops.jl

JosephsonLoops.jl is an open source package for simulating lumped element superconducting
circuits containing Josephson junctions. The idea is built upon a mesh analysis formulation
utilising a common closed loop law for both normal and superconducting loops. Taking inspiration
from academic works [1] as well as other packages like [JosephsonCircuits.jl](https://github.com/kpobrien/JosephsonCircuits.jl), This package was developed during a PhD
project to try and better model strongly coupled SQUID circuits.

There are many solutions for this sort of thing out there, however this package can
leverage the full set of tools available to the Julia SciML ecosystem, so it may be of
some use to some problems in superconducting circuit design.

The package is built on [ModelingToolkit.jl](https://github.com/SciML/ModelingToolkit.jl).
Every component is an acausal ModelingToolkit model, the circuit equations stay symbolic all
the way to the solver, and any quantity that can be written as an expression of the model's
variables can be read back from a solution.

## Main features

JosephsonLoops.jl excels at solving the classical equations of motion for strongly pumped
non-linear systems.

- Time domain simulations of lumped element superconducting circuits using DifferentialEquations.jl
- Harmonic balance simulations solved with the full nonlinearity using collocation, the ``\sin(\theta)`` term is not Taylor expanded, so
  strongly pumped operating points and their harmonics are accurately captured.
- Small signal analysis using linearisation around a working point.
- Multi-tone harmonic balance and three wave mixing.
- External flux and mutual inductance are part of the netlist, because the formulation is
  written in loop currents, making this formulation a natural choice for flux-coupled SQUID circuits.

## Why loop currents

JosephsonLoops.jl solves for loop currents, and a circuit is entered as a list of loops
rather than as a list of node pairs. Two things follow from this.

External flux is part of the netlist. You mark which loops are threaded by external flux and
set the flux directly as a parameter, then sweep it like any other parameter.

Flux quantisation is enforced by construction, because each loop equation is a statement
about the flux around that loop.

## Where to go next

- [Installation](@ref) and the [Quick start](@ref), which solves a parametric amplifier in a dozen lines.
- The manual: [Circuits and units](@ref), [Time domain](@ref), [Harmonic balance](@ref) and
  [Small signal analysis](@ref).
- The [Examples](@ref), each of which is a script in `src/examples` that runs as written.
- The [API reference](@ref), which collects the docstrings of the exported functions.

## Related work

The loop current formulation is that of Wang et al. [1]. Harmonic balance as a circuit
simulation method is described by Kundert et al. and by Maas, and its use for driven
nonlinear systems in Julia by Košata et al. in HarmonicBalance.jl and in Košata's thesis,
which is also the reference for the parametric amplifier examples. JosephsonCircuits.jl is
the closest existing simulator for Josephson circuits. The full list, with the circuits the
examples are taken from, is on the [References](@ref) page.

[1] Wang, Y., Zhang, G., Zhang, S., Wang, Y., & Xie, X. (2020). Analysis and Simulation of
Multi-Loop SQUID-Based Electric Circuits with Mesh-Current Method. IEEE Transactions on Applied
Superconductivity, 30(8), 1–9. [https://doi.org/10.1109/TASC.2020.3024008](https://doi.org/10.1109/TASC.2020.3024008)
