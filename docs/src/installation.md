# Installation

The package is not registered. Install it directly from the repository.

```julia
using Pkg
Pkg.add(url = "https://github.com/WilliamCam/JosephsonLoops.git")
```

To work on the package itself, clone it and develop the local copy.

```julia
using Pkg
Pkg.develop(path = "path/to/JosephsonLoops")
```

Julia 1.12 or later is required. The package depends on eight packages and nothing else:
ModelingToolkit, Symbolics and SymbolicUtils for the symbolic model, NonlinearSolve for
the harmonic balance solve, DifferentialEquations for the time domain, and DataStructures,
StaticArrays and LinearAlgebra. Plotting packages are deliberately kept
out, so that installing the package stays light. The examples use Plots and
BifurcationKit, and get them from their own environment in `src/examples` (see
[Examples](@ref)). Building a harmonic system is a symbolic operation, so the first call
in a session takes a while.

The public API is exported: `process_netlist`, `build_circuit`, `tsolve`, `HarmonicSystem`,
`HarmonicProblem`, `LinearisedProblem`, `solve!`, `get_solution`, `perturbation_response`,
`get_HB_scattering_matrix`, the helpers `mean_voltage` and `late_phase_rate`, and the flux
quantum `Φ₀`. Each of these carries a docstring giving its arguments, return values and known
traps, collected in the [API reference](@ref).

```julia
using JosephsonLoops

?HarmonicSystem
```

## Building this documentation

The documentation is built with [Documenter.jl](https://documenter.juliadocs.org). From the
repository root:

```julia
using Pkg
Pkg.activate("docs")
Pkg.instantiate()
include("docs/make.jl")
```

The site is written to `docs/site`. Open `docs/site/index.html` in a browser.
