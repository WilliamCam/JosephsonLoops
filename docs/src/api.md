# API reference

The exported names, grouped by the stage of a calculation they belong to. Everything else in
the module is internal and may change.

## Circuit construction

```@docs
process_netlist
build_circuit
transfer_parameters
JosephsonLoops.CircuitNetlist
Φ₀
```

## Time domain integration

```@docs
tsolve
mean_voltage
late_phase_rate
```

## Harmonic balance solver

```@docs
HarmonicSystem
HarmonicProblem
solve!
get_solution
get_HB_scattering_matrix
```

## Linearised response

```@docs
perturbation_response
LinearisedProblem
```

## Internals

```@docs
JosephsonLoops.expression_for_var
```
