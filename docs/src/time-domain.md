# Time domain

The model that harmonic balance works on is an ordinary system of differential equations,
and it can be integrated as one. Nothing has to be re-entered or re-derived: the same
`build_circuit` output, the same parameter dictionary and the same component handles go
straight into an initial value problem.

```julia
tspan = (0.0, 1e-6) .* ωc
tsol = tsolve(model, u0, ps, tspan; guesses = guesses)
plot(tsol[model.C1.i] .* I₀)
```

`tspan` is in normalised time, so multiply the physical duration by `ωc`. An optional
`saveat` argument controls the output sampling, and `DAE = true` integrates the model as a
DAE instead of an ODE. The solution is indexed by any variable of the model, as
`tsol[model.C1.i]` above.

`u0` is the initial condition list that `build_circuit` returns. Pass it, not the guesses, as the
second argument. The guesses then seed the initialisation and the algebraic states are made
consistent with the source at the start. Pinning every state at its guess instead over-determines
the initialisation whenever a source is nonzero at the start, and the integration stops before
its first step with the return code `InitialFailure`.

Use it for start-up transients, pulsed drives and bistable circuits, where the answer depends
on how the circuit got there, and to check a harmonic balance working point: integrate the
same circuit from rest and compare the settled amplitude with the harmonic balance
fundamental. For steady state sweeps, harmonic balance is far faster.

Two helpers read the settled part of a transient. [`mean_voltage`](@ref) averages an
expression over the last part of the solution, which is how the DC SQUID example reads its
voltage, and [`late_phase_rate`](@ref) fits the slope of a running phase over that same
window, which gives the Josephson frequency of a junction in the voltage state.

See [`tsolve`](@ref) for the full argument list.
