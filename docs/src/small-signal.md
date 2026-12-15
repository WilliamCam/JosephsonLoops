# Small signal analysis

Once a working point is known, the response to a weak probe is a linear problem. This is how
amplifier gain and S parameters are computed. The pump stays fixed and the probe frequency is
swept across it.

```julia
sys = HarmonicSystem(model, model.P1.source.ω, 2, determine_jacobian = true)
δU  = perturbation_response(sys, model.P1.source.I, ps, amplitude = ps[model.P1.source.I])
lin = LinearisedProblem(sys, ps, δU, Ω_vec, U₀ = U)
solve!(lin)

I_sig = get_solution(lin, model.P1.i, 1) .* I₀
V_sig = get_solution(lin, model.P1.dφ, 1) .* R₀ .* I₀
```

[`perturbation_response`](@ref) builds the drive vector for a small modulation of the named
parameter. [`LinearisedProblem`](@ref) takes that vector and the list of probe frequencies `Ω_vec`.
The optional `U₀` is the working point computed above. `get_solution` then returns the
complex response at each probe frequency, for a variable or for any expression, as described
in [Reading any expression](@ref).

The circuit equations are second order in time, so the linearised response is exact in the
probe detuning for the chosen basis; nothing is expanded in the detuning.

A working point with no pump at all is a valid starting point. The rf-SQUID coupler
example sets the port source amplitudes to zero, solves the flux biased
static state with `HarmonicProblem`, and reads the transmission of a weak probe from the
linearised response at each flux value. In that use the harmonic balance tone only sets the
frequency grid, and the probe is the only signal in the circuit.

Where the DC coefficients carry a gauge freedom the linearised jacobian is singular. The
solver detects this and returns the minimum norm solution with a warning, which is the right
response for every quantity that does not depend on the free coefficient.
