# Quick start

One loop holding a port, a coupling capacitor and a junction in series. This is the circuit
used for the parametric amplifier example.

```julia
using JosephsonLoops

# one loop containing a port, a coupling capacitor and a junction
loops = [["P1", "C1", "J1"]]
circuit = process_netlist(loops)
jpa, u0, guesses = build_circuit(circuit)

# choose the normalisation scales
I₀ = Φ₀/(2π*1000.0e-12)     # critical current of a 1000 pH junction
R₀ = 10.0e3                  # reference resistance
ωc = R₀*I₀/(Φ₀/2π)           # characteristic frequency

ps = Dict(
    jpa.P1.source.ω => 2π*4.75001e9/ωc,   # drive frequency
    jpa.P1.source.I => 11.3e-9/I₀,        # drive amplitude
    jpa.P1.Rₙ.r     => 50.0/R₀,           # 50 ohm port
    jpa.C1.βc       => 100.0e-15*R₀*ωc,   # 100 fF coupling capacitor
    jpa.J1.βc       => 1000.0e-15*R₀*ωc,  # 1000 fF junction capacitance
    jpa.J1.r        => 1e8/R₀,            # junction shunt resistance
    jpa.J1.α        => 1.0,               # junction critical current, in units of I₀
)

# harmonic balance with 2 harmonics of the drive
sys = HarmonicSystem(jpa, jpa.P1.source.ω, 2)

# sweep the drive frequency, so it is removed from the fixed parameters
ω_vec = collect(2π*(4.5:0.001:5.0)*1e9/ωc)
sweep_params = delete!(copy(ps), jpa.P1.source.ω)
prob = HarmonicProblem(sys, sweep_params, parameter_sweep = [jpa.P1.source.ω => ω_vec])
solve!(prob)

# first harmonic of the port current and voltage
I1 = get_solution(prob, jpa.P1.i, 1) .* I₀
V1 = get_solution(prob, jpa.P1.dφ, 1) .* R₀ .* I₀
```

`get_solution` returns a complex phasor for the requested harmonic. Order `1` is the drive
frequency, `2` is its second harmonic, and `0` is DC. For two tone problems the order is a
tuple, so `(1, -1)` is the mixing product at `ω1 - ω2`.

Each step above has its own page in the manual: the netlist and the parameter table are
described in [Circuits and units](@ref), the solve in [Harmonic balance](@ref), and the
readout in [Reading any expression](@ref).
