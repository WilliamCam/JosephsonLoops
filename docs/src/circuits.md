# Circuits and units

## Defining a circuit

A circuit is a vector of loops. Each loop is a vector of component names. A component that
appears in two loops is the shared branch between them.

```julia
loops = [["P1", "L1"], ["L1", "J1", "L2"], ["L2", "P2"]]
circuit = process_netlist(loops, ext_flux = [false, true, false])
model, u0, guesses = build_circuit(circuit)
```

The first letter of a component name selects its type.

| Prefix | Component | Parameters | Defining equation |
|---|---|---|---|
| `R` | Resistor | `r` | `D(φ) ~ i*r` |
| `C` | Capacitor | `βc` | `D2(φ) ~ i/βc` |
| `L` | Inductor | `βL` | `out.Φ ~ βL*i` |
| `J` | Josephson junction | `βc`, `r`, `α` | `D2(φ) ~ (i - α*sin(φ) - D(φ)/r)/βc` |
| `I` | Current source | `I`, `ω`, `I₂`, `ω₂` | `i ~ I*sin(ω*t) + I₂*sin(ω₂*t)` |
| `P` | Port | `Rₙ.r`, `source.I`, `source.ω` | resistor in parallel with a current source |

Any other first letter raises an error naming the component and the supported prefixes.

Component handles are reached through the model that `build_circuit` returns, as `jpa.J1`
or `model.P1` above. A parameter is a field of its component, for example `model.J1.α`. The
names come from the netlist strings, so they do not exist before `build_circuit` is called.

A port is a composite. It contains a resistor `Rₙ` and a current source `source`, and it
exposes the port current `i` and the port voltage `dφ`. Port parameters are reached through
those subcomponents, for example `model.P1.Rₙ.r` and `model.P1.source.ω`.

The current source carries an optional second tone through `I₂` and `ω₂`. It defaults to
zero amplitude, so single tone circuits are unaffected. Both pumps of a two tone problem
should be driven through one port using this second tone. Adding a second source as its own
netlist component inserts an extra branch and changes the circuit.

Two optional keyword arguments extend the netlist.

`mutual_coupling` is a vector of loop index pairs. Each pair creates a plain inductor named
`M` followed by the two loop numbers, placed as a branch shared by both loops. This is the
common branch representation of mutual inductance in mesh analysis, rather than a separate
coupling coefficient. Its single parameter is a normal `βL`, so `mutual_coupling = [(1, 2)]`
creates `M12` and its mutual inductance is set through `model.M12.βL`.

`ext_flux` is a vector of booleans, one per loop. Each `true` entry threads that loop with an
external flux source named `Φₑ` followed by the loop number. Loop 2 in the example above gets
`model.Φₑ2.Φₑ`.

## Units and normalisation

The package works in normalised units. Fluxes are in units of `Φ₀/2π`, currents in units of
a reference current `I₀`, resistances in units of a reference resistance `R₀`, and time in
units of `1/ωc`. You choose `I₀` and `R₀`, and the characteristic frequency follows.

```julia
ωc = R₀*I₀/(Φ₀/2π)
```

A convenient choice is to set `I₀` to the critical current of the main junction, because then
that junction has `α = 1`. The flux quantum is available as [`Φ₀`](@ref).

Convert SI values as follows.

| Physical quantity | Normalised parameter | Conversion |
|---|---|---|
| Resistance `R` in ohms | `r` | `R/R₀` |
| Capacitance `C` in farads | `βc` | `C*R₀*ωc` |
| Inductance `L` in henries | `βL` | `L*I₀/(Φ₀/2π)` |
| Critical current `Ic` in amps | `α` | `Ic/I₀` |
| Source current in amps | `I` | `I/I₀` |
| Frequency `f` in hertz | `ω` | `2π*f/ωc` |
| External flux in units of `Φ₀` | `Φₑ` | `2π*flux` |

Results come back normalised, so multiply currents by `I₀` and voltages by `R₀*I₀` to return
to SI units.

## Writing components

Every component is an acausal ModelingToolkit model that states its own equation, and the
circuit is the set of connections between them. A loop is a connector carrying the flux
delivered to it and its mesh current. Every two terminal element extends a common `Branch`
between two loops, which fixes the branch current as the difference of the two mesh currents
and the branch phase as the flux it delivers; the component then adds one equation.

```julia
@connector Loop begin
    Φ(t), [connect = Flow]
    iₘ(t)
end

@mtkmodel Branch begin
    @components begin
        in = Loop()
        out = Loop()
    end
    @variables begin
        φ(t)
        i(t)
    end
    @equations begin
        i ~ in.iₘ - out.iₘ
        0 ~ in.Φ + out.Φ
        φ ~ out.Φ
    end
end

@mtkmodel Capacitor begin
    @extend Branch()
    @parameters begin
        βc = 1.0
    end
    @equations begin
        D2(φ) ~ i/βc
    end
end
```

A port is a resistor and a current source composed in parallel, with the port current and
voltage exposed as variables. To add a component, extend `Branch` with a new equation or
compose existing components the way the port does, then use it in a hand assembled model or
give it a prefix in `build_circuit`. The solvers accept any ModelingToolkit system, which is
what the Duffing oscillator example relies on.
