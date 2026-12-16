# Harmonic balance

Harmonic balance assumes the solution is a Fourier series in the drive tones, substitutes
that series into the circuit equations symbolically, samples the result on a collocation
grid, and solves the resulting algebraic system for the Fourier coefficients. The
nonlinearity is kept whole, so the working point of a strongly pumped circuit, including
its harmonics and its DC shift, comes out of the same solve.

The method is the one used in microwave circuit simulators, described by Kundert et al. and
by Maas (see [References](@ref)). HarmonicBalance.jl by Košata et al. applies harmonic balance
to driven nonlinear systems in Julia by expanding the equations of motion in harmonics and
finding every steady state with homotopy continuation; Košata's thesis develops the theory and
its application to parametric amplifiers. Here the harmonic equations are instead formed by
collocation, so that a junction's `sin(φ)` enters without expansion, and the solutions are
followed by continuation along a parameter sweep.

Build a harmonic system by naming the drive parameter and the number of harmonics.

```julia
sys = HarmonicSystem(model, model.P1.source.ω, N; determine_jacobian = false)
```

`N` is the number of harmonics of the drive retained in the basis. `N = 2` keeps DC, the
fundamental and the second harmonic. Increasing `N` improves accuracy and costs build time,
so raise it until the result stops changing. For the parametric amplifier example the peak gain
moves from 13.12 dB at `N = 2` to 13.30 dB at `N = 3` and does not change at `N = 4`.

Set `determine_jacobian = true` if you intend to do small signal analysis afterwards. This
builds the additional matrices the linearised solver needs. It also forces `tearing = false`,
because the linearised solve needs every system variable to survive into the final model.

For a steady state sweep, wrap the system in a [`HarmonicProblem`](@ref).

```julia
prob = HarmonicProblem(sys, ps, parameter_sweep = [model.P1.source.ω => ω_vec])
solve!(prob)
result = get_solution(prob, model.P1.i, 1)
```

[`solve!`](@ref) continues by default: each point of the first sweep axis starts from the previous
converged solution, which is what lets a sweep follow a nonlinear branch. Passing more than
one pair sweeps a grid, and `get_solution` then returns an array with one axis per swept
parameter. If the default nonlinear solver fails at a sweep point, that point is retried with
Levenberg-Marquardt before the sweep gives up.

## Two tones

Pass a tuple of two drive parameters to build a two tone system.

```julia
sys = HarmonicSystem(model, (model.P1.source.ω, model.P1.source.ω₂), 2,
    determine_jacobian = true,
    intermod_order = 3,
    tones = (4.65001e9, 4.85001e9))
```

`intermod_order` controls which mixing products enter the basis. With `intermod_order = 0`
the basis holds only pure harmonics of each tone. Raising it admits mixing products `(m, n)`
at frequency `m*ω1 + n*ω2` subject to `m + |n| <= intermod_order`, which is where parametric
conversion between the tones actually happens. For the doubly pumped amplifier example the peak
gain is 15.2 dB at order 0, 11.8 at order 2 and 10.57 at order 3, where it has converged.
Order 0 is not a useful setting for a strongly driven circuit.

`tones` gives the two drive frequencies as plain numbers. Only their ratio matters, so any
consistent unit works. The backend uses that ratio to choose the sampling grid and reports its
choice when the system is built; if it shifts the second tone slightly to make the ratio exact,
set `ω₂` to the reported value. The keywords that tune this choice are described in the
[`HarmonicSystem`](@ref) docstring.

## Working points

Strongly driven circuits have more than one solution, and a cold solve can land on the
trivial one. The reliable approach is to ramp the drive amplitude and carry each solution
forward as the starting guess for the next step. A `HarmonicProblem` without a sweep solves
a single point, and its result is the state vector, so the ramp is a short loop.

```julia
U = zeros(length(unknowns(sys.system)))      # unknowns comes from ModelingToolkit
for frac in (0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 1.0)
    p = merge(ps, Dict(model.P1.source.I => frac*Ip, model.P1.source.I₂ => frac*Ip))
    step = HarmonicProblem(sys, p, U₀ = U)
    solve!(step)
    global U = real.(step.result.solution)
end
```

Two parameters that must change together, such as the two pumps here, are ramped in the same
loop rather than through a sweep axis, because a sweep moves one parameter per axis.

The same idea applies to a sweep that passes through a fold. Sweeping the drive frequency
upward and then downward from the end of the upward sweep follows the two stable branches of
a bistable response, and the frequencies where the two disagree are the hysteresis.

## Reading any expression

A solved problem is not read by picking rows out of a state vector. [`get_solution`](@ref) takes any
symbolic expression built from the model's variables and parameters. Each variable in it is
replaced by the complex coefficient of the requested Fourier component, the expression is
evaluated on those phasors, and the result comes back at every sweep point or probe
frequency.

The simplest expression is a variable, as in the quick start. The amplifier example reads the
reflection at a port, which is a ratio of port waves that mixes the port voltage, the port
current and the port resistance, and it does so with one line.

```julia
s11 = get_HB_scattering_matrix(model, '1', '1')[1]    # a symbolic expression in P1.dφ, P1.i and P1.Rₙ.r
S11 = get_solution(prob, s11, 1)                       # its fundamental at every sweep point
gain_dB = 20 .* log10.(abs.(get_solution(lin, s11, 1)))   # the same expression on a linearised problem
```

Any other expression of the phasors works the same way: a phase difference between two
junctions, the ratio of two currents, a scattering parameter you write yourself, a current
that is not a state of the model. Variables that `build_circuit` eliminated during
simplification are reconstructed through the model's observed equations, so an expression
can name them freely.

A reconstructed variable may depend nonlinearly on the Fourier series, as a junction current
does through `sin(φ)`. Its Fourier component is then obtained by sampling the reconstructed
expression over one period and projecting, the same operation the collocation residual uses,
rather than by reading a polynomial coefficient. This is handled inside `get_solution`; for
two tone problems the nonlinear part is not yet projected and a warning says so.

The same holds for a system that is not a circuit. The Duffing oscillator example hands a
bare differential equation to `HarmonicSystem`, sweeps it, and reads its variable `x` with
the same `get_solution` call the circuit examples use.
