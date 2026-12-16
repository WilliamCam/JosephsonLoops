# Examples

The example scripts live in `src/examples`, and all of them run as written from the
examples environment, which adds Plots and BifurcationKit to the library:

```
julia --project=src/examples src/examples/JPA.jl
```

The first run instantiates that environment. Each one prints
the numbers quoted here and regenerates its own figure in `docs/images`.

| Example | What it demonstrates |
|---|---|
| `JPA.jl` | one pump and then two pumps through one port, amplifier gain from a symbolic S11, a time domain check of a working point |
| `rf-squid-coupler.jl` | flux swept working points with continuation, two port S21 |
| `duffing-oscillator.jl` | the solver on a bare differential equation, with no circuit or netlist, and branch continuation with BifurcationKit |
| `dc-squid.jl` | a current biased DC SQUID in the voltage state, autonomous harmonic balance with running phases, flux to voltage responsivity |

## Josephson parametric amplifier

A single junction parametric amplifier. The circuit is a 50 ohm port, a 100 fF coupling
capacitor, and a 1000 pH junction shunted by 1000 fF, all in one loop.

![JPA gain](images/jpa.png)

The example drives it twice. With one pump at 4.75001 GHz and 11.3 nA, the gain peak is
13.119 dB at 4.750 GHz with a 3 dB bandwidth of 12.0 MHz.

The same working point is then integrated in the time domain from rest at the pump frequency.
The amplitude of the port current in the last periods of the transient is 9.394 nA against
the harmonic balance fundamental of 9.434 nA, a difference of 0.42 percent. This is the
package checking itself: the two solvers share a model and nothing else.

Script: `src/examples/JPA.jl`.

## rf-SQUID coupler

A two port flux tunable coupler. A junction sits in series between two ports, and the loop
formed with the two grounding inductors is threaded by external flux. Transmission through
the coupler is controlled by that flux. This circuit is figure 8 of
[arXiv:2408.07861](https://arxiv.org/abs/2408.07861).

![rf-SQUID coupler transmission](images/rf-squid-coupler.png)

There is no pump in this example. The working point is the flux biased DC state and the
5 GHz probe enters only through the linearised response. Transmission rises from about
-40 dB at zero flux to a peak at half a flux quantum, with the peak height set by `βL`. At
`βL = 1` the coupler reaches 0 dB. Sharp transmission nulls appear on either side of the
peak, and their positions depend on `βL`. The external flux is a netlist parameter here, set
and swept like any other, which is the loop formulation doing what it was chosen for.

Both ports must have their source amplitude set to zero. The port current source defaults to
an amplitude of 1, so an unset second port silently drives the circuit.

Script: `src/examples/rf-squid-coupler.jl`.

## Driven Duffing oscillator

Not a circuit. The harmonic balance backend takes any ModelingToolkit system

```
ẍ + γẋ + ω₀²x + αx³ + ηẋx² = F cos(ωt)
```

which is written directly as a differential equation, with `@variables` and `@parameters`,
and handed to `HarmonicSystem` without a netlist in the way. It is worth having because the
answer is known in closed form in two limits.

![Driven Duffing oscillator](images/duffing-oscillator.png)

At a weak drive the response must be the linear Lorentzian, so the example checks it against
the closed form: the peak is 0.00995 against an analytic 0.01, the largest deviation being
0.52 percent of the peak. That is the solver measured against an exact answer rather than
against another solver. The second panel is the small signal response around that working
point, which is the same linearisation the amplifier example uses for gain; at this working
point the probe sees the oscillator's own resonance, 303 times its off resonant level. The
variable `x` and its response are read with the same `get_solution` call the circuit examples
use, because to the solver an oscillator and a circuit are the same kind of object.

The example also hands the compiled harmonic balance residual to BifurcationKit and continues
it in drive frequency from three different roots, so the coexisting branches of the driven
response are traced as curves rather than found one sweep at a time.

Script: `src/examples/duffing-oscillator.jl`.

## DC SQUID

A current biased DC SQUID with a readout resistor, run in the voltage state. The junction
phases run, so the harmonic system is built with `autonomous = true` and the two phases
declared as `drifting_states` with opposite windings. The Josephson frequency is then an
unknown of the harmonic balance problem rather than a parameter, and its starting guess is
taken from a short time domain integration through `late_phase_rate`. The flux to voltage
responsivity is read from the linearised response.

![DC SQUID](images/dc-squid.png)

Script: `src/examples/dc-squid.jl`.
