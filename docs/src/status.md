# Current status

This package is under active development. The following areas are known to be incomplete.

Large junction arrays are not practical yet. The symbolic build of a harmonic system grows
with the number of equations, so circuits with hundreds of junctions, such as travelling wave
parametric amplifiers, are outside the reach of this release. A numeric assembly of the same
formulation is in development.

Parameter sweeps in `LinearisedProblem` are not implemented. Passing `parameter_sweep` sizes
the result but the sweep branch of `solve!` raises an error, so linear component sweeps still
require re-solving the working point.

There is no test suite. Correctness is currently established by the examples.

Building a `LinearisedProblem` substitutes the harmonic system's symbolic jacobians numerically
each time, so a sweep that constructs one per point is dominated by that cost rather than by the
linear solve. The coupler example, which builds a thousand of them, spends most of its runtime
there. Working points swept through `HarmonicProblem` do not pay this.

A parameter sweep moves one parameter per axis, so two parameters that must change together,
such as the two loop inductors of a SQUID or the two tones of a doubly pumped amplifier, need
a loop around the sweep rather than a sweep axis of their own.

The DC coefficients of the harmonic system carry two degeneracies, which `HarmonicSystem`
removes before solving. A phase that enters the circuit only through its derivatives has a
DC coefficient that appears in no equation, and that coefficient is left out. An equation
whose DC balance holds identically, such as that of a series capacitor whose current has no
DC part, has that row left out. The two are found separately, by content, because the
compiled equations are not in state order. If their counts differ the system is not square
and a warning says so.

`get_HB_scattering_matrix` is correct for a one port network. Its loop over ports is written
`for k in N_ports`, which iterates once over the integer rather than over the ports, so the
two port case leaves the first wave at zero. The coupler and filter examples compute S21 from
the port waves directly for that reason.

`get_solution` projects a reconstructed variable that is nonlinear in the Fourier series, such
as a junction current, by sampling over one period. For two tone problems that projection is
not implemented, so the nonlinear part is dropped with a warning.

`build_circuit` prints the branch names and the full component dictionary on every call, with
no way to silence it. The second return value, `u0`, is always an empty vector, because the
line that would populate it is commented out. Pass `guesses` where an initial state is needed,
which is what the examples do.
