using JosephsonLoops
using ModelingToolkit
using Test

@testset "one-loop RLC with a Josephson junction" begin
    # Series loop: current source, resistor, capacitor and junction. With one loop all
    # four branches carry the same mesh current, and the junction supplies the inductance
    # through its Josephson phase.
    loops = [["I1", "R1", "C1", "J1"]]
    circuit = process_netlist(loops)

    @test circuit.loops == loops
    @test Set(circuit.branches) == Set(["I1", "R1", "C1", "J1"])
    @test circuit.ext_flux == [false]
    @test circuit.components["J1"] == [0]      # loop indices are zero based

    # build_circuit prints its component dictionary; keep the test log quiet.
    model, _, guesses = redirect_stdout(devnull) do
        build_circuit(circuit)
    end
    @test length(guesses) == length(unknowns(model))
    @test all(hasproperty(model, Symbol(name)) for name in ("I1", "R1", "C1", "J1"))

    ω0 = 1.0
    drive = 1.0e-3
    ps = Dict{Num,Float64}(
        model.I1.I => drive,
        model.I1.ω => ω0,
        model.R1.r => 1.0,
        model.C1.βc => 1.0,
        model.J1.βc => 0.01,
        model.J1.r => 100.0,
        model.J1.α => 1.0,
    )

    # Linearised junction: i = (α + iωβc + 1/r)φ with v = iωφ, so
    # |φ| = I / sqrt((α - βcω²)^2 + (ω/r)^2).
    expected_phase = drive / sqrt((ps[model.J1.α] - ps[model.J1.βc]*ω0^2)^2 +
                                  (ω0/ps[model.J1.r])^2)

    # One harmonic is enough at this drive. tearing = false keeps every coefficient,
    # which is also what determine_jacobian = true forces for the small-signal path.
    sys = HarmonicSystem(model, model.I1.ω, 1, tearing = false)
    sweep_ps = delete!(copy(ps), model.I1.ω)
    prob = HarmonicProblem(sys, sweep_ps, parameter_sweep = [model.I1.ω => [ω0]])
    solve!(prob)

    harmonic_phase = get_solution(prob, model.J1.φ, 1)[1]
    @test abs(harmonic_phase) ≈ expected_phase rtol = 1.0e-5

    # The time domain solve should settle to the same fundamental. The last period
    # gives the amplitude without needing an FFT.
    period = 2π/ω0
    final_time = 20*period
    tsol = redirect_stdout(devnull) do
        tsolve(model, guesses, ps, (0.0, final_time); guesses = guesses)
    end
    @test tsol.t[end] ≈ final_time
    last_period = tsol.t .>= final_time - period
    @test count(last_period) > 10

    amplitude(expression) = begin
        y = tsol[expression]
        (maximum(@view y[last_period]) - minimum(@view y[last_period]))/2
    end

    @test amplitude(model.R1.φ) ≈ ps[model.R1.r]*drive/ω0 rtol = 0.02
    @test amplitude(model.C1.φ) ≈ drive/(ps[model.C1.βc]*ω0^2) rtol = 0.02
    @test amplitude(model.J1.φ) ≈ abs(harmonic_phase) rtol = 0.02

    # Regression: rebuilding the harmonic system with a larger basis in the same session
    # must not reuse the earlier coefficient arrays. Reused arrays left stale shape
    # metadata in MTK's hidden Initial(...) parameters, so NonlinearProblem construction
    # failed with a DimensionMismatch.
    small = HarmonicSystem(model, model.I1.ω, 1, determine_jacobian = true)
    large = HarmonicSystem(model, model.I1.ω, 2, determine_jacobian = true)
    for harmonic_system in (small, large)
        system = harmonic_system.system
        initial = Dict(unknowns(system) .=> fill(0.0, length(unknowns(system))))
        @test NonlinearProblem(system, merge(initial, ps)) isa NonlinearProblem
    end
end
