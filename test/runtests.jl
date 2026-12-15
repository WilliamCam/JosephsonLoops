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
end


# The single pump parametric amplifier of the readme and the JPA example, with the numbers the
# package has been checked against: the pumped port current at the pump frequency and the
# small signal gain of a weak probe. These are the numbers in the thesis figure.

@testset "JosephsonLoops" begin
    jpa, u0, guesses = build_circuit(process_netlist([["P1", "C1", "J1"]]))
    I₀ = Φ₀/(2π*1000.0e-12)
    R₀ = 10.0e3
    ωc = R₀*I₀/(Φ₀/2π)
    GHz(f) = 2π*f*1e9/ωc
    ps = Dict(
        jpa.P1.Rₙ.r => 50.0/R₀, jpa.C1.βc => 100.0e-15*R₀*ωc, jpa.J1.βc => 1000.0e-15*R₀*ωc,
        jpa.J1.r => 1.0e8/R₀, jpa.J1.α => 1.0,
        jpa.P1.source.ω => GHz(4.75001), jpa.P1.source.I => 11.3e-9/I₀,
    )
    f_vec = collect(4.5:0.005:5.0)
    Ω_vec = GHz.(f_vec)

    @testset "circuit construction" begin
        @test hasproperty(jpa, :P1) && hasproperty(jpa, :C1) && hasproperty(jpa, :J1)
        @test_throws KeyError build_circuit(process_netlist([["X1", "C1"]]))   # no such component
    end

    sys = HarmonicSystem(jpa, jpa.P1.source.ω, 2, determine_jacobian = true)

    @testset "pumped working point" begin
        prob = HarmonicProblem(sys, ps, parameter_sweep = [jpa.P1.source.ω => Ω_vec])
        solve!(prob)
        j = argmin(abs.(f_vec .- 4.75001))
        I_pump = abs(get_solution(prob, jpa.P1.i, 1)[j])*I₀
        @test isapprox(I_pump, 9.434e-9, rtol = 0.01)
    end

    @testset "small signal gain" begin
        s11 = get_HB_scattering_matrix(jpa, '1', '1')[1]
        δU = perturbation_response(sys, jpa.P1.source.I, ps, amplitude = ps[jpa.P1.source.I])
        lin = LinearisedProblem(sys, ps, δU, Ω_vec)
        solve!(lin)
        gain = 20 .* log10.(abs.(get_solution(lin, s11, 1)))
        k = argmax(gain)
        @test isapprox(gain[k], 13.12, atol = 0.1)
        @test isapprox(f_vec[k], 4.75, atol = 0.01)
    end

    @testset "time domain" begin
        T = 2π/ps[jpa.P1.source.ω]
        tsol = tsolve(jpa, u0, ps, (0.0, 20T); guesses = guesses, saveat = T/32)
        @test length(tsol.t) > 100
        @test all(isfinite, tsol[jpa.P1.i])
    end
end
