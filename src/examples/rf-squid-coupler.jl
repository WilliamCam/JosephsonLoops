

using JosephsonLoops
using Plots

loops = [["P1", "L1"], ["L1", "J1", "L2"], ["L2", "P2"]]
circuit = process_netlist(loops, ext_flux = [false, true, false])
rf_squid, u0, guesses = build_circuit(circuit)

Ic  = 5.0e-6
I₀  = Ic
R₀  = 50.0
ωc  = R₀*I₀/(Φ₀/2π)
Z0  = 50.0
f_probe = 5.0e9
Ω_probe = 2π*f_probe/ωc

make_ps(βL) = Dict(
    rf_squid.P1.source.ω => Ω_probe, rf_squid.P1.source.I => 0.0,
    rf_squid.P2.source.ω => Ω_probe, rf_squid.P2.source.I => 0.0,
    rf_squid.P1.Rₙ.r     => 50.0/R₀,
    rf_squid.P2.Rₙ.r     => 50.0/R₀,
    rf_squid.J1.r        => 1.0e6/R₀,
    rf_squid.J1.βc       => 1.0e-15*R₀*ωc,
    rf_squid.L1.βL       => 0.5*βL,
    rf_squid.L2.βL       => 0.5*βL,
)

sys = HarmonicSystem(rf_squid, rf_squid.P1.source.ω, 1, determine_jacobian = true)

βL_vals = 0.6:0.1:1.0
f_vals  = collect(0.0:0.005:1.0)
S21_dB  = zeros(length(f_vals), length(βL_vals))

for (jβ, βL) in enumerate(βL_vals)
    ps = make_ps(βL)

    prob = HarmonicProblem(sys, ps, parameter_sweep = [rf_squid.Φₑ2.Φₑ => 2π .* (f_vals)])
    solve!(prob)

    δU = perturbation_response(sys, rf_squid.P1.source.I, merge(ps, Dict(rf_squid.Φₑ2.Φₑ => 2π*0.5)), amplitude = 1.0)

    for (jf, f_ext) in enumerate(f_vals)
        ps_f = merge(ps, Dict(rf_squid.Φₑ2.Φₑ => 2π*(f_ext)))
        lin = LinearisedProblem(sys, ps_f, δU, [Ω_probe], U₀ = real.(prob.result.solution[:, jf]))
        solve!(lin)

        V₁ = get_solution(lin, rf_squid.P1.dφ, 1)[1] * R₀ * I₀
        I₁ = get_solution(lin, rf_squid.P1.i,  1)[1] * I₀
        V₂ = get_solution(lin, rf_squid.P2.dφ, 1)[1] * R₀ * I₀
        a₁ = 0.5*(V₁ + Z0*I₁)/sqrt(Z0)
        S21_dB[jf, jβ] = 20*log10(abs(V₂/sqrt(Z0)) / abs(a₁))
    end
    println("βL = ", βL, ": S21 range [", round(minimum(S21_dB[:, jβ]), digits = 1), ", ",
            round(maximum(S21_dB[:, jβ]), digits = 1), "] dB, peak at Φₑ = ",
            f_vals[argmax(S21_dB[:, jβ])], " Φ₀")
end

p = plot(xlabel = "Norm_Ext_Flux", ylabel = "dB(S(2,1))",
             title = "rf-SQUID coupler, 5 GHz probe",
             xlim = (0.0, 1.0), xticks = 0.0:0.1:1.0,
             ylim = (-80, 0), yticks = -80:20:0, legend = :topright)
for (jβ, βL) in enumerate(βL_vals)
    plot!(p, f_vals, S21_dB[:, jβ], lw = 2, label = "βL = $(βL)")
end

savefig(p, joinpath(pkgdir(JosephsonLoops), "docs", "images", "rf-squid-coupler.png"))
display(p)
