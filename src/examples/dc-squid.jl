# DC SQUID: flux to voltage responsivity.
#
# Two junctions in a loop with a DC bias current, threaded by external flux, voltage read
# across R2. The time domain solve gives the quasistatic responsivity dV/dΦ. The SQUID then
# runs at its own Josephson frequency, so the working point comes from autonomous harmonic
# balance, which solves for that frequency, and the flux response around it comes from the
# linearisation, read at the upper sideband from the carrier out to 1 GHz offset.
using JosephsonLoops, ModelingToolkit, Plots
@parameters ωHB

# One loop inductance, two junctions, DC bias, external flux, and voltage readout.
loops = [["Lt", "J1", "J2"], ["J2", "Idc"], ["Idc", "R2"]]
squid, _, guesses = build_circuit(process_netlist(loops, ext_flux=[true, false, false]))

Φ0 = JosephsonLoops.Φ₀
Ic, Rj, Lsq = 6.3e-6, 6.0, 200e-12
ωc = Rj * Ic / (Φ0 / 2π)
βC_paper = 1.0 # Assumed: the paper gives βC ≈ 1 as optimum guidance, not device Cj.
Cj_assumed = βC_paper * Φ0 / (π * Ic * Rj^2)

ps = Dict{Num,Float64}(
    squid.Idc.I => 1.8, squid.Idc.ω => 0.0,
    squid.Lt.βL => 2π * Lsq * Ic / Φ0, # Model uses flux units Φ0/(2π); Lt is total Lsq.
    squid.J1.βc => 2βC_paper, squid.J2.βc => 2βC_paper,
    squid.J1.r => 1.0, squid.J2.r => 1.0, # Rj/Rj
    squid.R2.r => 1.0, # Assumed readout load Rload = Rj; not specified in the paper.
    squid.Φₑ1.Φₑ => π / 2, # Φ0/4 in model units.
)

# Average voltage after transients for small static flux offsets estimates the
# quasistatic responsivity without resolving the GHz carrier as a probe.
δφ = 1e-3
function voltage_at(φₑ)
    p = merge(ps, Dict{Num,Float64}(squid.Φₑ1.Φₑ => φₑ))
    sol = tsolve(squid, guesses, p, (0.0, 10e-9) .* ωc; guesses)
    return mean_voltage(sol, squid.R2.r * squid.R2.i) * (Rj * Ic)
end

V₋, V₊ = voltage_at(π / 2 - δφ), voltage_at(π / 2 + δφ)
model_μV_per_Φ0 = abs(V₊ - V₋) / (2δφ) * 2π * 1e6
theory_μV_per_Φ0 = Rj / Lsq * Φ0 * 1e6
βL_paper = Lsq * Ic / Φ0


# Linearise about the running state and sweep upper sidebands from the carrier
# through 1 GHz offset. This is flux-to-voltage responsivity in V/Φ₀, not power gain.
tspan = (0.0, 10e-9) .* ωc
tsol = tsolve(squid, guesses, ps, tspan; guesses)
ω0_guess = (abs(late_phase_rate(tsol.t, tsol[squid.J1.φ])) +
            abs(late_phase_rate(tsol.t, tsol[squid.J2.φ]))) / 2

sys = HarmonicSystem(squid, ωHB, 2;
    autonomous=true,
    drifting_states=Dict(squid.J1.φ => 1, squid.J2.φ => -1),
    determine_jacobian=true)
prob = HarmonicProblem(sys, ps)
iω0 = JosephsonLoops.var_index(unknowns(sys.system), sys.autonomous_frequency)
prob.U₀[iω0] = ω0_guess
U = real.(JosephsonLoops.solve!(prob))
ω0 = U[iω0]
residual = maximum(abs.(prob.problem.f(U, prob.problem.p)))
@assert residual < 1e-8 "Autonomous HB did not converge"

δU = perturbation_response(sys, squid.Φₑ1.Φₑ, ps, amplitude=1.0)
f_gain = collect(range(0.0, 1.0e9, length=101))
Ω_gain = ω0 .+ 2π .* f_gain ./ ωc
lin = LinearisedProblem(sys, ps, δU, Ω_gain; U₀=U)
JosephsonLoops.solve!(lin)
V_per_Φ0 = 2π * Rj * Ic .* get_solution(lin, squid.R2.r * squid.R2.i, 1)
@assert all(isfinite, real.(V_per_Φ0)) && all(isfinite, imag.(V_per_Φ0)) "Non-finite flux response"

# ---- figure: flux response against offset from the carrier ---------------------------------
p = plot(f_gain ./ 1e9, abs.(V_per_Φ0) .* 1e6, lw = 2, label = false,
         xlabel = "Offset from the carrier (GHz)", ylabel = "|dV/dΦ| (μV/Φ₀)",
         title = "DC SQUID flux response, bias 1.8 Ic at Φ₀/4")
savefig(p, joinpath(pkgdir(JosephsonLoops), "docs", "images", "dc-squid.png"))
display(p)
