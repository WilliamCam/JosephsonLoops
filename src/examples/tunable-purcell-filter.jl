# Flux tunable Purcell filter: a lumped model of the readout filter of Xiao et al.,
# arXiv:2507.06988, with the parameters of its Table S2.
#
# The resonator is a lumped LC to ground between an input and an output coupling capacitor.
# A SQUID in series with the inductor tunes it: two junctions, 0.085 and 0.315 μA, in a loop
# threaded by external flux.
#
# Part 1 is the paper's Fig. 1c: S21 of a weak probe against flux.
# Part 2 is the paper's Fig. 1d: S21 against the power of a strong drive, by harmonic balance.
# Part 3 is a parameter optimisation. The filter should sit on a 6.5 GHz readout tone with the
# paper's 150 MHz linewidth. A cost function runs the part 1 simulation and measures how far
# the passband is from that target, and Optim.jl minimises it over the flux and the output
# coupling capacitor. Any other circuit parameter can be handed to the optimiser the same way.

using JosephsonLoops
using ModelingToolkit
using Optim
using Plots

# ---- circuit: P1 - Cin - node A - Cout - P2, with Lr + SQUID and Cr from node A to ground
loops = [["P1", "Cin", "Lr", "J1"], ["J1", "J2"], ["Lr", "J2", "Cr"], ["Cr", "Cout", "P2"]]
purcell, u0, guesses = build_circuit(process_netlist(loops, ext_flux = [false, true, false, false]))
flux_bias = purcell.Φₑ2.Φₑ
drive_tone, drive_current = purcell.P1.source.ω, purcell.P1.source.I

# ---- normalisation: I₀ is the total SQUID critical current, R₀ the line impedance
I₀ = 0.4e-6
R₀ = 50.0
ωc = R₀*I₀/(Φ₀/2π)
GHz(f) = 2π*f*1e9/ωc             # frequency in GHz to the normalised angular frequency

# ---- element values
input_capacitance, output_capacitance = 15.7e-15, 106.5e-15    # the two coupling capacitors
resonator_inductance = 1.157e-9                                 # lumped value that tracks the paper's line model
total_capacitance = 1/((2π*9.3e9)^2*resonator_inductance)       # the resonator sits at 9.3 GHz without the SQUID

parameters = Dict{Num,Float64}(
    drive_tone => GHz(6.5), drive_current => 0.0, flux_bias => 0.0,     # no drive and no flux until a part sets them
    purcell.P2.source.ω => GHz(6.5), purcell.P2.source.I => 0.0,
    purcell.P1.Rₙ.r => 1.0, purcell.P2.Rₙ.r => 1.0,                     # 50 ohm ports
    purcell.Cin.βc  => input_capacitance*R₀*ωc,
    purcell.Cout.βc => output_capacitance*R₀*ωc,
    purcell.Cr.βc   => (total_capacitance - input_capacitance - output_capacitance)*R₀*ωc,   # the couplers load the resonator too
    purcell.Lr.βL   => resonator_inductance*I₀/(Φ₀/2π),
    purcell.J1.α => 0.085e-6/I₀, purcell.J2.α => 0.315e-6/I₀,           # junction critical currents
    purcell.J1.βc => 1e-15*R₀*ωc, purcell.J2.βc => 1e-15*R₀*ωc,         # small junction capacitance
    purcell.J1.r => 1e6/R₀, purcell.J2.r => 1e6/R₀,
)

# with r = 1 the incoming wave at port 1 is (V₁ + I₁)/2 and the outgoing wave at port 2 is V₂
s21 = 2*purcell.P2.dφ/(purcell.P1.dφ + purcell.P1.i)

# ---- the weak probe simulation, used by parts 1 and 3 -------------------------------
flux_system = HarmonicSystem(purcell, drive_tone, 1, determine_jacobian = true)
probe_frequencies = collect(5.6:0.002:8.0)                      # GHz
probe = perturbation_response(flux_system, drive_current, parameters, amplitude = 1.0)

# |S21| across the probe frequencies for one flux (in Φ₀) and one output capacitance (in farads)
function transmission(flux, capacitance = output_capacitance)
    design = merge(parameters, Dict(flux_bias => 2π*flux, purcell.Cout.βc => capacitance*R₀*ωc,
                                    purcell.Cr.βc => (total_capacitance - input_capacitance - capacitance)*R₀*ωc))
    # the working point: the flux is ramped up from zero, which keeps the SQUID on its stable branch
    ramp = HarmonicProblem(flux_system, design, parameter_sweep = [flux_bias => 2π*flux .* collect(0.0:0.05:1.0)])
    solve!(ramp)
    # the probe response, linearised around that working point
    response = LinearisedProblem(flux_system, design, probe, GHz.(probe_frequencies), U₀ = real.(ramp.result.solution[:, end]))
    solve!(response)
    return abs.(get_solution(response, s21, 1))
end

# ---- part 1: weak probe against flux ------------------------------------------------
flux_values = collect(-0.75:0.025:0.75)                         # in units of Φ₀
flux_map = reduce(hcat, transmission.(flux_values))
peak_frequency = [probe_frequencies[argmax(column)] for column in eachcol(flux_map)]
println("filter tunes from ", minimum(peak_frequency), " to ", maximum(peak_frequency), " GHz; the paper measures 6.02 to 7.06 GHz")

# ---- part 2: strong drive at zero flux, swept in frequency at each drive power -------
drive_system = HarmonicSystem(purcell, drive_tone, 2, tearing = false)   # this circuit needs every variable kept
drive_frequencies = collect(6.4:0.005:7.4)                      # GHz
drive_powers = collect(-104.0:1.0:-80.0)                        # dBm arriving at port 1
# the incoming wave is half the source current and carries |a|²/2 in units of R₀I₀²
drive_currents = 2 .* sqrt.(2e-3 .* 10 .^ (drive_powers ./ 10) ./ (R₀*I₀^2))
drive_sweep = HarmonicProblem(drive_system, parameters,
                              parameter_sweep = [drive_tone => GHz.(drive_frequencies), drive_current => drive_currents])
solve!(drive_sweep)
drive_map = abs.(get_solution(drive_sweep, s21, 1))

# ---- part 3: the flux and output capacitor that put a 150 MHz passband on 6.5 GHz ----
target_frequency, target_width = 6.5, 0.15                      # GHz

# centre and width of the passband: the probe frequencies within 3 dB of the peak
function passband(response)
    inside = probe_frequencies[response .>= maximum(response)/sqrt(2)]
    return (first(inside) + last(inside))/2, last(inside) - first(inside)
end

# the cost of a design: how far its passband is from the target
function cost(design)
    flux, capacitance_fF = design
    centre, width = passband(transmission(flux, capacitance_fF*1e-15))
    return (centre - target_frequency)^2 + (width - target_width)^2
end

start = [0.25, output_capacitance*1e15]                         # a quarter flux quantum and the paper's capacitor
result = optimize(cost, start, NelderMead())
best = Optim.minimizer(result)
start_response, best_response = transmission(start[1]), transmission(best[1], best[2]*1e-15)
for (label, design, response) in (("start", start, start_response), ("optimum", best, best_response))
    centre, width = passband(response)
    println(label, ": ", round(design[1], digits = 3), " Φ₀ and ", round(design[2], digits = 1), " fF give a passband ",
            round(Int, width*1e3), " MHz wide at ", round(centre, digits = 3), " GHz")
end
println("the optimiser ran ", Optim.f_calls(result), " simulations")

# ---- figure: one panel per part -----------------------------------------------------
flux_plot = heatmap(flux_values, probe_frequencies, flux_map, c = :coolwarm, colorbar_title = "|S₂₁|", ylim = (5.8, 7.6),
                    xlabel = "Applied flux (Φ₀)", ylabel = "Frequency (GHz)", title = "Weak probe against flux")
drive_plot = heatmap(drive_powers, drive_frequencies, drive_map, c = :coolwarm, colorbar_title = "|S₂₁|",
                     xlabel = "Drive power at port 1 (dBm)", ylabel = "Frequency (GHz)", title = "Strong drive at zero flux")
optimum_plot = plot(probe_frequencies, 20 .* log10.(start_response), lw = 2, ls = :dash, color = :black, label = "start",
                    xlabel = "Frequency (GHz)", ylabel = "|S₂₁| (dB)", title = "Passband before and after optimisation",
                    legend = :bottomright)
plot!(optimum_plot, probe_frequencies, 20 .* log10.(best_response), lw = 2, color = :red, label = "optimum")
vspan!(optimum_plot, [target_frequency - target_width/2, target_frequency + target_width/2], color = :grey, alpha = 0.2, label = "target")

figure = plot(flux_plot, drive_plot, optimum_plot, layout = (1, 3), size = (1650, 450),
              left_margin = 8Plots.mm, bottom_margin = 8Plots.mm)
savefig(figure, joinpath(pkgdir(JosephsonLoops), "docs", "images", "tunable-purcell-filter.png"))
display(figure)
