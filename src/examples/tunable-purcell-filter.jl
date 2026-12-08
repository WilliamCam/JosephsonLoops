# Flux tunable Purcell filter: a lumped model of the readout filter of Xiao et al.,
# arXiv:2507.06988, with the parameters of its Table S2.
#
# The real filter is a half wave resonator with a SQUID at its midpoint, coupled capacitively
# to the feedline at both ends and tuned by flux from 6.02 to 7.06 GHz. The paper models it
# with a transmission line formula (its Eqs. S6 to S9). Here the resonator is a lumped LC to
# ground between the two coupling capacitors, with the SQUID in series with the inductor; the
# SQUID is the paper's two junctions, 0.085 and 0.315 μA, in a loop threaded by external flux.
# The lumped inductance is set so that this circuit follows the paper's distributed solution
# across the tuning range, so the comparison below tests the SQUID and the flux handling, not
# the resonator model. One lumped L and C cannot match the tuning range and the bandwidth at
# the same time, so the passband here is a few times wider than the paper's 150 MHz.
#
# Part 1 has no pump. Each flux value is a static working point, and the transmission S21 of
# a weak probe is read from the linearised response, swept across the filter. The passband
# peaks are compared with the paper's formula for the filter frequency.
#
# Part 2 is the power dependence of the paper's Fig. 1d, taken further than the paper goes.
# The filter is driven at zero flux with a tone of increasing amplitude, swept across the
# passband by harmonic balance in both directions. At weak drive the passband moves down as
# the drive grows because the SQUID inductance rises with current, and the shift is reported
# against the energy stored in the filter. At strong drive the SQUID current approaches its
# critical current, the peak leans over, and the upward and downward sweeps follow different
# branches, which is the hysteresis of a softening resonator. Those strongest curves show what
# the two harmonic solution does; the real device would switch to the voltage state there.

using JosephsonLoops
using ModelingToolkit
using Plots

# ---- circuit: P1 - Cin - node A - Cout - P2, with Lr + SQUID and Cr from node A to ground
loops = [["P1", "Cin", "Lr", "J1"], ["J1", "J2"], ["Lr", "J2", "Cr"], ["Cr", "Cout", "P2"]]
purcell_filter, initial_state, guesses = build_circuit(process_netlist(loops, ext_flux = [false, true, false, false]))

# ---- normalisation: I₀ is the total SQUID critical current, R₀ the line impedance
critical_current_1, critical_current_2 = 0.085e-6, 0.315e-6
I₀ = critical_current_1 + critical_current_2
R₀ = 50.0
ωc = R₀*I₀/(Φ₀/2π)
normalised_frequency(frequency_GHz) = 2π*frequency_GHz*1e9/ωc

# ---- element values from Table S2
coupling_capacitance_in, coupling_capacitance_out = 15.7e-15, 106.5e-15
bare_resonance_frequency = 9.3e9                                # resonance without the SQUID
line_inductance_per_metre, line_capacitance_per_metre = 464e-9, 203e-12
line_length = 1/sqrt(line_inductance_per_metre*line_capacitance_per_metre)/(2*bare_resonance_frequency)   # half wave length, 5.5 mm
line_inductance = line_inductance_per_metre*line_length
resonator_inductance = 0.45*line_inductance                     # lumped value that tracks the distributed solution of Eq. S6
resonator_capacitance = 1/((2π*bare_resonance_frequency)^2*resonator_inductance) -
                        coupling_capacitance_in - coupling_capacitance_out   # the coupling capacitors also load the resonator

parameters = Dict{Num,Float64}(
    purcell_filter.P1.source.I => 0.0, purcell_filter.P2.source.I => 0.0,     # ports carry no drive
    purcell_filter.P1.Rₙ.r => 1.0, purcell_filter.P2.Rₙ.r => 1.0,
    purcell_filter.Cin.βc  => coupling_capacitance_in*R₀*ωc,
    purcell_filter.Cout.βc => coupling_capacitance_out*R₀*ωc,
    purcell_filter.Cr.βc   => resonator_capacitance*R₀*ωc,
    purcell_filter.Lr.βL   => resonator_inductance*I₀/(Φ₀/2π),
    purcell_filter.J1.α => critical_current_1/I₀, purcell_filter.J2.α => critical_current_2/I₀,
    purcell_filter.J1.βc => 1e-15*R₀*ωc, purcell_filter.J2.βc => 1e-15*R₀*ωc,   # small junction capacitance
    purcell_filter.J1.r => 1e6/R₀, purcell_filter.J2.r => 1e6/R₀,
)

# ---- part 1: flux swept working points, one harmonic, continued from point to point ---------
flux_system = HarmonicSystem(purcell_filter, purcell_filter.P1.source.ω, 1, determine_jacobian = true)
flux_values = collect(0.0:0.05:0.5)                                       # in units of Φ₀
probe_frequencies_GHz = collect(5.5:0.005:7.5)
probe_frequencies = normalised_frequency.(probe_frequencies_GHz)
# the HB tone is the port source at a fixed frequency with zero amplitude; the probe is swept below
parameters_with_tone = merge(parameters, Dict(purcell_filter.P1.source.ω => normalised_frequency(6.5),
                                              purcell_filter.P2.source.ω => normalised_frequency(6.5)))
flux_sweep = HarmonicProblem(flux_system, parameters_with_tone,
                             parameter_sweep = [purcell_filter.Φₑ2.Φₑ => 2π .* flux_values])
solve!(flux_sweep)

# ---- S21 of a weak probe at every flux value
probe_perturbation = perturbation_response(flux_system, purcell_filter.P1.source.I,
                                           merge(parameters_with_tone, Dict(purcell_filter.Φₑ2.Φₑ => 0.0)), amplitude = 1.0)
transmission_dB = zeros(length(probe_frequencies_GHz), length(flux_values))
passband_frequency = zeros(length(flux_values))
for (flux_index, flux) in enumerate(flux_values)
    working_point_parameters = merge(parameters_with_tone, Dict(purcell_filter.Φₑ2.Φₑ => 2π*flux))
    probe_response = LinearisedProblem(flux_system, working_point_parameters, probe_perturbation, probe_frequencies,
                                       U₀ = real.(flux_sweep.result.solution[:, flux_index]))
    solve!(probe_response)
    port1_voltage = get_solution(probe_response, purcell_filter.P1.dφ, 1)
    port1_current = get_solution(probe_response, purcell_filter.P1.i, 1)
    port2_voltage = get_solution(probe_response, purcell_filter.P2.dφ, 1)
    # with r = 1 the incoming wave at port 1 is (V₁ + I₁)/2 and the outgoing wave at port 2 is V₂
    transmission_dB[:, flux_index] = 20 .* log10.(abs.(2 .* port2_voltage ./ (port1_voltage .+ port1_current)))
    passband_frequency[flux_index] = probe_frequencies_GHz[argmax(transmission_dB[:, flux_index])]
end

# the paper's own model: Eq. S8 with the SQUID inductance of Eq. S9
squid_inductance(flux) = Φ₀/(2π*sqrt((critical_current_1 - critical_current_2)^2 +
                                     4critical_current_1*critical_current_2*cos(π*flux)^2))
frequency_approximation = bare_resonance_frequency ./ (1 .+ squid_inductance.(flux_values) ./ line_inductance) ./ 1e9
# the paper's exact condition, Eq. S6, cot(πx/2) = (πLs/2Lul) x with x = ω/ω0, solved by bisection
function line_model_frequency(flux)
    mismatch(x) = cot(π*x/2) - π*squid_inductance(flux)/(2line_inductance)*x
    lower, upper = 0.3, 0.999
    for _ in 1:60
        midpoint = (lower + upper)/2
        mismatch(midpoint) > 0 ? (lower = midpoint) : (upper = midpoint)
    end
    return bare_resonance_frequency*(lower + upper)/2/1e9
end
frequency_line_model = line_model_frequency.(flux_values)
println("filter tunes from ", passband_frequency[end], " GHz at Φ₀/2 to ", passband_frequency[1], " GHz at zero flux; ",
        "the paper's formula gives ", round(frequency_approximation[end], digits = 2), " to ",
        round(frequency_approximation[1], digits = 2), " GHz, measured 6.02 to 7.06 GHz")

# ---- part 2: pumped working points, the passband against drive amplitude at zero flux --------
# The same pump sweep as the JPA example, once upward and once downward in frequency for each
# amplitude. The downward sweep starts from the end of the upward one, so where the response
# is single valued the two coincide, and where it is not they separate.
drive_system = HarmonicSystem(purcell_filter, purcell_filter.P1.source.ω, 2, determine_jacobian = true)   # keeps every variable, which this circuit needs
drive_frequencies_GHz = collect(6.4:0.002:7.4)
drive_frequencies = normalised_frequency.(drive_frequencies_GHz)
drive_amplitudes = [0.2, 0.4, 0.8, 1.6, 2.4, 3.2, 4.0]          # drive current in units of I₀, 80 nA to 1.6 μA
weak_drive = drive_amplitudes .<= 1.6                           # the drives used for the shift per unit energy
total_capacitance = resonator_capacitance + coupling_capacitance_in + coupling_capacitance_out   # holds the stored energy
transmission_up_dB = zeros(length(drive_frequencies_GHz), length(drive_amplitudes))
transmission_down_dB = zeros(length(drive_frequencies_GHz), length(drive_amplitudes))
driven_passband_frequency = zeros(length(drive_amplitudes))
stored_energy = zeros(length(drive_amplitudes))
squid_current = zeros(length(drive_amplitudes))                 # amplitude at the passband, in units of I₀
squid_phase = zeros(length(drive_amplitudes))                   # swing of the junction phase at the passband, radians
hysteresis_width = zeros(length(drive_amplitudes))              # frequency range where the two sweeps differ, GHz
starting_state = zeros(length(unknowns(drive_system.system)))   # each amplitude starts from the previous one's solution

transmission(sweep) = begin
    port1_voltage = get_solution(sweep, purcell_filter.P1.dφ, 1)
    port1_current = get_solution(sweep, purcell_filter.P1.i, 1)
    port2_voltage = get_solution(sweep, purcell_filter.P2.dφ, 1)
    20 .* log10.(abs.(2 .* port2_voltage ./ (port1_voltage .+ port1_current))), port2_voltage
end

for (drive_index, drive_amplitude) in enumerate(drive_amplitudes)
    drive_parameters = merge(parameters, Dict(purcell_filter.P1.source.I => drive_amplitude,
                                              purcell_filter.P2.source.ω => normalised_frequency(7.0),
                                              purcell_filter.Φₑ2.Φₑ => 0.0))
    # upward in frequency
    sweep_up = HarmonicProblem(drive_system, drive_parameters,
                               parameter_sweep = [purcell_filter.P1.source.ω => drive_frequencies])
    sweep_up.U₀ .= starting_state
    solve!(sweep_up)
    global starting_state = real.(sweep_up.result.solution[:, 1])
    # downward in frequency, continued from the end of the upward sweep
    sweep_down = HarmonicProblem(drive_system, drive_parameters,
                                 parameter_sweep = [purcell_filter.P1.source.ω => reverse(drive_frequencies)])
    sweep_down.U₀ .= real.(sweep_up.result.solution[:, end])
    solve!(sweep_down)

    transmission_up_dB[:, drive_index], port2_voltage = transmission(sweep_up)
    transmission_down_dB[:, drive_index] = reverse(first(transmission(sweep_down)))
    hysteresis_width[drive_index] = count(abs.(transmission_up_dB[:, drive_index] .- transmission_down_dB[:, drive_index]) .> 0.1) *
                                    (drive_frequencies_GHz[2] - drive_frequencies_GHz[1])

    # passband, stored energy and SQUID current from the upward sweep
    peak_index = clamp(argmax(transmission_up_dB[:, drive_index]), 2, length(drive_frequencies_GHz) - 1)
    # peak position by a parabola through the three points around the maximum, finer than the grid
    left, centre, right = transmission_up_dB[peak_index-1, drive_index], transmission_up_dB[peak_index, drive_index],
                          transmission_up_dB[peak_index+1, drive_index]
    frequency_step = drive_frequencies_GHz[2] - drive_frequencies_GHz[1]
    driven_passband_frequency[drive_index] = drive_frequencies_GHz[peak_index] + 0.5*(left - right)/(left - 2centre + right)*frequency_step
    # peak voltage on the resonator node, from the port 2 voltage and the drop across Cout, in volts
    resonator_voltage = abs(port2_voltage[peak_index]) *
                        sqrt(1 + 1/(drive_frequencies[peak_index]*parameters[purcell_filter.Cout.βc])^2) * R₀*I₀
    stored_energy[drive_index] = 0.5 * total_capacitance * resonator_voltage^2      # at the passband, joules
    # the inductor is in series with the SQUID, so it carries the SQUID current
    squid_current[drive_index] = abs(get_solution(sweep_up, purcell_filter.Lr.i, 1)[peak_index])
    squid_phase[drive_index] = abs(get_solution(sweep_up, purcell_filter.J1.φ, 1)[peak_index])
end
for drive_index in eachindex(drive_amplitudes)
    println("drive ", drive_amplitudes[drive_index], " I₀: passband ", round(driven_passband_frequency[drive_index], digits = 4),
            " GHz, SQUID current ", round(squid_current[drive_index], digits = 2), " I₀, phase swing ",
            round(squid_phase[drive_index], digits = 2), " rad, stored energy ",
            round(stored_energy[drive_index]*1e21, digits = 4), " zJ, hysteresis over ",
            round(hysteresis_width[drive_index]*1e3, digits = 0), " MHz")
end
# the shift per unit of stored energy, a least squares line through the weak drives
weak_energy, weak_frequency = stored_energy[weak_drive], driven_passband_frequency[weak_drive]
mean_energy = sum(weak_energy)/length(weak_energy)
mean_frequency = sum(weak_frequency)/length(weak_frequency)
shift_per_energy = sum((weak_energy .- mean_energy) .* (weak_frequency .- mean_frequency)) /
                   sum((weak_energy .- mean_energy).^2) * 1e9                     # Hz per J
println("passband shift at weak drive: ", round(-shift_per_energy*1e-6*1e-21, digits = 2), " MHz down per zJ of stored energy")

# ---- figure: transmission at every second flux value, the resonance against flux, the driven sweeps
flux_transmission_plot = plot(xlabel = "Frequency (GHz)", ylabel = "|S₂₁| (dB)", title = "Transmission through the filter",
                              legend = :outertopright, ylim = (-40, 0), lw = 2)
for flux_index in 1:2:length(flux_values)
    plot!(flux_transmission_plot, probe_frequencies_GHz, transmission_dB[:, flux_index], lw = 2, label = "$(flux_values[flux_index]) Φ₀")
end
tuning_plot = plot(flux_values, passband_frequency, lw = 2, marker = :circle, ms = 4, label = "passband peak, this model",
                   xlabel = "Applied flux (Φ₀)", ylabel = "Resonance (GHz)", title = "Filter frequency against flux",
                   legend = :bottomleft)
plot!(tuning_plot, flux_values, frequency_line_model, lw = 2, color = :black, label = "paper's line model, Eq. S6 solved exactly")
plot!(tuning_plot, flux_values, frequency_approximation, lw = 2, ls = :dash, color = :black, label = "paper's approximation, Eq. S8")
drive_plot = plot(xlabel = "Frequency (GHz)", ylabel = "|S₂₁| (dB)", title = "Driven response at zero flux: solid up, dashed down",
                  legend = :outertopright)
for drive_index in eachindex(drive_amplitudes)
    plot!(drive_plot, drive_frequencies_GHz, transmission_up_dB[:, drive_index], lw = 2, color = drive_index,
          label = "drive $(drive_amplitudes[drive_index]) I₀")
    plot!(drive_plot, drive_frequencies_GHz, transmission_down_dB[:, drive_index], lw = 2, ls = :dash, color = drive_index,
          label = "")
end
figure = plot(flux_transmission_plot, tuning_plot, drive_plot, layout = (3, 1), size = (820, 1050),
              left_margin = 8Plots.mm, bottom_margin = 4Plots.mm)
savefig(figure, joinpath(pkgdir(JosephsonLoops), "docs", "images", "tunable-purcell-filter.png"))
display(figure)
