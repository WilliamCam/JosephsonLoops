struct FourierBasis
    dc_coeff::Num
    d_dc_coeff::Num
    cos_coeffs::Symbolics.Arr{Num, 1}
    sin_coeffs::Symbolics.Arr{Num, 1}

    # Symbolic first derivative variable e.g (d/dt A₁) needed for linearised jacobian J₁
    d_cos_coeffs::Symbolics.Arr{Num, 1}
    d_sin_coeffs::Symbolics.Arr{Num, 1}

    # Symbolic second derivative variables (d²/dt² A₁) needed for the δ²·J₂ term that
    # makes the linearised response exact in detuning (previously first-order only)
    d2_dc_coeff::Num
    d2_cos_coeffs::Symbolics.Arr{Num, 1}
    d2_sin_coeffs::Symbolics.Arr{Num, 1}

    fourier_indicies::Vector{Tuple{Int,Int}}
    coeff_map::Dict{Tuple{Tuple{Int,Int},Symbol}, Num}
end

# The DC gauge freedom of a projected harmonic system. `states` are the state indices whose
# constant (DC) coefficient is undetermined because the state enters the equations only
# differentiated. `equations` are the equation indices whose DC balance is removed with them;
# they come from each state's governing equation and need not follow state order. Downstream
# code needs both to skip the same rows when reading a solution or building a probe drive.
struct DCGauge
    states::Vector{Int}
    equations::Vector{Int}
end

struct HarmonicSystem
    system::ModelingToolkit.AbstractSystem
    time_domain_system::ModelingToolkit.System
    ω::Tuple{Num,Num} # (ω1, ω2) in multi-tone systems
    N::Int
    harmonic_ansatz::Vector{Num}
    variable_map::Dict{Num, FourierBasis}
    jacobian::Union{Tuple{Matrix{Num}, Matrix{Num}}, Tuple{Matrix{Num}, Matrix{Num}, Matrix{Num}}, Nothing}
    autonomous_frequency::Union{Num,Nothing}
    dc_gauge::DCGauge
end

struct HarmonicResult
    dependent_parameters::Union{Num,Vector{Num}}
    solution::AbstractArray
    #TODO: add retcodes
end

struct HarmonicProblem
    harmonic_system::HarmonicSystem
    problem::NonlinearSolve.NonlinearProblem
    parameters::Dict
    parameter_sweep::Union{Vector{Pair{Num, Vector{Float64}}}, Nothing}
    U₀::Vector{Float64}
    result::HarmonicResult
end

function _show_harmonic_system(io::IO, sys::HarmonicSystem)
    print(io, "HarmonicSystem\n")
    print(io, "  Pump tones: ", sys.ω, "\n")
    print(io, "  harmonics: ", sys.N, "\n")
    print(io, "  Fourier variables: ", length(sys.variable_map), "\n")
    print(io, "  equations: ", length(equations(sys.system)), "\n")
    jacobian_order = isnothing(sys.jacobian) ? "not computed" : "Yes"
    print(io, "  jacobians: ", jacobian_order, "\n")
    print(io, "  gauge-free DC states: ", isempty(sys.dc_gauge.states) ? "none" : sys.dc_gauge.states, "\n")
    print(io, "  autonomous frequency: ", isnothing(sys.autonomous_frequency) ? "no" : "yes", "\n")
end

function _show_fourier_basis(io::IO, basis::FourierBasis)
    print(io, "FourierBasis\n")
    print(io, "  harmonics: ", length(basis.fourier_indicies), "\n")
    print(io, "  indices: ", basis.fourier_indicies, "\n")
    print(io, "  coefficient map entries: ", length(basis.coeff_map), "\n")
    print(io, "  first derivatives: ", length(basis.d_cos_coeffs) + length(basis.d_sin_coeffs), "\n")
    print(io, "  second derivatives: ", length(basis.d2_cos_coeffs) + length(basis.d2_sin_coeffs), "\n")
end

function _show_harmonic_result(io::IO, result::HarmonicResult)
    print(io, "HarmonicResult\n")
    print(io, "  dependent parameters: ", result.dependent_parameters, "\n")
    print(io, "  solution size: ", size(result.solution), "\n")
    print(io, "  solution element type: ", eltype(result.solution))
end

function _show_harmonic_problem(io::IO, problem::HarmonicProblem)
    print(io, "HarmonicProblem\n")
    print(io, "  system: ", problem.harmonic_system.N, " harmonics, ",
        length(problem.harmonic_system.harmonic_ansatz), " coefficients\n")
    print(io, "  parameters: ", length(problem.parameters), "\n")
    if isnothing(problem.parameter_sweep)
        print(io, "  parameter sweep: none\n")
    else
        print(io, "  parameter sweep: ",
            [(sweep.first, length(sweep.second)) for sweep in problem.parameter_sweep], "\n")
    end
    print(io, "  initial state size: ", length(problem.U₀), "\n")
    print(io, "  result: ", size(problem.result.solution))
end

function Base.show(io::IO, ::MIME"text/plain", basis::FourierBasis)
    _show_fourier_basis(io, basis)
end

function Base.show(io::IO, basis::FourierBasis)
    print(io, "FourierBasis(", length(basis.fourier_indicies), " harmonics)")
end

function Base.show(io::IO, ::MIME"text/plain", sys::HarmonicSystem)
    _show_harmonic_system(io, sys)
end

function Base.show(io::IO, sys::HarmonicSystem)
    print(io, "HarmonicSystem(N=", sys.N, ", coefficients=", length(sys.harmonic_ansatz), ")")
end

function Base.show(io::IO, ::MIME"text/plain", result::HarmonicResult)
    _show_harmonic_result(io, result)
end

function Base.show(io::IO, result::HarmonicResult)
    print(io, "HarmonicResult(size=", size(result.solution), ")")
end

function Base.show(io::IO, ::MIME"text/plain", problem::HarmonicProblem)
    _show_harmonic_problem(io, problem)
end

function Base.show(io::IO, problem::HarmonicProblem)
    print(io, "HarmonicProblem(parameters=", length(problem.parameters),
        ", result_size=", size(problem.result.solution), ")")
end

# The DC gauge is removed when the system is built, so the Newton jacobian should be
# nonsingular. Keep Levenberg-Marquardt as a safety net for badly conditioned points.
function solve_working_point(prob; kwargs...)
    try
        ModelingToolkit.solve(prob; kwargs...)
    catch
        ModelingToolkit.solve(prob, NonlinearSolve.LevenbergMarquardt(); kwargs...)
    end
end

"""
    solve!(harmonic_problem::HarmonicProblem; continuation=true)

Solves the harmonic balance problem at every point of its parameter sweep. Mutates and
returns the solution array.

With `continuation = true`, each sweep point starts from the previous converged solution.
This is what lets a sweep follow a nonlinear branch, such as a Duffing response or a
hysteretic SQUID. When a multi dimensional sweep begins a new row it resets to `U₀` and
prints `Paused continuation`.

Keyword arguments other than `continuation` go to the nonlinear solver. If the default
solver fails at a sweep point, that point is retried with Levenberg-Marquardt, as the
linearised solve does.

# Returns
- the solution array, also reachable as `harmonic_problem.result.solution`. Read it with
  `get_solution`.
"""
function solve!(harmonic_problem::HarmonicProblem; continuation::Bool = true, kwargs...)
    result = harmonic_problem.result.solution
    nonlinear_prob = harmonic_problem.problem
    sweep_space = harmonic_problem.parameter_sweep
    continuation_axis = 1

    # the sweep starts from U₀ and, with continuation, from each converged point after that
    working_prob = remake(nonlinear_prob; u0 = copy(harmonic_problem.U₀))

    if isnothing(sweep_space)
        sol = solve_working_point(working_prob; kwargs...)
        result[:] .= sol.u
    else
        param_keys = [sweep_space[d].first for d in eachindex(sweep_space)]
        update_parameters! = ModelingToolkit.setp(working_prob, param_keys)
        param_space = CartesianIndices(axes(result)[2:end]) 
        for cart_index in param_space
            current_params = [sweep_space[axis].second[cart_index[axis]] for axis in eachindex(sweep_space)]

            if cart_index[continuation_axis] == 1 && cart_index != first(param_space)
                _cont_step = false
                print("Paused continuation")
            else
                _cont_step = continuation
            end
  
            update_parameters!(working_prob, current_params)
            #TODO: This should be made into a parallel Ensemble sweep using DiffEq.jl
            sol = solve_working_point(working_prob; kwargs...)
            for var_idx in axes(result, 1)
                full_idx = CartesianIndex(var_idx, cart_index.I...)
                result[full_idx] = sol.u[var_idx]
            end
            _cont_step ? working_prob.u0 .= sol.u : working_prob.u0 .= harmonic_problem.U₀
        end
    end

    return result
end

"""
    HarmonicProblem(harmonic_system, parameters; parameter_sweep=nothing, U₀=nothing)

Wraps a [`HarmonicSystem`](@ref) with numeric parameter values, ready for [`solve!`](@ref).

This is the steady state problem, meaning the circuit's own response to its drive. For the
response to a weak probe on top of a working point, use `LinearisedProblem` instead.

# Arguments
- `harmonic_system::HarmonicSystem`: from [`HarmonicSystem`](@ref).
- `parameters::Dict`: maps each parameter symbol to its value. This must end up as
  `Dict{Num,Float64}`. Writing an integer such as `J1.α => 1` instead of `1.0` widens the
  dictionary and fails later inside `get_solution` rather than here.

# Keywords
- `parameter_sweep`: a vector of pairs from a parameter to the vector of values it takes. The
  swept parameter must be absent from `parameters`, so delete it first.
- `U₀`: initial state vector. Defaults to zeros.

# Returns
- `HarmonicProblem`

!!! note
    `get_solution` on a `HarmonicProblem` only works when a `parameter_sweep` was supplied.
    Without one it prints `Non sweep output` and returns an uninitialised array rather than
    raising an error.

# Example

sweep_params = delete!(ps, P1.source.ω)
prob = HarmonicProblem(sys, sweep_params, parameter_sweep = [P1.source.ω => ω_vec])

"""
function HarmonicProblem(harmonic_system::HarmonicSystem, parameters::Dict; 
        parameter_sweep::Union{Vector{Pair{Num, Vector{Float64}}}, Nothing}=nothing, 
        U₀::Union{Vector{Float64},Nothing} = nothing, 
        kwargs...
    )
    system = harmonic_system.system
    system_unknowns = unknowns(system)
    _Nvars = length(system_unknowns)
    results_size = [_Nvars]
    dep_params = Num[]
    #Preallocate results object
    if !isnothing(parameter_sweep)
        for sweep in parameter_sweep
            sweep_param, vals = sweep
            results_size = vcat(results_size, length(vals))
            append!(dep_params, sweep_param)
        end
    end
    result_arr = Array{ComplexF64}(undef,results_size...) 
    output = HarmonicResult(dep_params, result_arr)

    #Determine inital condition state vector
    if isnothing(U₀)  
        U₀ = fill(0.0, length(unknowns(system)))
    end

    #Initialise NonlinearProblem
    system_parameters = merge(Dict(system_unknowns .=> U₀), parameters)
    nonlinear_prob = NonlinearProblem(system, system_parameters)

    return HarmonicProblem(harmonic_system, nonlinear_prob, parameters, parameter_sweep, U₀, output)
end

"""
    HarmonicSystem(sys, ω, N; tearing=true, determine_jacobian=false, intermod_order=0,
                   tones=nothing, commensurate_tol=1e-6, max_denominator=1000, oversample=2)

Builds the harmonic balance system for `sys`, a model returned by [`build_circuit`](@ref).

The circuit solution is written as a Fourier series in the drive tones, substituted into the
circuit equations, sampled on a collocation grid, and projected back onto the basis. The
result is an algebraic system in the Fourier coefficients.

# Arguments
- `sys`: the compiled model from `build_circuit`.
- `ω::Union{Num,Tuple{Num,Num}}`: the drive parameter, or a tuple of two for a two tone problem.
- `N::Int`: number of harmonics of the drive kept in the basis. `N = 2` keeps DC, the
  fundamental and the second harmonic. Raising it improves accuracy and costs build time.

# Keywords
- `determine_jacobian::Bool = false`: also build the jacobians needed by
  [`LinearisedProblem`](@ref). Set this whenever small signal analysis will follow. It forces
  `tearing = false`, because the linearised solve needs every variable to survive into the
  final model.
- `intermod_order::Int = 0`: admits mixing products `(m, n)` at `m*ω1 + n*ω2` subject to
  `m + |n| <= intermod_order`. Parametric conversion between two tones lives in these slots,
  so a strongly driven two tone circuit needs at least order 3. Order 0 keeps only pure
  harmonics of each tone and is not a useful setting for such a circuit.
- `tones::Union{Nothing,Tuple{<:Real,<:Real}} = nothing`: the two drive frequencies as plain
  numbers. Only their ratio is used, so any consistent unit works. If the ratio is near a
  small rational number a one dimensional commensurate grid is used and the second tone is
  shifted slightly to make the ratio exact. Otherwise, or if omitted, the two tone phases are
  sampled independently, which allows any ratio with no shift. The choice and any shift are
  reported when the system is built.
- `commensurate_tol::Real = 1e-6`: relative tolerance for accepting a rational tone ratio.
- `max_denominator::Int = 1000`: largest integers allowed in that ratio.
- `oversample::Int = 2`: extra collocation points beyond the minimum, which keeps aliased
  content off the occupied basis slots.
- `autonomous::Bool = false`: solve for an unknown fundamental frequency. The default
  Fourier ansatz is periodic in every state. For states with a secular phase ramp, list each
  state and its integer winding in `drifting_states`; its ansatz becomes
  `winding*ω₀*t + periodic_part`. This is useful for running Josephson phases, whose phase
  advances by one or more fundamental cycles per period.
- `drifting_states::Dict{Num,Int}`: state variables with a known integer winding relative to
  the autonomous fundamental. Use `1` or `-1` for opposite-running phases. This option
  requires `autonomous=true` and a single-tone system.

# Returns
- `HarmonicSystem`: pass to [`HarmonicProblem`](@ref) or [`LinearisedProblem`](@ref).

# Example

sys = HarmonicSystem(model, P1.source.ω, 2, determine_jacobian = true)

# two tones through one port
sys = HarmonicSystem(model, (P1.source.ω, P1.source.ω₂), 2,
                     determine_jacobian = true, intermod_order = 3,
                     tones = (4.65001e9, 4.85001e9))

"""
function HarmonicSystem(sys, ω::Union{Num,Tuple{Num,Num}}, N::Int; tearing::Bool=true, determine_jacobian::Bool=false,
        intermod_order::Int=0, tones::Union{Nothing,Tuple{<:Real,<:Real}}=nothing,
        commensurate_tol::Real=1e-6, max_denominator::Int=1000, oversample::Int=2,
        autonomous::Bool=false, drifting_states::Dict{Num,Int}=Dict{Num,Int}())
    # `typeof(ω) !== Tuple` was always true (Tuple{Num,Num} !== the UnionAll Tuple),
    # double-wrapping real two-tone inputs.
    if !(ω isa Tuple)
        ω = (ω, Num(0))
    end
    !autonomous && !isempty(drifting_states) &&
        throw(ArgumentError("drifting_states can only be used with autonomous=true"))
    autonomous && !isequal(ω[2], Num(0)) &&
        throw(ArgumentError("autonomous harmonic balance currently supports one tone"))

    # Two-tone grid selection, all in the backend (no integers in the API):
    #  * `tones` given (the pump frequencies as plain numbers, any consistent units —
    #    only the ratio is used) and the ratio is within commensurate_tol of a small
    #    rational: 1D commensurate grid (ω1 = p·ω0, ω2 = q·ω0), tone 2 snapped.
    #  * otherwise (no tones, or a nearly incommensurate ratio): a two dimensional phase
    #    grid, so both tones stay fully symbolic, any ratio is solvable and nothing is snapped.
    commensurate = nothing
    if !isequal(ω[2], Num(0))
        if tones === nothing
            @info "two tone harmonic balance: no tones given, sampling the two phases independently (any tone ratio, both tones symbolic)"
        else
            rat = rationalize(Int, float(tones[2] / tones[1]), tol = commensurate_tol)
            p, q = denominator(rat), numerator(rat)
            if max(p, q) > max_denominator
                @info "tone ratio $(tones[2]/tones[1]) has no rational form with integers <= $max_denominator within tol = $commensurate_tol, sampling the two phases independently"
            else
                snapped = (q / p) * tones[1]
                @info "commensurate two-tone grid: ω1:ω2 = $p:$q, tone 2 snapped to $(snapped) (relative shift $(abs(snapped / tones[2] - 1)))"
                commensurate = (p, q)
            end
        end
    end

    #use of jacobian in linearisation requires all system variable to be present in final model
    determine_jacobian && (tearing = false)

    tvar = Num(ModelingToolkit.get_iv(sys))
    eqs, states, _, _ = get_full_equations(sys)

    nonlinear_sys, X, variable_map, jac = harmonic_equation(eqs, Num.(states), tvar, ω, N;
        jac=determine_jacobian, intermod_order=intermod_order, commensurate=commensurate,
        oversample=oversample, drifting_states=drifting_states)
    
    sys_eqs, sys_vars = equations(nonlinear_sys), unknowns(nonlinear_sys)

    # `harmonic_equation` drops the DC coefficient of every state that enters only through
    # derivatives, and the DC balance of the equation governing that state. Record both here
    # so solution readout and the probe drive skip the same rows. The test runs against the
    # projected unknowns before any tearing, which could eliminate further variables.
    harmonic_states = Num.(states)
    gauge_states = Int[]
    gauge_equations = Int[]
    for (k, state) in enumerate(harmonic_states)
        dc_coeff = Symbolics.unwrap(variable_map[state].dc_coeff)
        any(var -> isequal(var, dc_coeff), sys_vars) && continue
        push!(gauge_states, k)
        governing = governing_equation(eqs, state, tvar)
        if isnothing(governing)
            error("harmonic balance: $state has an undetermined DC coefficient but does not " *
                  "appear in any governing equation; this circuit is degenerate and not supported.")
        end
        push!(gauge_equations, governing)
    end
    dc_gauge = DCGauge(gauge_states, gauge_equations)

    # `harmonic_equation` removes one redundant DC balance for every gauge-free DC
    # coefficient (a state that only appears differentiated), so the projected system is
    # square. A mismatch means a degeneracy the projection does not know how to reduce; fail
    # loudly rather than dropping an arbitrary equation, which can remove a real balance and
    # leave an identically zero row behind.
    length(sys_eqs) == length(sys_vars) ||
        error("harmonic balance produced $(length(sys_eqs)) equations for $(length(sys_vars)) unknowns. " *
              "The projected system should be square after removing the DC gauge freedom; " *
              "this circuit has a degeneracy that is not supported.")

    autonomous_frequency = nothing
    if autonomous
        @variables ω₀
        autonomous_frequency = ω₀
        sys_eqs = Symbolics.substitute(sys_eqs, Dict(ω[1]=>ω₀))
        !isnothing(jac) && (jac = map(J -> Symbolics.substitute(J, Dict(ω[1]=>ω₀)), jac))
        var = variable_map[states[1]].cos_coeffs[1]
        push!(sys_eqs, 0 ~ var)
        push!(sys_vars, Symbolics.unwrap(ω₀))
    end
        
    built_equations = tearing ? sys_eqs : [0 ~ eq.lhs - eq.rhs for eq in sys_eqs]
    @named nonlinear_sys = NonlinearSystem(built_equations, sys_vars, parameters(sys))
    complete_sys = tearing ? mtkcompile(nonlinear_sys) : complete(nonlinear_sys)

    return HarmonicSystem(complete_sys, sys, ω, N, X, variable_map, jac, autonomous_frequency,
                          dc_gauge)
end
