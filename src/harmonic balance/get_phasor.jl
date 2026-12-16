
function substitute_to_fixpoint(expr, subs; max_iters = 20, transform = identity)
    for _ in 1:max_iters
        next = transform(Symbolics.substitute(expr, subs))
        isequal(next, expr) && break
        expr = next
    end
    return expr
end


"""
    get_solution(h_prob::HarmonicProblem, expression, order=1; time_domain_solution=false)

Reads one Fourier component of a solved harmonic balance sweep.

`expression` is any symbolic quantity in the model, not only a state. If it is an observed
variable the ansatz is substituted back through the observed equations to reconstruct it.

`order` names the Fourier slot. A tuple `(m, n)` is the coefficient of the `(m*ω1 + n*ω2)*t`
term. A bare integer `k` is shorthand for `(k, 0)`, so `1` is the drive frequency and `0` is
DC. For two tone problems `(1, -1)` is the mixing product at `ω1 - ω2`.

Set `time_domain_solution = true` to get the full reconstructed expression instead of one
component.

Returns the complex phasor for that slot at every sweep point, in normalised units. Multiply
currents by `I₀` and voltages by `R₀*I₀` to return to SI.

!!! warning
    This only works when the `HarmonicProblem` was built with a `parameter_sweep`. Without
    one it prints `Non sweep output` and returns an uninitialised array rather than raising,
    so the values will be whatever was in memory.

# Example

I1 = get_solution(prob, P1.i, 1) .* I₀

"""
function get_solution(h_prob::HarmonicProblem, expression::Num, order::Union{Int,Tuple{Int,Int}} = 1;
    time_domain_solution::Bool = false)
    expr_vars = Num.(get_variables(expression))
    if time_domain_solution
        order = nothing
    end
    if length(expr_vars) > 1
        sub_dict = Dict{Num,Num}()
        for var in expr_vars
            #TODO assert var is in parameters or observed or states
            if var_is_in(parameters(h_prob.harmonic_system.system), var)
                continue
            end
            harmonic_var = expression_for_var(h_prob.harmonic_system, var, order)
            sub_dict[var] = harmonic_var
        end
        harmonic_expr = substitute(expression, sub_dict)
    else
        harmonic_expr = expression_for_var(h_prob.harmonic_system, expression, order)
    end
    harmonic_expr = simplify(expand(harmonic_expr))
    sol = h_prob.result.solution
    output_arr = Array{ComplexF64}(undef, size(sol)[2:end]...)
    apply_harmonic_expression!(output_arr, h_prob, harmonic_expr)
    return output_arr
end


#  Harmonic expressions
"""
Retrieves the expression for target harmonic specified to some order by either pulling directly from
the state variables via h_sys.variable_map, or by using reconstruct_from_observed() if the the target variable 'var'
was removed via system tearing in MTK.structural_simplify().

Order is a tuple that specifies the fourier indicies of the harmonic ansatz in the format (ωp,ωs). i.e. (2,-1) will return 
the expression for the coefficient of the (2*ωp - ωs)*t term in the solution for var

If no order specified returns the full expression (i.e. all fourier components of expanded solution)
"""
function expression_for_var(h_sys::HarmonicSystem, var::Num, order::Union{Int,Tuple{Int,Int},Nothing})
    if typeof(order)==Int
        order = (order, 0)
    end
    _, states, _, _ = get_full_equations(h_sys.time_domain_system)
   
    if var_is_in(states, var)
        state_index = var_index(states, Symbolics.unwrap(var))
        expr = h_sys.harmonic_ansatz[state_index]
    else
        expr = reconstruct_from_observed(h_sys, var)
    end
    # A gauge-free state's DC coefficient is not an unknown: the gauge fixes it to zero.
    # Substitute it away so the state itself and any observed variable built from it can
    # still be read.
    gauge_zero = Dict{Num,Num}()
    for k in h_sys.dc_gauge.states
        gauge_zero[h_sys.variable_map[states[k]].dc_coeff] = Num(0)
    end
    isempty(gauge_zero) || (expr = substitute(expr, gauge_zero))
    if order !== nothing
        pump_index, signal_index = order
        ωp, ωs = h_sys.ω
        if nonlinear_in_coefficients(expr, fourier_coefficients(h_sys))
            # an observed variable such as a junction current contains sin(φ) of the ansatz;
            # its Fourier component has to be projected numerically, not read off as a
            # polynomial coefficient, which silently drops the nonlinear part
            if isequal(ωs, Num(0))
                return project_on_harmonic(expr, pump_index, ωp, h_sys.N)
            else
                @warn "get_solution: $var is nonlinear in the harmonic ansatz and the two tone " *
                      "projection is not implemented; the nonlinear part is dropped"
            end
        end
        I = Symbolics.coeff(expr, cos((pump_index * ωp + signal_index * ωs)*t))
        Q = Symbolics.coeff(expr, sin((pump_index * ωp + signal_index * ωs)*t))
        return quadrature_phasor(I, Q)
    else
        return Num.(expr)
    end
end

# Combine in-phase and quadrature coefficients into a phasor. `Symbolics.coeff` normally
# returns a symbolic coefficient, and `I + im*Q` is then a single complex valued `Num`, which
# `substitute` promotes to a `Complex{Num}` when it is used in an expression. A purely
# numeric coefficient (a DC or constant term) cannot be wrapped that way because
# `Num(::Complex)` is ambiguous, so build it from its parts instead.
function quadrature_phasor(I, Q)
    z = I + 1im*Q
    z isa Complex || return Num(z)
    r, s = real(z), imag(z)
    if r isa Num || s isa Num || r isa SymbolicUtils.BasicSymbolic || s isa SymbolicUtils.BasicSymbolic
        return Num(Symbolics.unwrap(r) + 1im*Symbolics.unwrap(s))
    end
    return complex(Num(r), Num(s))
end

# the symbols the harmonic ansatz is written in, i.e. the unknowns of the harmonic balance problem
function fourier_coefficients(h_sys::HarmonicSystem)
    coefficients = Set{Any}()
    for ansatz in h_sys.harmonic_ansatz, v in Symbolics.get_variables(ansatz)
        isequal(v, Symbolics.unwrap(t)) && continue
        any(ω -> isequal(v, Symbolics.unwrap(ω)), h_sys.ω) && continue
        push!(coefficients, Symbolics.unwrap(v))
    end
    return coefficients
end

# true if the expression is not a linear combination of the Fourier coefficients: a product of
# two of them, a coefficient in a denominator, or any function of them such as sin, cos or ^
function nonlinear_in_coefficients(expr, coefficients)
    ex = Symbolics.unwrap(expr)
    involves(e) = any(v -> any(c -> isequal(c, Symbolics.unwrap(v)), coefficients), Symbolics.get_variables(e))
    any(c -> isequal(c, ex), coefficients) && return false   # a coefficient on its own (an array element is a call)
    Symbolics.iscall(ex) || return false
    op, args = Symbolics.operation(ex), Symbolics.arguments(ex)
    if op === (+) || op === (-)
        return any(a -> nonlinear_in_coefficients(a, coefficients), args)
    elseif op === (*)
        return count(involves, args) > 1 || any(a -> nonlinear_in_coefficients(a, coefficients), args)
    elseif op === (/)
        return involves(args[2]) || nonlinear_in_coefficients(args[1], coefficients)
    else
        return involves(ex)
    end
end

# the (cos, sin) component at harmonic k of a single tone expression, by sampling one period on
# a grid and taking the discrete Fourier sum, which is how the harmonic balance residual itself is
# formed. The grid is finer than the ansatz so the harmonics of the nonlinearity do not alias.
function project_on_harmonic(expr, k::Int, ω::Num, N::Int)
    Nt = 4N + 1
    θ = 2π .* (0:Nt-1) ./ Nt
    samples = [Symbolics.substitute(expr, Dict(t => θn / ω)) for θn in θ]
    I = Symbolics.unwrap(sum(samples .* cos.(k .* θ)) * (k == 0 ? 1 : 2) / Nt)
    Q = Symbolics.unwrap(sum(samples .* sin.(k .* θ)) * 2 / Nt)
    return quadrature_phasor(I, Q)          # same form as the coefficient path above
end


function reconstruct_from_observed(h_sys::HarmonicSystem, observed_var::Num)
    hs = h_sys
    #TODO: Are the observed equations of the harmonic system (i.e. observed(hs.system)) necessary ?
    observed_map = Dict{Any, Any}(Symbolics.unwrap(eq.lhs) => Symbolics.unwrap(eq.rhs)
                                  for sys in (hs.time_domain_system, hs.system) for eq in observed(sys))
    var_symbol = Symbolics.unwrap(observed_var)
    target_rhs = get(observed_map, var_symbol, nothing)
    target_rhs === nothing && error("Variable $var not found in observed equations")

    flat_subs = Dict(k => v for (k, v) in observed_map if !(Symbolics.symtype(k) <: AbstractArray))
    expr = substitute_to_fixpoint(target_rhs, flat_subs; transform = Symbolics.expand_derivatives)
    (_, states, diffvars, diff2vars) = get_full_equations(hs.time_domain_system)
    ansatz_subs = Dict{Any, Any}()
    for (k, s) in enumerate(states)
        ansatz_subs[Symbolics.unwrap(s)] = Symbolics.unwrap(hs.harmonic_ansatz[k])
    end
    for (i, dv) in enumerate(diff2vars)
        k = var_index(states, Symbolics.unwrap(diffvars[i]))
        ansatz_subs[Symbolics.unwrap(dv)] = Symbolics.unwrap(Symbolics.expand_derivatives(D(hs.harmonic_ansatz[k]))) 
    end

    reconstructed_expr = Num(Symbolics.expand(Symbolics.substitute(expr, ansatz_subs)))
    return simplify(reconstructed_expr)
end


function apply_harmonic_expression!(output::AbstractArray, h_prob, expression::Complex{Num})
    system = h_prob.harmonic_system.system
    result = h_prob.result.solution
    sweep = h_prob.parameter_sweep
    sweep_params = h_prob.result.dependent_parameters
    if !isnothing(sweep)
        output_func = compile_expression(expression, system, h_prob.parameters, sweep_parameters = sweep_params)
        input_vec = similar(result, size(result, 1) + length(sweep))
        state_len = size(result, 1)

        @views for cart_index in CartesianIndices(axes(result)[2:end])

            input_vec[1:state_len] .= result[:, cart_index]

            for (idx, param_sweep) in enumerate(sweep)
                p_vals = last(param_sweep)
                # each swept parameter is indexed by ITS OWN axis of the grid. Indexing
                # every one of them with a single running counter happens to be right for a
                # one dimensional sweep and runs off the end of the second vector otherwise.
                input_vec[state_len + idx] = p_vals[cart_index[idx]]
            end

            output[cart_index] = output_func(input_vec)
        end
    else
        print("Non sweep output")
    end
end

function compile_expression(expr::Complex{Num}, system::ModelingToolkit.System, parameter_values::Dict{Num,Float64};
        sweep_parameters::Vector{Num} = [Num(nothing)],
        input_syms::AbstractVector = Symbolics.unwrap.(unknowns(system))
    )
    observed_subs = Dict(eq.lhs => eq.rhs for eq in observed(system)
                         if !(Symbolics.symtype(Symbolics.unwrap(eq.lhs)) <: AbstractArray))
    default_vals = ModelingToolkit.defaults(system)
    fixed_params = Dict{Num, Float64}()
    for p in parameters(system)
        var_is_in(sweep_parameters, Num(p)) && continue
        if haskey(parameter_values, Num(p))
            fixed_params[Num(p)] = Float64(parameter_values[Num(p)])
        else
            v = get(default_vals, p, nothing)
            v isa Number && (fixed_params[Num(p)] = Float64(v))
        end
    end
    inputs = vcat(input_syms, Symbolics.unwrap.(sweep_parameters)...)
    compiled_function = Symbolics.build_function(
        Symbolics.unwrap(Symbolics.substitute(substitute_to_fixpoint(expr, observed_subs), fixed_params)),
        inputs; expression = Val{false})
    return compiled_function
end
