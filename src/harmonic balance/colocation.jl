using Symbolics
using SymbolicUtils

function sample_collocation_grid!(residuals, Nt, res_expr, ω1, tvar)
    for n in 0:(Nt-1)
        phi_n = 2*pi*n/Nt
        res_at_coll = substitute(res_expr, Dict(tvar => phi_n / ω1))
        push!(residuals, res_at_coll ~ 0)
    end
end

# Two dimensional phase sampler for arbitrary tone ratios: the residual's trig has been
# retagged from (m·ω1+n·ω2)·t to the independent phases m·θ1+n·θ2, so every sample is
# a pure number while ω1, ω2 stay fully symbolic. Sample order (i outer, j inner) must
# match the 2D rotate_to_harmonic_frame column order.
function sample_collocation_grid_2D!(residuals, Nt1, Nt2, res_expr, θ1, θ2)
    for i in 0:(Nt1-1), j in 0:(Nt2-1)
        res_at = substitute(res_expr, Dict(θ1 => (2π*i)/Nt1, θ2 => (2π*j)/Nt2))
        push!(residuals, res_at ~ 0)
    end
end

function harmonic_solution(fourier_basis::FourierBasis, ω1::Num, ω2::Num, t::Num;
        drift::Int=0)
    indices = fourier_basis.fourier_indicies
    X = fourier_basis.dc_coeff + drift * ω1 * t
    cos_coeff, sin_coeff = fourier_basis.sin_coeffs, fourier_basis.cos_coeffs
    for n in 2:length(indices)
        pump_index, signal_index = indices[n]
        X += cos_coeff[n-1] * cos((pump_index * ω1 + signal_index * ω2)*t)
        X += sin_coeff[n-1] * sin((pump_index * ω1 + signal_index * ω2)*t)
    end
    return X
end

function harmonic_solution_symbolic_derrivative(fourier_basis::FourierBasis, ω1::Num, ω2::Num,
        tvar::Num; drift::Int=0)
    indices = fourier_basis.fourier_indicies
    N = length(indices)-1
    # must mirror harmonic_solution's quadrature convention (sin_coeffs on cos,
    # cos_coeffs on sin): the jacobian substitutes X and its derivatives into the same
    # equations, so both builders have to agree on which array carries which quadrature.
    cos_fourier, sin_fourier = fourier_basis.sin_coeffs, fourier_basis.cos_coeffs
    dcos_fourier, dsin_fourier = fourier_basis.d_sin_coeffs, fourier_basis.d_cos_coeffs
    d2cos_fourier, d2sin_fourier = fourier_basis.d2_sin_coeffs, fourier_basis.d2_cos_coeffs
    #TODO: Remove derrivative variable of DC term
    dc_of_t = (@variables dc(tvar))[1]
    d_dc_of_t = (@variables d_dc(t))[1]
    d2_dc_of_t = (@variables d2_dc(tvar))[1]
    cos_of_t = (@variables a(tvar)[1:N])[1]
    sin_of_t = (@variables b(tvar)[1:N])[1]
    d_cos_of_t = (@variables da(tvar)[1:N])[1]
    d_sin_of_t = (@variables db(tvar)[1:N])[1]
    d2_cos_of_t = (@variables d2a(tvar)[1:N])[1]
    d2_sin_of_t = (@variables d2b(tvar)[1:N])[1]
    lose_time_dependence = merge(
        Dict([dc_of_t => fourier_basis.dc_coeff, d_dc_of_t => fourier_basis.d_dc_coeff,
              d2_dc_of_t => fourier_basis.d2_dc_coeff]),
        Dict([var_t => sym for (var_t,sym) in zip(cos_of_t, cos_fourier)]),
        Dict([var_t => sym for (var_t,sym) in zip(sin_of_t, sin_fourier)]),
        Dict([var_t => sym for (var_t,sym) in zip(d_cos_of_t, dcos_fourier)]),
        Dict([var_t => sym for (var_t,sym) in zip(d_sin_of_t, dsin_fourier)]),
        Dict([var_t => sym for (var_t,sym) in zip(d2_cos_of_t, d2cos_fourier)]),
        Dict([var_t => sym for (var_t,sym) in zip(d2_sin_of_t, d2sin_fourier)])
    )
    #Retrieves symbolic expressions and collects all Num's for determiniation of jacobian
    X = dc_of_t # Start with the DC term A₁
    dX = d_dc_of_t + drift * ω1
    d2X = d2_dc_of_t
    for n in 1:N
        pump_index, signal_index = indices[n+1] # ignore DC index
        @assert (pump_index, signal_index) !== (0,0) "Attempting to create harmonic from DC index"
        x_harmonic = cos_of_t[n] * cos((pump_index * ω1 + signal_index * ω2)*tvar)
        x_harmonic += sin_of_t[n] * sin((pump_index * ω1 + signal_index * ω2)*tvar)
        X += x_harmonic
        #dXdt
        dX_harmonic = expand_derivatives(D(x_harmonic))
        dX_harmonic_of_t = substitute(dX_harmonic, 
            Dict([
                D(cos_of_t[n])=>d_cos_of_t[n], 
                D(sin_of_t[n])=>d_sin_of_t[n]
                ])
            )
        dX += dX_harmonic_of_t
        d2X_harmonic_of_t = substitute(expand_derivatives(D(dX_harmonic_of_t)),
            Dict([
                D(cos_of_t[n])=>d_cos_of_t[n],
                D(sin_of_t[n])=>d_sin_of_t[n],
                D(d_cos_of_t[n])=>d2_cos_of_t[n],
                D(d_sin_of_t[n])=>d2_sin_of_t[n]
                ])
            )
        d2X += d2X_harmonic_of_t
    end
    @assert has_derivative(d2X)==false "Differential operator D(t) cannot be in $d2X -> replace with Symbolics variable e.g. 'dA[1]'"
    dX = substitute(dX, lose_time_dependence)
    d2X = substitute(d2X, lose_time_dependence)
    return dX, d2X
end

function harmonic_equation(eqs::Vector{Equation}, states::Vector{Num}, tvar::Num, ω::Union{Tuple{Num,Num}}, N::Int;
        jac=false, intermod_order = 0, commensurate = nothing, oversample::Int = 1,
        drifting_states::Dict{Num,Int}=Dict{Num,Int}())
    M = length(states)
    @assert (M == length(eqs)) "System does not have the same number of equations as state variables"
    @assert length(ω) <= 2 "maximum of two tones supported"

    ω1, ω2 = ω
    for state in keys(drifting_states)
        any(s -> isequal(s, state), states) ||
            throw(ArgumentError("drifting state $state is not a state in this system"))
    end
    # isequal, not ==: Num == Num is symbolic when ω2 is a real frequency symbol
    single_tone = isequal(ω2, Num(0))

    basis_map = construct_fourier_basis(N, states, intermod_order = intermod_order, single_tone = single_tone)
    N_terms = length(basis_map[states[1]].fourier_indicies)

    if !single_tone
        indices_ac = basis_map[states[1]].fourier_indicies[2:end]
        if commensurate !== nothing
            # 1D commensurate grid: ω1 = p·ω0, ω2 = q·ω0, every slot an integer harmonic
            p, q = commensurate
            n_ints = [m * p + n * q for (m, n) in indices_ac]

            # oversample raises the scan floor so out-of-basis mixing products (which the
            # selector does NOT track — it only keeps the basis slots collision-free
            # among themselves) tend to fold onto empty rows instead of occupied slots
            Nt_floor = oversample * (2 * N_terms - 1)
            Nt_two_tone = 0
            for cand in Nt_floor:max(2 * maximum(abs.(n_ints)) + 1, Nt_floor + 2 * N_terms)
                folded = [mod.(n_ints, cand); mod.(.-n_ints, cand)]  # where each slot's ± harmonics land
                if !any(iszero, folded) && allunique(folded)
                    Nt_two_tone = cand
                    break
                end
            end
            @assert Nt_two_tone > 0 "mixing products collide at every grid size — change (p, q) or the truncation"
        else
            # Two dimensional phase grid: any tone ratio, ω1/ω2 stay symbolic. The two
            # phases are sampled independently at their per-axis Nyquist sizes, and the
            # slot trig is retagged from (m·ω1+n·ω2)·t to m·θ1+n·θ2 before sampling —
            # the tones never meet a trig argument, so no rational ratio is needed.
            # oversample > 1 pushes the nonlinearity's out-of-basis mixing products onto
            # empty grid rows instead of aliasing them onto basis slots (measured: the
            # minimal grid shifts the intermod-0 JPA peak by 3.5 dB via (3,0) folding
            # onto (2,0)'s conjugate)
            Nt1 = 2 * oversample * maximum(abs(m) for (m, n) in indices_ac) + 1
            Nt2 = 2 * oversample * maximum(abs(n) for (m, n) in indices_ac) + 1
            θ1 = Symbolics.variable(:θ_torus_1)
            θ2 = Symbolics.variable(:θ_torus_2)
            retag = Dict{Num, Num}()
            for (m, n) in indices_ac
                arg = (m * ω1 + n * ω2) * tvar
                retag[cos(arg)] = cos(m*θ1 + n*θ2)
                retag[sin(arg)] = sin(m*θ1 + n*θ2)
            end
        end
    end
    X = Num[]
    residuals = Equation[]
    harmonic_eqs = eqs

    vars = Num[]   # every Fourier coefficient, state by state: dc, then cos and sin per harmonic
    if jac
        d_residuals = Equation[]
        dvars = Num[]
        d2vars = Num[]
        jac_subs = Dict{Num, Num}()
    end
    
    for k in 1:M
        cur_state = states[k]
        cur_fourier_basis = basis_map[cur_state]

        #ansatz
        drift = get(drifting_states, cur_state, 0)
        harmonic_state = harmonic_solution(cur_fourier_basis, ω1, ω2, tvar; drift)
        push!(X, harmonic_state)

        push!(vars, cur_fourier_basis.dc_coeff)
        for n in 1:N_terms-1
            push!(vars, cur_fourier_basis.cos_coeffs[n], cur_fourier_basis.sin_coeffs[n])
        end

        #derivatives
        if jac
            dX, d2X = harmonic_solution_symbolic_derrivative(cur_fourier_basis, ω1, ω2, tvar;
                drift)
            jac_subs[Differential(tvar)(Differential(tvar)(states[k]))] = d2X
            jac_subs[Differential(tvar)(states[k])]                     = dX
            jac_subs[states[k]]                                         = harmonic_state
            push!(dvars, cur_fourier_basis.d_dc_coeff)
            push!(d2vars, cur_fourier_basis.d2_dc_coeff)
            for n in 1:N_terms-1
                push!(dvars, cur_fourier_basis.d_cos_coeffs[n], cur_fourier_basis.d_sin_coeffs[n])
                push!(d2vars, cur_fourier_basis.d2_cos_coeffs[n], cur_fourier_basis.d2_sin_coeffs[n])
            end
        end
        dXdt, d2Xdt2 = get_derivatives(harmonic_state, tvar)
        harmonic_eqs = substitute(harmonic_eqs, Dict(Differential(tvar)(Differential(tvar)(cur_state))=>d2Xdt2))
        harmonic_eqs = substitute(harmonic_eqs, Dict(Differential(tvar)(cur_state)=>dXdt))
        harmonic_eqs = substitute(harmonic_eqs, Dict(cur_state=>harmonic_state))
    end
    if jac
        d_harmonic_eqs = substitute(eqs, jac_subs)
    end
    # 1D grids (single-tone / commensurate): sample over one period, ω2 pinned rational.
    # 2D grid: retag the slot trig to θ1/θ2 and sample the phase lattice.
    torus = !single_tone && commensurate === nothing
    Nt = single_tone ? 2*N_terms-1 : (torus ? Nt1*Nt2 : Nt_two_tone)
    ω_grid = (single_tone || torus) ? ω1 : (1 // p) * ω1
    tone_pin = single_tone ? Dict{Num,Num}() : (torus ? retag : Dict(ω2 => (q // p) * ω1))
    for k in 1:M
        res_expr = harmonic_eqs[k].lhs - harmonic_eqs[k].rhs
        res_expr = single_tone ? Symbolics.simplify(res_expr) : substitute(res_expr, tone_pin)
        torus ? sample_collocation_grid_2D!(residuals, Nt1, Nt2, res_expr, θ1, θ2) :
                sample_collocation_grid!(residuals, Nt, res_expr, ω_grid, tvar)
        if jac
            d_res_expr = d_harmonic_eqs[k].lhs - d_harmonic_eqs[k].rhs
            d_res_expr = single_tone ? Symbolics.simplify(d_res_expr) : substitute(d_res_expr, tone_pin)
            torus ? sample_collocation_grid_2D!(d_residuals, Nt1, Nt2, d_res_expr, θ1, θ2) :
                    sample_collocation_grid!(d_residuals, Nt, d_res_expr, ω_grid, tvar)
        end
    end
    projected = single_tone ? rotate_to_harmonic_frame(M, N, Nt, residuals) :
                torus ? rotate_to_harmonic_frame(M, indices_ac, Nt1, Nt2, residuals) :
                        rotate_to_harmonic_frame(M, n_ints, Nt, residuals)

    # Two DC degeneracies go, and they belong to different things. A DC row that is an
    # identity (the DC balance of a series capacitor, whose current has no DC part by
    # construction) is removed. A DC coefficient that appears in no equation (a phase that
    # enters only through its derivatives, so a gauge) has its column removed. Rows belong to
    # equations and columns to states, and the equations are not in state order, so the two are
    # found separately: pairing them by position dropped the junction's DC balance in the JPA
    # and left its DC phase free. The row test is numeric because derivative terms in a DC row
    # cancel only once the samples are summed: the row's gradient in the coefficients at a
    # generic point is compared with that of the next row of its block.
    block_rows = 2 * N_terms - 1
    dc_rows = [(k - 1) * block_rows + 1 for k in 1:M]
    gradients = Symbolics.jacobian(projected[vcat(dc_rows, dc_rows .+ 1)], vars)
    point = Dict(v => 0.37 + 0.53 * i for (i, v) in enumerate(Symbolics.get_variables(sum(gradients))))
    gradient_size = norm.(eachrow(Float64.(Symbolics.value.(substitute(gradients, point)))))
    drop_rows = [dc_rows[k] for k in 1:M if gradient_size[k] <= 1e-9 * gradient_size[M + k]]
    in_equations = Symbolics.get_variables(sum(projected))
    drop_cols = [dc_rows[k] for k in 1:M if !var_is_in(in_equations, Symbolics.unwrap(basis_map[states[k]].dc_coeff))]
    length(drop_rows) == length(drop_cols) ||
        @warn "harmonic balance: $(length(drop_rows)) DC rows are identities but $(length(drop_cols)) DC coefficients are gauges, so the system is not square"
    keep_rows = setdiff(eachindex(projected), drop_rows)
    @named sys = NonlinearSystem([expr ~ 0 for expr in projected[keep_rows]])
    if jac
        rotated_system = single_tone ? rotate_to_harmonic_frame(M, N, Nt, d_residuals) :
                         torus       ? rotate_to_harmonic_frame(M, indices_ac, Nt1, Nt2, d_residuals) :
                                       rotate_to_harmonic_frame(M, n_ints, Nt, d_residuals)
        rotated_system = rotated_system[keep_rows]
        J0, J1, J2 = build_jacobians(rotated_system, vars, dvars, d2vars)
        keep_cols = trues(length(vars))
        keep_cols[drop_cols] .= false
        J0, J1, J2 = J0[:, keep_cols], J1[:, keep_cols], J2[:, keep_cols]
        return sys, X, basis_map, (J0, J1, J2), keep_rows
    else
        return sys, X, basis_map, nothing, keep_rows
    end
end
