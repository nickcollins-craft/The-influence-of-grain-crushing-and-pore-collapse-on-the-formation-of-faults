using Plots
using LaTeXStrings
using NLopt
include("dilation_material_parameters.jl")


# Kronecker delta function
function KroneckerDelta(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Macaulay bracket function
function Mac(x)
    if x < 0
        return 0.0
    else
        return x
    end
end


# Heaviside step function
function Heaviside(x)::Float64
    if x < 0.0
        return 0.0
    else
        return 1.0
    end
end

# Write the unmodified stiffness tensor
Celastic_linear_part = zeros(Float64, (ndim, ndim, ndim, ndim))
Delastic_linear_part = zeros(Float64, (ndim, ndim, ndim, ndim))
for l in 1:ndim
    for k in 1:ndim
        for j in 1:ndim
            for i in 1:ndim
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G_bar + Gc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G_bar - Gc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_linear_part[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end
# Re-arrange to a matrix form
C_matrix = reshape(Celastic_linear_part, (ndim^2, ndim^2))
D_matrix = reshape(Delastic_linear_part, (ndim^2, ndim^2))


# Cosserat length function
function l_e(B)::Float64
    l_e_val = dmax*sqrt(1 - θ_κ*B)
    return l_e_val
end


# Volumetric strain function
function ε_v_e(γ_e)::Float64
    ε_v = γ_e[1] + γ_e[5] + γ_e[9]
    return ε_v
end


# Deviatoric strain function
function e_e(γ_e)
    e_val = γ_e
    e_val[1] = e_val[1] - (1/3)*ε_v_e(γ_e)
    e_val[5] = e_val[5] - (1/3)*ε_v_e(γ_e)
    e_val[9] = e_val[9] - (1/3)*ε_v_e(γ_e)
    return e_val
end


# Stress function
function τ(B, φ, γ_e)
    τ_val = ((1 - φ)^3)*(1 - θ_γ*B)*(ε_v_e(γ_e)*C_matrix*γ_e + ((2*ν_g)^(1/φ))*(ε_v_e(γ_e)^2)*C_matrix*γ_e)
    return τ_val
end


# Mean stress function
function p(B, φ, γ_e)::Float64
    τ_val = τ(B, φ, γ_e)
    p_val = (1/3)*(τ_val[1] + τ_val[5] + τ_val[9])
    return p_val
end


# Deviatoric stress function
function s(B, φ, γ_e)
    s_val = τ(B, φ, γ_e)
    s_val[1] = s_val[1] - p(B, φ, γ_e)
    s_val[5] = s_val[5] - p(B, φ, γ_e)
    s_val[9] = s_val[9] - p(B, φ, γ_e)
    return s_val
end


# Couple-stress function
function μ(B, κ_e)
    μ_val = (1 - θ_κ*B)*(dmax^2)*D_matrix*κ_e
    return μ_val
end


# Mean couple-stress function
function p_μ(B, κ_e)
    μ_val = μ(B, κ_e)
    p_μ_val = (1/3)*(μ_val[1] + μ_val[5] + μ_val[9])
    return p_μ_val
end


# Deviatoric couple-stress function
function m(B, κ_e)
    m_val = μ(B, γ_e)
    m_val[1] = m_val[1] - p_μ(B, κ_e)
    m_val[5] = m_val[5] - p_μ(B, κ_e)
    m_val[9] = m_val[9] - p_μ(B, κ_e)
    return m_val
end


# σ function that combines τ and μ, written in terms of generic kinematic variables
function σ(B, φ, ε_e)
    γ_e = ε_e[1:9]
    κ_e = ε_e[10:18]
    τ_val = τ(B, φ, γ_e)
    μ_val = μ(B, κ_e)
    σ_val = vcat(τ_val, μ_val)
    return σ_val
end


# Deviatoric stress invariant
function q(B, φ, γ_e, κ_e)::Float64
    s_val = reshape(s(B, φ, γ_e), (3, 3))
    m_val = reshape(m(B, κ_e), (3, 3))
    q_sum = 0
    for j in 1:3
        for i in 1:3
             q_sum = q_sum + h1*s_val[i, j]*s_val[i, j] + h2*s_val[i, j]*s_val[j, i] + (1/l_e(B)^2)*(h3*m_val[i, j]*m_val[i, j] + h4*m_val[i, j]*m_val[j, i])
         end
     end
    q_val = sqrt(q_sum)
    return q_val
end


# Breakage energy
function EB(φ, γ_e, κ_e)::Float64
    first_product = θ_γ*ε_v_e(γ_e)*C_matrix*γ_e
    second_product = (θ_κ/2)*(dmax^2)*D_matrix*κ_e
    EB_val = ((1 - φ)^3)*(1/3)*transpose(first_product)*γ_e + transpose(second_product)*κ_e
    return EB_val[1]
end


# Porosity energy
function Eφ(B, φ, γ_e)::Float64
    first_product = ε_v_e(γ_e)*C_matrix*γ_e
    second_product = transpose(first_product)*γ_e
    Eφ_val = -((p(B, φ, γ_e)/(1 - φ)) - 3*((1 - φ)^2)*((1/3)*(1 - θ_γ*B)*second_product[1]))
    return Eφ_val[1]
end


# Minimum porosity
function φmin(B)::Float64
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    elseif B == NaN
        B_use = 0.0
    else
        B_use = B
    end
    φ_min = α_l*((1 - B_use)^l_index)*exp(-l_index*B_use)
    return φ_min
end


# Maximum porosity
function φmax(B)::Float64
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    elseif B == NaN
        B_use = 0.0
    else
        B_use = B
    end
    φ_max = α_u*((1 - B_use)^u_index)*exp(-u_index*B_use)
    return φ_max
end


# Relative porosity
function χ(B, φ)::Float64
    χ_val = (φmax(B) - φ)/(φmax(B) - φmin(B))
    return χ_val
end


# "F" function
function F(B, φ, γ_e, κ_e)::Float64
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    F_val = sqrt(EB_use/Ec)*(1 - B) - ζ*χ(B, φ)
    return F_val
end


# Coupling angle function
function ω(B, φ, γ_e, κ_e)::Float64
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, γ_e, κ_e)))
    return ω_val
end


# Yield surface
function y(B, φ, γ_e, κ_e)::Float64
    y_val = (F(B, φ, γ_e, κ_e))^2 + (q(B, φ, γ_e, κ_e)/(M*p(B, φ, γ_e)))^2 - 1
    return y_val
end


# Elastic rate for φ_dot
function φ_e_dot_prefactor(B, φ)
    #φ_e_dot_prefac = -(1 - χ(B, φ))*(1 - φ)
    φ_e_dot_prefac = -((2*ν_g)^(1/φ))*(1 - φ)
    return φ_e_dot_prefac
end


# Write the flow rules without the plastic multiplier
function dyΦdEB(B, φ, γ_e, κ_e)
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    if ω(B, φ, γ_e, κ_e) == Inf
        cos_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == -Inf
        cos_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == NaN
        cos_omega_use = 0.0
    else
        cos_omega_use = cos(ω(B, φ, γ_e, κ_e))
    end
    B_flow_val = (Mac(F(B, φ, γ_e, κ_e))*(2*((1 - B))*cos_omega_use^2)/sqrt(EB_use*Ec))
    return B_flow_val
end


function dyΦdEφ(B, φ, γ_e, κ_e)
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    if ω(B, φ, γ_e, κ_e) == Inf
        sin_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == -Inf
        sin_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == NaN
        sin_omega_use = 0.0
    else
        sin_omega_use = sin(ω(B, φ, γ_e, κ_e))
    end
    φ_flow_val = (F(B, φ, γ_e, κ_e)*(EB(φ, γ_e, κ_e)/Eφ(B, φ, γ_e))*(2*((1 - B))*sin_omega_use^2)/sqrt(EB_use*Ec))
    return φ_flow_val
end


function dyΦdτ(B, φ, γ_e, κ_e)
    s_val = reshape(s(B, φ, γ_e), (3, 3))
    γ_p_flow_val = reshape((2/((M*p(B, φ, γ_e))^2))*(h1*s_val + h2*transpose(s_val)), 9)
    vol_part = -dyΦdEφ(B, φ, γ_e, κ_e)/(1 - φ)
    γ_p_flow_val[1] = γ_p_flow_val[1] + (1/3)*vol_part
    γ_p_flow_val[5] = γ_p_flow_val[5] + (1/3)*vol_part
    γ_p_flow_val[9] = γ_p_flow_val[9] + (1/3)*vol_part
    return γ_p_flow_val
end


function dyΦdμ(B, φ, γ_e, κ_e)
    m_val = reshape(m(B, κ_e), (3, 3))
    κ_p_flow_val = reshape((2/((l_e(B)*M*p(B, φ, γ_e))^2))*(h3*m_val + h4*transpose(m_val)), 9)
    return κ_p_flow_val
end


# Group them together as flow rates
function flow_rates(state_vec)
    B = state_vec[1]
    φ = state_vec[2]
    γ_e = state_vec[3:11]
    κ_e = state_vec[12:20]
    # Negatives for the B and φ, because they evolve positively with λ (whereas γ_e will reduce in a given time step)
    flow_set = vcat(-dyΦdEB(B, φ, γ_e, κ_e), -dyΦdEφ(B, φ, γ_e, κ_e), dyΦdτ(B, φ, γ_e, κ_e), dyΦdμ(B, φ, γ_e, κ_e))
    return flow_set
end


# Group them together as flow rates
function h_squared_flow_rates(state_vec)
    B = state_vec[1]
    φ = state_vec[2]
    γ_e = state_vec[3:11]
    κ_e = state_vec[12:20]
    # Negatives for the B and φ, because they evolve positively with λ (whereas γ_e will reduce in a given time step)
    flow_set = vcat([-((1 + y(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)], -((1 + y(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e), ((1 + y(B, φ, γ_e, κ_e))^ξ)*dyΦdτ(B, φ, γ_e, κ_e), ((1 + y(B, φ, γ_e, κ_e))^ξ)*dyΦdμ(B, φ, γ_e, κ_e))
    return flow_set
end


function Φ_rate(λ, args_vec)
    current_state = args_vec[1]
    B_current = current_state[1]
    φ_current = current_state[2]
    γ_e_current = current_state[3:11]
    κ_e_current = current_state[12:20]
    ε_e_current = current_state[3:20]
    ε_e_trial = args_vec[2]
    stress_control_vector = args_vec[3]
    inferred_strain_rate = (ε_e_trial - ε_e_current)/h_step
    γ_e_guess = γ_e_current + h_step*(inferred_strain_rate[1:9] - λ[1]*dyΦdτ(B_current, φ_current, γ_e_current, κ_e_current))
    κ_e_guess = κ_e_current + h_step*(inferred_strain_rate[10:18] - λ[1]*dyΦdμ(B_current, φ_current, γ_e_current, κ_e_current))
    B_guess = B_current + h_step*λ[1]*dyΦdEB(B_current, φ_current, γ_e_guess, κ_e_guess)
    φ_guess = φ_current + φ_e_dot_prefactor(B_guess, φ_current)*(ε_v_e(γ_e_guess) - ε_v_e(γ_e_current)) + h_step*λ[1]*dyΦdEφ(B_guess, φ_current, γ_e_guess, κ_e_guess)
    Φ = EB(φ_guess, γ_e_guess, κ_e_guess)*λ[1]*dyΦdEB(B_guess, φ_guess, γ_e_guess, κ_e_guess) + Eφ(B_guess, φ_guess, γ_e_guess)*λ[1]*dyΦdEφ(B_guess, φ_guess, γ_e_guess, κ_e_guess) + transpose(s(B_guess, φ_guess, γ_e_guess))*λ[1]*e_e(dyΦdτ(B_guess, φ_guess, γ_e_guess, κ_e_guess)) + transpose(μ(B_guess, κ_e_guess))*λ[1]*dyΦdμ(B_guess, φ_guess, γ_e_guess, κ_e_guess)
    # Check that we don't use more plastic strain than is available in the increment, but only for the entries we are active on
    abs_strain_entries = broadcast(abs, inferred_strain_rate)[:, 1]
    active_entries = falses(18)
    for entry_index in 1:18
        if stress_control_vector[entry_index]
            continue
        elseif abs_strain_entries[entry_index] > 0.0
            active_entries[entry_index] = true
        end
    end
    if any(λ[1]*dyΦdτ(B_current, φ_current, γ_e_current, κ_e_current)[active_entries] > inferred_strain_rate[active_entries])
        Φ = -100.0
    end
    # Return negative, because we only have *minimisation* methods
    neg_Φ = -1*Φ
    return neg_Φ
end


function λ_maximiser(current_state, trial_state, stress_control_vector)
    λ_guess = 1.0
    args_vec = [current_state, trial_state[3:20], stress_control_vector]
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, 1)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (x, grad) -> Φ_rate(x, args_vec)
    opt.lower_bounds = [0.0]
    opt.upper_bounds = [Inf]
    opt.ftol_abs = 1e-11
    # Optimise and get the result
    (minf, minx, ret) = optimize(opt, [λ_guess])
    λ_max = minx[1]
    return λ_max
end


function reduced_stress_rate_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we
    # assume a fully-elastic step
    ε_new = args[1]
    ε_current = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    φ_current = args[5]
    B = args[6]
    φ_new = state_new_u[1]
    ε_new[stress_control_vector] = @view state_new_u[2:end]
    # Calculate the stress residual
    residual_full = ((σ(B, φ_new, ε_new) - σ(B, φ_current, ε_current))/h_step) - σ_dot
    residual_strains = residual_full[stress_control_vector]
    porosity_args = [ε_current, ε_new, φ_current, B]
    residual_squared = (elastic_porosity_rate_function(φ_new, porosity_args)[1])^2
    for i in 1:length(residual_strains)
        residual_squared = residual_squared + residual_strains[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function elastic_porosity_rate_function(φ_new, args)
    ε_old = args[1]
    ε_new = args[2]
    φ_old = args[3]
    B = args[4]
    # Volumetric increment automatically takes the part of ε that is γ
    ε_v_e_inc = ε_v_e(ε_new) - ε_v_e(ε_old)
    φ_residual = φ_new[1] - φ_old - φ_e_dot_prefactor(B, φ_new[1])*ε_v_e_inc
    residual = [sqrt(φ_residual^2)]
    return residual
end


function elastic_predictor(B, φ, ε_e, ε_t_dot, σ_dot, stress_control_vector)
    # Allocate all strain elastically
    ε_e_new = ε_e + h_step*ε_t_dot
    # Make a guess of φ, where ε_v inc automatically takes γ_vol parts from ε_vec
    ε_v_e_inc = ε_v_e(ε_e_new) - ε_v_e(ε_e)
    φ_e_inc = φ_e_dot_prefactor(B, φ)*ε_v_e_inc
    φ_guess = φ + φ_e_inc
    # Check if stress-controlled entries
    if sum(stress_control_vector) >= 1
        # Specify the variable to be modified (dofs subject to stress control + φ)
        state_guess = vcat([φ_guess], ε_e_new[stress_control_vector])
        # Assemble the vector of arguments that the stress rate function requries
        args_vec = [ε_e_new, ε_e, σ_dot, stress_control_vector, φ, B]
        # Solve the function such that the ε_e of the dofs under stress rate control respect that stress rate
        # Declare the optimisation object, the algorithm and tolerance
        opt = Opt(:LN_NELDERMEAD, 1 + sum(stress_control_vector))
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLOpt syntax)
        opt.min_objective = (x, grad) -> reduced_stress_rate_function(x, args_vec)
        opt.ftol_abs = 1e-11
        # Optimise and get the result
        (minf, state_nl, ret) = optimize(opt, state_guess)
        φ_new = state_nl[1]
        ε_e_new[stress_control_vector] = @view state_nl[2:end]
        ε_e = ε_e_new
    else
        # Get the φ_e_increment, B and φ taken explicitly for the guess, ε_e_dot implictly
        φ_args_vec = [ε_e, ε_e_new, φ, B]
        # Implictly solve the porosity residual
        # Declare the optimisation object, the algorithm and tolerance
        opt = Opt(:LN_NELDERMEAD, 1)
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
        opt.min_objective = (x, grad) -> elastic_porosity_rate_function(x, φ_args_vec)
        opt.ftol_abs = 1e-11
        # Optimise and get the result
        (minf, state_nl, ret) = optimize(opt, [φ_guess])
        φ_new = state_nl[1]
        ε_e = ε_e_new
    end
    results = vcat([B], [φ_new], ε_e)
    return results
end


function scalar_residual_predictor_corrector(guess_state, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    # Update residual vector, of state variables, noting that we include in the
    # guess state λ, which we multiply by the time-step to get the increment
    resi_vec = -guess_state[1:20] + trial_state - (guess_state[21]*h_step)*flow_rates(guess_state)
    # Now calculate and insert the elastic porosity rate into the appropriate residual entry
    ε_v_e_inc = ((guess_state[3] + guess_state[7] + guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    resi_vec[2] = resi_vec[2] + φ_e_inc # Plus to give it the same effective sign as the porosity flow rate (we included a negative in the flow rate function)
    # Append the yield surface to the residual vector
    resi_vec = vcat(resi_vec, 10*y(guess_state[1], guess_state[2], guess_state[3:11], guess_state[12:20]))
    # Add this term in because somehow the stress control is lengthening???
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Append falses to the front and back of the stress control vector, so that we can access the right entries of the guess vector
        resi_control_vector = vcat([false, false], stress_control_vector, [false])
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    # Add a stupid check section
    #if guess_state[21] > 0.0
    #    if guess_state[1] == 0.0
    #        resi_vec[1] = 100.0
    #    end
    #end
    # Calculate the scalar sum of the residual vector
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    #println("resi_vec = ", resi_vec)
    #println("guess_state = ", guess_state)
    #readline()
    return residual
end


function sub_problem_residual(guess_state, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    sub_problem_vector = args_vec[5]
    # Update residual vector, of state variables, noting that we include in the
    # guess state λ, which we multiply by the time-step to get the increment
    resi_vec = -guess_state[1:end - 1] + trial_state - (guess_state[end]*h_step)*flow_rates(guess_state)[sub_problem_vector]
    # Calculate a full guess state from the reduced guess_state and the trial state
    # (so that we're the right size and order for our volumetric strains regardless of which entries are active)
    full_guess_state = trial_state
    full_guess_state[sub_problem_vector] = guess_state
    # Now calculate and insert the elastic porosity rate into the appropriate residual entry
    ε_v_e_inc = ((full_guess_state[3] + full_guess_state[7] + full_guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    resi_vec[2] = resi_vec[2] + φ_e_inc # Plus to give it the same effective sign as the porosity flow rate (we included a negative in the flow rate function)
    # Append the yield surface to the residual vector
    resi_vec = vcat(resi_vec, 10*y(guess_state[1], guess_state[2], full_guess_state[3:11], full_guess_state[12:20]))
    # Add this term in because somehow the stress control is lengthening???
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], full_guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Append falses to the front and back of the stress control vector, so that we can access the right entries of the guess vector
        resi_control_vector = vcat([false, false], stress_control_vector, [false])
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    # Add a stupid check section
    #if guess_state[21] > 0.0
    #    if guess_state[1] == 0.0
    #        resi_vec[1] = 100.0
    #    end
    #end
    # Calculate the scalar sum of the residual vector
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    #println("resi_vec = ", resi_vec)
    #println("guess_state = ", guess_state)
    #readline()
    return residual
end


function scalar_plastic_corrector(trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_val)
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector]
    B = current_state[1]
    ε_e = current_state[3:20]
    # Create the bounds on the guess vector. We include B_dot_val in the lower B bound to give slightly more room if it's dense
    left_bound = [B, φmin(B + h_step*B_dot_val), ε_e[1], ε_e[2], ε_e[3], ε_e[4], ε_e[5], ε_e[6], ε_e[7], ε_e[8], ε_e[9], ε_e[10], ε_e[11], ε_e[12], ε_e[13], ε_e[14], ε_e[15], ε_e[16], ε_e[17], ε_e[18], 0.0]
    right_bound = [1.0, φmax(B), ε_e[1] + h_step*ε_t_dot[1], ε_e[2] + h_step*ε_t_dot[2], ε_e[3] + h_step*ε_t_dot[3], ε_e[4] + h_step*ε_t_dot[4], ε_e[5] + h_step*ε_t_dot[5], ε_e[6] + h_step*ε_t_dot[6], ε_e[7] + h_step*ε_t_dot[7], ε_e[8] + h_step*ε_t_dot[8], ε_e[9] + h_step*ε_t_dot[9], ε_e[10] + h_step*ε_t_dot[10], ε_e[11] + h_step*ε_t_dot[11], ε_e[12] + h_step*ε_t_dot[12], ε_e[13] + h_step*ε_t_dot[13], ε_e[14] + h_step*ε_t_dot[14], ε_e[15] + h_step*ε_t_dot[15], ε_e[16] + h_step*ε_t_dot[16], ε_e[17] + h_step*ε_t_dot[17], ε_e[18] + h_step*ε_t_dot[18], Inf]
    # Loop through and check that the left bound is less than the right bound, and swap if this is the case
    for bound_index in 1:length(left_bound)
        if left_bound[bound_index] > right_bound[bound_index]
            swap_val = left_bound[bound_index]
            left_bound[bound_index] = right_bound[bound_index]
            right_bound[bound_index] = swap_val
        end
        # Put Infs for the stress controlled entries
        if  3 <= bound_index <= 20
            if stress_control_vector[bound_index - 2]
                left_bound[bound_index] = -Inf
                right_bound[bound_index] = Inf
            end
        end
        if guess_state[bound_index] < left_bound[bound_index]
            println("guess below bound at bound ", bound_index)
            guess_state[bound_index] = left_bound[bound_index]
        elseif guess_state[bound_index] > right_bound[bound_index]
            println("guess above bound at bound ", bound_index)
            guess_state[bound_index] = right_bound[bound_index]
        end
    end
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, 21)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (x, grad) -> scalar_residual_predictor_corrector(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-13
    # Optimise and get the result
    (minf, corrected_state, ret) = optimize(opt, guess_state)
    #println("minf = ", minf)
    #println("ret = ", ret)
    #readline()
    return corrected_state
end


function sub_problem_plastic_corrector(trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_val)
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector]
    B = current_state[1]
    ε_e = current_state[3:20]
    # Create the bounds on the guess vector. We include B_dot_val in the lower B bound to give slightly more room if it's dense
    left_bound = [B, φmin(B + h_step*B_dot_val), ε_e[1], ε_e[2], ε_e[3], ε_e[4], ε_e[5], ε_e[6], ε_e[7], ε_e[8], ε_e[9], ε_e[10], ε_e[11], ε_e[12], ε_e[13], ε_e[14], ε_e[15], ε_e[16], ε_e[17], ε_e[18], 0.0]
    right_bound = [1.0, φmax(B), ε_e[1] + h_step*ε_t_dot[1], ε_e[2] + h_step*ε_t_dot[2], ε_e[3] + h_step*ε_t_dot[3], ε_e[4] + h_step*ε_t_dot[4], ε_e[5] + h_step*ε_t_dot[5], ε_e[6] + h_step*ε_t_dot[6], ε_e[7] + h_step*ε_t_dot[7], ε_e[8] + h_step*ε_t_dot[8], ε_e[9] + h_step*ε_t_dot[9], ε_e[10] + h_step*ε_t_dot[10], ε_e[11] + h_step*ε_t_dot[11], ε_e[12] + h_step*ε_t_dot[12], ε_e[13] + h_step*ε_t_dot[13], ε_e[14] + h_step*ε_t_dot[14], ε_e[15] + h_step*ε_t_dot[15], ε_e[16] + h_step*ε_t_dot[16], ε_e[17] + h_step*ε_t_dot[17], ε_e[18] + h_step*ε_t_dot[18], Inf]
    # Create a sub-problem picker to run more efficiently and accurately I HOPE
    sub_problem_vector = falses(21)
    # Loop through and check that the left bound is less than the right bound, and swap if this is the case
    for bound_index in 1:length(left_bound)
        if left_bound[bound_index] > right_bound[bound_index]
            swap_val = left_bound[bound_index]
            left_bound[bound_index] = right_bound[bound_index]
            right_bound[bound_index] = swap_val
        end
        # Put Infs for the stress controlled entries
        if  3 <= bound_index <= 20
            if stress_control_vector[bound_index - 2]
                left_bound[bound_index] = -Inf
                right_bound[bound_index] = Inf
            end
        end
        if guess_state[bound_index] < left_bound[bound_index]
            println("guess below bound at bound ", bound_index)
            guess_state[bound_index] = left_bound[bound_index]
        elseif guess_state[bound_index] > right_bound[bound_index]
            println("guess above bound at bound ", bound_index)
            guess_state[bound_index] = right_bound[bound_index]
        end
        # Pick the sub-problem
        if bound_index == 1
            sub_problem_vector[bound_index] = true
        elseif bound_index == 2
            sub_problem_vector[bound_index] = true
        elseif bound_index == 3
            sub_problem_vector[bound_index] = true
        elseif bound_index == 7
            sub_problem_vector[bound_index] = true
        elseif bound_index == 9
            sub_problem_vector[bound_index] = true
        elseif left_bound != right_bound
            sub_problem_vector[bound_index] = true
        end
    end
    sub_problem_size = sum(sub_problem_vector)
    println("size of subproblem = ", sub_problem_size)
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, sub_problem_size)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt = Opt(:LN_NELDERMEAD, length(sub_problem_vector))
    opt.min_objective = (x, grad) -> sub_problem_residual(x, args_vec)
    opt.lower_bounds = left_bound[sub_problem_vector]
    opt.upper_bounds = right_bound[sub_problem_vector]
    opt.ftol_abs = 1e-11
    # Optimise and get the result
    (minf, sub_corrected_state, ret) = optimize(opt, guess_state)
    corrected_state = vcat(trial_state, [0.0])
    corrected_state[sub_problem_vector] = sub_corrected_state
    #println("minf = ", minf)
    #println("ret = ", ret)
    #readline()
    return corrected_state
end


function h_squared_residual_predictor_corrector(guess_state, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    # Update residual vector, of state variables, noting that we include in the
    # guess state λ, which we multiply by the time-step to get the increment
    resi_vec = -guess_state[1:20] + trial_state - (Mac(guess_state[21])*h_step)*h_squared_flow_rates(guess_state)
    # Now calculate and insert the elastic porosity rate into the appropriate residual entry
    ε_v_e_inc = ((guess_state[3] + guess_state[7] + guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    resi_vec[2] = resi_vec[2] + φ_e_inc # Plus to give it the same effective sign as the porosity flow rate (we included a negative in the flow rate function)
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Append falses to the front of the stress control vector, so that we can access the right entries of the guess vector
        resi_control_vector = vcat([false, false], stress_control_vector)
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    # Calculate the scalar sum of the residual vector
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function h_squared_corrector(trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_val)
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector]
    B = current_state[1]
    ε_e = current_state[3:20]
    λ_max = λ_maximiser(current_state, trial_state, stress_control_vector)
    guess_state[21] = 0.1*λ_max
    # Create the bounds on the guess vector. We include B_dot_val in the lower B bound to give slightly more room if it's dense
    left_bound = [B, φmin(B + h_step*B_dot_val), ε_e[1], ε_e[2], ε_e[3], ε_e[4], ε_e[5], ε_e[6], ε_e[7], ε_e[8], ε_e[9], ε_e[10], ε_e[11], ε_e[12], ε_e[13], ε_e[14], ε_e[15], ε_e[16], ε_e[17], ε_e[18], 0.0]
    right_bound = [1.0, φmax(B), ε_e[1] + h_step*ε_t_dot[1], ε_e[2] + h_step*ε_t_dot[2], ε_e[3] + h_step*ε_t_dot[3], ε_e[4] + h_step*ε_t_dot[4], ε_e[5] + h_step*ε_t_dot[5], ε_e[6] + h_step*ε_t_dot[6], ε_e[7] + h_step*ε_t_dot[7], ε_e[8] + h_step*ε_t_dot[8], ε_e[9] + h_step*ε_t_dot[9], ε_e[01] + h_step*ε_t_dot[10], ε_e[11] + h_step*ε_t_dot[11], ε_e[12] + h_step*ε_t_dot[12], ε_e[13] + h_step*ε_t_dot[13], ε_e[14] + h_step*ε_t_dot[14], ε_e[15] + h_step*ε_t_dot[15], ε_e[16] + h_step*ε_t_dot[16], ε_e[17] + h_step*ε_t_dot[17], ε_e[18] + h_step*ε_t_dot[18], λ_max]
    # Loop through and check that the left bound is less than the right bound, and swap if this is the case
    for bound_index in 1:length(left_bound)
        if left_bound[bound_index] > right_bound[bound_index]
            swap_val = left_bound[bound_index]
            left_bound[bound_index] = right_bound[bound_index]
            right_bound[bound_index] = swap_val
        end
        # Put infs for the stress controlled entries
        if  3 <= bound_index <= 20
            if stress_control_vector[bound_index - 2]
                left_bound[bound_index] = -Inf
                right_bound[bound_index] = Inf
            end
        end
        if guess_state[bound_index] < left_bound[bound_index]
            println("guess below bound at bound ", bound_index)
            guess_state[bound_index] = left_bound[bound_index]
        elseif guess_state[bound_index] > right_bound[bound_index]
            println("guess above bound at bound ", bound_index)
            guess_state[bound_index] = right_bound[bound_index]
        end
    end
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, 21)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (x, grad) -> h_squared_residual_predictor_corrector(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-11
    # Optimise and get the result
    (minf, corrected_state, ret) = optimize(opt, guess_state)
    println("λ_max = ", λ_max)
    #println("minf = ", minf)
    #println("ret = ", ret)
    return corrected_state
end


stress_control = falses(ndim, ndim)
couple_control = falses(ndim, ndim)
#stress_control[1, 1] = true
#stress_control[2, 2] = true
#stress_control[3, 3] = true
# Re-arrange to vector
stress_control_vector = vcat(reshape(stress_control, (9)), reshape(couple_control, (9)))
# Load rate
γ_t_dot_applied = 0.0025
γ_t_dot = transpose([γ_t_dot_applied 0. 0. 0. 0. 0. 0. 0. 0.])
κ_t_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
ε_t_dot = vcat(γ_t_dot, κ_t_dot)
τ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
μ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = vcat(τ_dot, μ_dot)
# Create dummy elastic and plastic loading rates
ε_e_dot = ε_t_dot
ε_p_dot_val = zeros(Float64, (18))
# Time and time-step
tmax = 50.0
h_step = 0.05 #0.05
n_timesteps_simple = Int(ceil(tmax/h_step))
γ_e = transpose([0.025 0. 0. 0. 0.025 0. 0. 0. 0.025])#transpose([0.01 0. 0. 0. 0.01 0. 0. 0. 0.01])#
κ_e = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
B = 0.0
φ = 0.5
λ = 0.0
println("y = ", y(B, φ, γ_e, κ_e))
println("target strain = ", γ_t_dot_applied*tmax)


function loading_protocol(τ, γ_e, κ_e, ε_t_dot, σ_dot, stress_control_vector, B, φ, λ)
    # Declare a holding value for the plastic and total strains, curvatures, and generalised strains
    ε_p_accumulated = zeros(Float64, (18))
    ε_t_accumulated = zeros(Float64, (18))
    # Declare the numerical perturbation terms
    γ_tilde = pet_factor*ones(Float64, (9))
    κ_tilde = pet_factor*ones(Float64, (9))
    γ_tilde_tensor = reshape(γ_tilde, (3, 3))
    # Declare a holding value for the instantaneous stiffness tensors
    E_ep = zeros(Float64, (3, 3, 3, 3))
    # Declare holding vectors for the various quantities
    τ_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_e_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_e_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    y_vals = zeros(Float64, (n_timesteps_simple + 1))
    γ_e_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_p_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_t_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_p_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    γ_t_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_e_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    κ_p_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    κ_t_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    κ_p_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    κ_t_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    p_vals = zeros(Float64, (n_timesteps_simple + 1))
    q_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_vals = zeros(Float64, (n_timesteps_simple + 1))
    χ_vals = zeros(Float64, (n_timesteps_simple + 1))
    F_vals = zeros(Float64, (n_timesteps_simple + 1))
    EB_vals = zeros(Float64, (n_timesteps_simple + 1))
    ω_vals = zeros(Float64, (n_timesteps_simple + 1))
    λ_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_e_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_p_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    E_ep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    for time_step in 1:n_timesteps_simple + 1
        # Use a predictor-corrector method, starting with the prediction
        ε_e = vcat(γ_e, κ_e)
        elastic_trial_state = elastic_predictor(B, φ, ε_e, ε_t_dot, σ_dot, stress_control_vector)
        B_trial = elastic_trial_state[1]
        φ_trial = elastic_trial_state[2]
        γ_e_trial = elastic_trial_state[3:11]
        κ_e_trial = elastic_trial_state[12:20]
        ε_e_trial = elastic_trial_state[3:20]
        #guess_state = vcat([B_trial], [φ_trial], ε_e_trial, [λ])
        # Note the current state
        #current_state = vcat([B], [φ], ε_e)

"""
        # Use a scalar predictor-corrector. This allows us to enforce bounds which stops the solver from trying illegal values and causing errors to be thrown
        if time_step == 1 # So it doesn't try to access a vector at [0]
            corrected_state = h_squared_corrector(elastic_trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, 0.0)
        else
            corrected_state = h_squared_corrector(elastic_trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_vals[time_step - 1])
        end
        B_update = corrected_state[1]
        φ_update = corrected_state[2]
        γ_e_update = corrected_state[3:11]
        κ_e_update = corrected_state[12:20]
        λ = corrected_state[21]
        ε_e_update = corrected_state[3:20]
        γ_e_dot = (γ_e_update - γ_e)/h_step
        γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
        κ_e_dot = (κ_e_update - κ_e)/h_step
        κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
        ε_e_dot = (ε_e_update - ε_e)/h_step
        ε_p_dot_val = (ε_e_trial - ε_e_update)/h_step
        φ_e_dot_val = φ_e_dot_prefactor(B_update, φ_update)*ε_v_e(γ_e_dot)
        φ_dot_val = (φ_update - φ)/h_step
        φ_p_dot_val = φ_dot_val - φ_e_dot_val
        B_dot_val = (B_update - B)/h_step
        B = B_update
        φ = φ_update
        γ_e = γ_e_update
        κ_e = κ_e_update
        if sum(stress_control_vector) >= 1
            # Stress control vector is getting a zero appended somehow? Cut it off
            if size(stress_control_vector)[1] > 18
                stress_control_vector = stress_control_vector[1:18]
            end
            ε_t_dot[stress_control_vector] = ε_e_dot[stress_control_vector] + ε_p_dot_val[stress_control_vector]
        end
        ε_p_accumulated = ε_p_accumulated + h_step*ε_p_dot_val
        ε_t_accumulated = ε_t_accumulated + h_step*ε_t_dot
        γ_p_accumulated = ε_p_accumulated[1:9]
        γ_t_accumulated = ε_t_accumulated[1:9]
        κ_p_accumulated = ε_p_accumulated[10:18]
        κ_t_accumulated = ε_t_accumulated[10:18]
        # Now calculate the plastic-to-elastic ratio
        #ratio = 0.0
        #for i in 1:18
        #    if ε_t_dot[i] > 0.0
        #        # Get it like this because the plastic part may be zero
        #        ratio = ε_p_dot_val[i]/ε_e_dot[i]
        #        break
        #    end
        #end
        # Now get the split of the numerical perturbation terms
        #γ_tilde_e = (1 - ratio)*γ_tilde
        #κ_tilde_e = (1 - ratio)*κ_tilde
        #τ_tilde_γ = reshape(τ(B, φ, γ_e + γ_tilde_e), (3, 3))
        #τ_tilde_κ = reshape(τ(B, φ, γ_e), (3, 3))
        #μ_tilde_γ = reshape(μ(B, φ, γ_e + γ_tilde_e, κ_e), (3, 3))
        #μ_tilde_κ = reshape(μ(B, φ, γ_e, κ_e + κ_tilde_e), (3, 3))
        #for l in 1:3
        #    for k in 1:3
        #        for j in 1:3
        #            for i in 1:3
        #                E_ep[i, j, k, l] = τ_tilde_γ[i, j]/γ_tilde_tensor[k, l]
        #            end
        #        end
        #    end
        #end
        """
        if y(B_trial, φ_trial, γ_e_trial, κ_e_trial) <= 0.0
            # Successful elastic prediction
            println("elastic trial success")
            B = B_trial
            φ_e_dot_val = (φ_trial - φ)/h_step
            φ_dot_val = φ_e_dot_val
            φ = φ_trial
            γ_e_dot = (γ_e_trial - γ_e)/h_step
            γ_e = γ_e_trial
            κ_e_dot = (κ_e_trial - κ_e)/h_step
            κ_e = κ_e_trial
            ε_e_dot = (ε_e_trial - ε_e)/h_step
            ε_e = ε_e_trial
            γ_p_dot_val = zeros(Float64, (9))
            κ_p_dot_val = zeros(Float64, (9))
            ε_p_dot_val = zeros(Float64, (18))
            φ_p_dot_val = 0.0
            B_dot_val = 0.0
            if sum(stress_control_vector) >= 1
                ε_t_dot[stress_control_vector] = ε_e_dot[stress_control_vector] + ε_p_dot_val[stress_control_vector]
            end
            ε_p_accumulated = ε_p_accumulated + h_step*ε_p_dot_val
            ε_t_accumulated = ε_t_accumulated + h_step*ε_t_dot
            γ_t_dot = ε_t_dot[1:9]
            γ_p_accumulated = ε_p_accumulated[1:9]
            γ_t_accumulated = ε_t_accumulated[1:9]
            κ_t_dot = ε_t_dot[10:18]
            κ_p_accumulated = ε_p_accumulated[10:18]
            κ_t_accumulated = ε_t_accumulated[10:18]
        else
            # Plastic correction required
            println("elastic trial fail, plastic corrector activated")
            # Construct guess state vector (that includes guess of λ)
            guess_state = vcat([B_trial], [φ_trial], ε_e_trial, [λ])
            # Note the current state
            current_state = vcat([B], [φ], ε_e)
            # Use a scalar predictor-corrector. This allows us to enforce bounds which stops the solver from trying illegal values and causing errors to be thrown
            #corrected_state = scalar_plastic_corrector(elastic_trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_vals[time_step - 1])
            corrected_state = sub_problem_plastic_corrector(elastic_trial_state, guess_state, current_state, ε_t_dot, σ_dot, stress_control_vector, B_dot_vals[time_step - 1])
            B_update = corrected_state[1]
            φ_update = corrected_state[2]
            γ_e_update = corrected_state[3:11]
            κ_e_update = corrected_state[12:20]
            λ = corrected_state[21]
            ε_e_update = corrected_state[3:20]
            γ_e_dot = (γ_e_update - γ_e)/h_step
            γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
            κ_e_dot = (κ_e_update - κ_e)/h_step
            κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
            ε_e_dot = (ε_e_update - ε_e)/h_step
            ε_p_dot_val = (ε_e_trial - ε_e_update)/h_step
            φ_e_dot_val = φ_e_dot_prefactor(B_update, φ_update)*ε_v_e(γ_e_dot)
            φ_dot_val = (φ_update - φ)/h_step
            φ_p_dot_val = φ_dot_val - φ_e_dot_val
            B_dot_val = (B_update - B)/h_step
            B = B_update
            φ = φ_update
            γ_e = γ_e_update
            κ_e = κ_e_update
            ε_e = ε_e_update
            if sum(stress_control_vector) >= 1
                # Stress control vector is getting a zero appended somehow? Cut it off
                if size(stress_control_vector)[1] > 18
                    stress_control_vector = stress_control_vector[1:18]
                end
                ε_t_dot[stress_control_vector] = ε_e_dot[stress_control_vector] + ε_p_dot_val[stress_control_vector]
            end
            ε_p_accumulated = ε_p_accumulated + h_step*ε_p_dot_val
            ε_t_accumulated = ε_t_accumulated + h_step*ε_t_dot
            γ_t_dot = ε_t_dot[1:9]
            γ_p_accumulated = ε_p_accumulated[1:9]
            γ_t_accumulated = ε_t_accumulated[1:9]
            κ_t_dot = ε_t_dot[10:18]
            κ_p_accumulated = ε_p_accumulated[1:9]
            κ_t_accumulated = ε_t_accumulated[10:18]
        end

        # Save them
        τ_vals[:, time_step] = τ(B, φ, γ_e)
        γ_e_vals[:, time_step] = γ_e
        γ_e_v_vals[time_step] = ε_v_e(γ_e)
        κ_e_vals[:, time_step] = κ_e
        y_vals[time_step] = y(B, φ, γ_e, κ_e)
        γ_e_dot_vals[:, time_step] = γ_e_dot
        γ_p_dot_vals[:, time_step] = γ_p_dot_val
        γ_t_dot_vals[:, time_step] = γ_t_dot
        γ_p_acc_vals[:, time_step] = γ_p_accumulated
        γ_t_acc_vals[:, time_step] = γ_t_accumulated
        κ_e_dot_vals[:, time_step] = κ_e_dot
        κ_p_dot_vals[:, time_step] = κ_p_dot_val
        κ_t_dot_vals[:, time_step] = κ_t_dot
        κ_p_acc_vals[:, time_step] = κ_p_accumulated
        κ_t_acc_vals[:, time_step] = κ_t_accumulated
        p_vals[time_step] = p(B, φ, γ_e)
        q_vals[time_step] = q(B, φ, γ_e, κ_e)
        B_vals[time_step] = B
        B_dot_vals[time_step] = B_dot_val
        φ_vals[time_step] = φ
        χ_vals[time_step] = χ(B, φ)
        F_vals[time_step] = F(B, φ, γ_e, κ_e)
        EB_vals[time_step] = EB(φ, γ_e, κ_e)
        ω_vals[time_step] = ω(B, φ, γ_e, κ_e)
        λ_vals[time_step] = λ
        φ_dot_vals[time_step] = φ_dot_val
        φ_e_dot_vals[time_step] = φ_e_dot_val
        φ_p_dot_vals[time_step] = φ_p_dot_val
        E_ep_vals[:, :, :, :, time_step] = E_ep

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
        println("F = ", F_vals[time_step])
        println("λ = ",  λ)
    end
    return τ_vals, γ_e_vals, γ_e_v_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, φ_e_dot_vals, φ_p_dot_vals, λ_vals, E_ep_vals, κ_e_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals
end


results = loading_protocol(τ, γ_e, κ_e, ε_t_dot, σ_dot, stress_control_vector, B, φ, λ)
τ_vals = results[1]
γ_e_vals = results[2]
vol_γ_e_vals = results[3]
y_vals = results[4]
γ_e_dots = results[5]
γ_p_dots = results[6]
γ_t_dots = results[7]
γ_p_acc = results[8]
γ_t_acc = results[9]
p_vals = results[10]
q_vals = results[11]
B_vals = results[12]
B_dot_vals = results[13]
φ_vals = results[14]
χ_vals = results[15]
F_vals = results[16]
EB_vals = results[17]
ω_vals = results[18]
φ_dot_vals = results[19]
φ_e_dot_vals = results[20]
φ_p_dot_vals = results[21]
λ_vals = results[22]
Eep_vals = results[23]
κ_e_vals = results[24]
κ_e_dot_vals = results[25]
κ_p_dot_vals = results[26]
κ_t_dot_vals = results[27]
κ_p_acc_vals = results[28]
κ_t_acc_vals = results[29]
time_vec = 1:n_timesteps_simple + 1

println("B_max = ", last(B_vals))

# Now plot them
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [τ_vals[1, :], τ_vals[5, :], τ_vals[9, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$")
p2 = plot(time_vec, p_vals, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, q_vals, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(p_vals, q_vals, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, B_vals, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, y_vals, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, φ_vals, xlabel=L"$t$", ylabel=L"$\phi$",label="")
p8 = plot(time_vec, χ_vals, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, λ_vals, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p10 = plot(time_vec, [γ_e_vals[1, :], γ_e_vals[2, :], γ_e_vals[3, :], γ_e_vals[4, :], γ_e_vals[5, :], γ_e_vals[6, :], γ_e_vals[7, :], γ_e_vals[8, :], γ_e_vals[9, :]], xlabel=L"$t$", ylabel=L"$\varepsilon^{e}_{11}$", label="")

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
