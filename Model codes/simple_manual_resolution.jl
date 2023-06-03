using Plots
using LaTeXStrings
using NLopt
using StaticArrays
using LinearAlgebra
using FileIO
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
function Heaviside(x)
    if x < 0.0
        return 0.0
    else
        return 1.0
    end
end

# Write the unmodified stiffness tensors and the C_bar tensor
Celastic_linear_part = zeros(Float64, (3, 3, 3, 3))
Delastic_linear_part = zeros(Float64, (3, 3, 3, 3))
C_bar = zeros(Float64, (3, 3))
for l in 1:3
    for k in 1:3
        for j in 1:3
            for i in 1:3
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G_bar + Gc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G_bar - Gc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_linear_part[i, j, k, l] = (L_bar - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H_bar + Hc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H_bar - Hc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                C_bar[i, j] = C_bar[i, j] + Celastic_linear_part[i, j, k, l]*KroneckerDelta(k, l)
            end
        end
    end
end
# Re-arrange to a matrix form
C_matrix = reshape(Celastic_linear_part, (9, 9))
D_matrix = reshape(Delastic_linear_part, (9, 9))


# Volumetric strain function
function ε_v_e(γ_e)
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
function p(B, φ, γ_e)
    τ_val = τ(B, φ, γ_e)
    p_val = (1/3)*(τ_val[1] + τ_val[5] + τ_val[9])
    return p_val
end


# Deviatoric stress function
function s_dev(B, φ, γ_e)
    s_val = τ(B, φ, γ_e)
    p_val = p(B, φ, γ_e)
    s_val[1] = s_val[1] - p_val
    s_val[5] = s_val[5] - p_val
    s_val[9] = s_val[9] - p_val
    return s_val
end


# Couple stress function
function μ(B, κ_e)
    μ_val = (1 - θ_κ*B)*(dmax^2)*D_matrix*κ_e
    return μ_val
end


# Mean couple function
function p_μ(B, κ_e)
    μ_val = μ(B, κ_e)
    p_μ_val = (1/3)*(μ_val[1] + μ_val[5] + μ_val[9])
    return p_μ_val
end


# Deviatoric couple function
function m_dev(B, κ_e)
    μ_val = μ(B, κ_e)
    p_μ_val = p_μ(B, κ_e)
    μ_val[1] = μ_val[1] - p_μ_val
    μ_val[5] = μ_val[5] - p_μ_val
    μ_val[9] = μ_val[9] - p_μ_val
    return μ_val
end


# Internal length scale function
function l_e(B)
    l_e_val = dmax*sqrt(1 - θ_κ*B)
    return l_e_val
end


# Deviatoric stress invariant
function q(B, φ, γ_e, κ_e)
    s_val = reshape(s_dev(B, φ, γ_e), (3, 3))
    m_val = reshape(m_dev(B, κ_e), (3, 3))
    q_sum = 0
    for i in 1:3
        for j in 1:3
            q_sum = q_sum + h1*s_val[i, j]*s_val[i, j] + h2*s_val[i, j]*s_val[j, i] + (1/l_e(B)^2)*(h3*m_val[i, j]*m_val[i, j] + h4*m_val[i, j]*m_val[j, i])
        end
    end
    q_val = sqrt(q_sum)
    return q_val
end


# Total stress-like variables
function σ(B, φ, ε_e)
    σ_val = vcat(τ(B, φ, ε_e[1:9]), μ(B, ε_e[10:18]))
    return σ_val
end


# Breakage energy
function EB(φ, γ_e, κ_e)
    first_product = θ_γ*ε_v_e(γ_e)*C_matrix*γ_e
    second_product = θ_κ*D_matrix*κ_e
    EB_val = ((1 - φ)^3)*(1/3)*transpose(first_product)*γ_e + (1/2)*((dmax)^2)*transpose(second_product)*κ_e
    return EB_val[1]
end


# Porosity energy
function Eφ(B, φ, γ_e)
    first_product = ε_v_e(γ_e)*C_matrix*γ_e
    Eφ_val = -((p(B, φ, γ_e)/(1 - φ)) - 3*((1 - φ)^2)*((1/3)*(1 - θ_γ*B)*transpose(first_product)*γ_e))
    return Eφ_val[1]
end


# Minimum porosity
function φmin(B)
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
function φmax(B)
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
function χ(B, φ)
    χ_val = (φmax(B) - φ)/(φmax(B) - φmin(B))
    return χ_val
end


# "F" function
function F(B, φ, γ_e, κ_e)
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
function ω(B, φ, γ_e, κ_e)
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, γ_e, κ_e)))
    return ω_val
end


# Yield surface
function y(B, φ, γ_e, κ_e)
    y_val = (F(B, φ, γ_e, κ_e))^2 + (q(B, φ, γ_e, κ_e)/(M*p(B, φ, γ_e)))^2 - 1
    return y_val
end


# Elastic rate for φ_dot
function φ_e_dot_prefactor(B, φ)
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
    # Maybe s should just be (3, 3) anyway?
    s_val = reshape(s_dev(B, φ, γ_e), (3, 3))
    s_val_T = transpose(s_val)
    γ_p_flow_val = reshape((2/((M*p(B, φ, γ_e))^2))*(h1*s_val + h2*s_val_T), (9))
    vol_part = -dyΦdEφ(B, φ, γ_e, κ_e)/(1 - φ)
    γ_p_flow_val[1] = γ_p_flow_val[1] + (1/3)*vol_part
    γ_p_flow_val[5] = γ_p_flow_val[5] + (1/3)*vol_part
    γ_p_flow_val[9] = γ_p_flow_val[9] + (1/3)*vol_part
    return γ_p_flow_val
end


function dyΦdμ(B, φ, γ_e, κ_e)
    # Maybe m should also just be (3, 3)?
    m_val = reshape(m_dev(B, κ_e), (3, 3))
    m_val_T = transpose(m_val)
    κ_p_flow_val = reshape((2/((l_e(B)*M*p(B, φ, γ_e))^2))*(h3*m_val + h4*m_val_T), (9))
    return κ_p_flow_val
end


# Group them together as flow rates
function flow_rates(state_vec)
    B = state_vec[1]
    φ = state_vec[2]
    γ_e = state_vec[3:11]
    κ_e = state_vec[12:20]
    # Negatives for the B and φ, because they evolve positively with λ (whereas γ_e and κ_e will reduce in a given time step)
    flow_set = vcat([-dyΦdEB(B, φ, γ_e, κ_e)], -dyΦdEφ(B, φ, γ_e, κ_e), dyΦdτ(B, φ, γ_e, κ_e), dyΦdμ(B, φ, γ_e, κ_e))
    return flow_set
end


# Now write some helper functions to make our life easier
function dτdγ(B, φ, γ_e, dτdγ_val)
    γ_reshape = reshape(γ_e, (3, 3))
    dτdγ_val[i, j, k, l] = ((1 - φ)^3)*(1 - θ_γ*B)*(ε_v_e(γ_e)*(φ_e_dot_prefactor(B, φ)*ε_v_e(γ_e) + 1)*Celastic_linear_part[i, j, k, l] + (2*φ_e_dot_prefactor(B, φ)*ε_v_e(γ_e) + 1)*C_bar[i, j]*γ_reshape[k, l])
    return dτdγ_val
end


function dτdφ(B, φ, γ_e)
    dτdφ_val = -3*((1 - φ)^2)*(1 - θ_γ*B)*(ε_v_e(γ_e)*C_matrix*γ_e + ((2*ν_g)^(1/φ))*(ε_v_e(γ_e)^2)*C_matrix*γ_e)
    dτdφ_reshape = reshape(dτdφ_val, (3, 3))
    return dτdφ_reshape
end


function dτdB(φ, γ_e)
    dτdB_val = -θ_γ*((1 - φ)^3)*(ε_v_e(γ_e)*C_matrix*γ_e + ((2*ν_g)^(1/φ))*(ε_v_e(γ_e)^2)*C_matrix*γ_e)
    dτdB_reshape = reshape(dτdB_val, (3, 3))
    return dτdB_reshape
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
    ε_v_e_inc = ε_v_e(ε_new) - ε_v_e(ε_old)
    φ_residual = φ_new[1] - φ_old - φ_e_dot_prefactor(B, φ_new[1])*ε_v_e_inc
    residual = [sqrt(φ_residual^2)]
    return residual
end


function elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
    # Allocate all strain elastically
    γ_e_new = γ_e + h_step*γ_t_dot
    κ_e_new = κ_e + h_step*κ_t_dot
    ε_e = vcat(γ_e, κ_e)
    ε_e_new = vcat(γ_e_new, κ_e_new)
    # Make a guess of φ
    ε_v_e_inc = ε_v_e(γ_e_new) - ε_v_e(γ_e)
    φ_e_inc = φ_e_dot_prefactor(B, φ)*ε_v_e_inc
    φ_guess = φ + φ_e_inc
    # Check if stress-controlled entries
    if sum(stress_control_vector) >= 1
        # Specify the variable to be modified (dofs subject to stress control + φ)
        state_guess = vcat([φ_guess], ε_e_new[stress_control_vector])
        # Assemble the vector of arguments that the stress rate function requries
        args_vec = [ε_e_new, ε_e, σ_dot, stress_control_vector, φ, B]
        # Solve the function such that the γ_e of the dofs under stress rate control respect that stress rate
        # Declare the optimisation object, the algorithm and tolerance
        opt = Opt(:LN_NELDERMEAD, 1 + sum(stress_control_vector))
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLOpt syntax)
        opt.min_objective = (x, grad) -> reduced_stress_rate_function(x, args_vec)
        opt.ftol_abs = 1e-11
        # Optimise and get the result
        (minf, state_nl, ret) = optimize(opt, state_guess)
        φ_new = state_nl[1]
        ε_e_new[stress_control_vector] = @view state_nl[2:end]
        γ_e_new = ε_e_new[1:9]
        κ_e_new = ε_e_new[10:18]
        γ_e = γ_e_new
        κ_e = κ_e_new
    else
        # Get the φ_e_increment, B and φ taken explicitly for the guess, γ_e_dot implictly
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
        γ_e = γ_e_new
        κ_e = κ_e_new
    end
    results = vcat([B], [φ_new], γ_e, κ_e)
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
    resi_vec = -guess_state[1:20] + trial_state[1:20] - (guess_state[21]*h_step)*flow_rates(current_state)
    #resi_vec = vcat(resi_vec, -guess_state[12:20] + trial_state[12:20])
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
    # Calculate the scalar sum of the residual vector
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function scalar_plastic_corrector(trial_state, guess_state, current_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B_dot_val)
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector]
    B = current_state[1]
    γ_e = current_state[3:11]
    κ_e = current_state[12:20]
    # Create the bounds on the guess vector. We include B_dot_val in the lower B bound to give slightly more room if it's dense
    left_bound = vcat(B, φmin(B + h_step*B_dot_val), γ_e, κ_e, 0.0)
    right_bound = reshape(vcat(1.0, φmax(B), γ_e + h_step*γ_t_dot, κ_e + h_step*κ_t_dot, Inf), (21))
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
    opt.min_objective = (x, grad) -> scalar_residual_predictor_corrector(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-11
    (minf, corrected_state, ret) = optimize(opt, guess_state)
    return corrected_state
end


# Write a smaller version of the scalar predictor-corrector that only uses λ and the stress-controlled entries)
function minimal_scalar_residual(solver_variables, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    resi_vec = args_vec[5]
    resi_control_vector = args_vec[6]
    # Start with the initial guess forward
    guess_state = trial_state - (solver_variables[end]*h_step)*flow_rates(current_state)
    # Insert the stress controlled entries
    solver_variable_counter = 1
    for i in 1:18
        if stress_control_vector[i]
            guess_state[2 + i] = solver_variables[solver_variable_counter]
            solver_variable_counter = solver_variable_counter + 1
        end
    end
    # Update the initial guess of φ with the elastic part (Δ calculated relative to current state)
    ε_v_e_inc = ((guess_state[3] + guess_state[7] + guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    guess_state[2] = guess_state[2] + φ_e_inc
    # Now, construct the residual vector
    resi_vec[1:20] = trial_state - guess_state - (solver_variables[end]*h_step)*flow_rates(guess_state)
    # Append the elastic increment of the porosity
    resi_vec[2] = resi_vec[2] + φ_e_inc
    # Append the yield surface to the residual vector
    resi_vec[21] = 10*y(guess_state[1], guess_state[2], guess_state[3:11], guess_state[12:20])
    # Add this term in because somehow the stress control is lengthening???
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function minimal_scalar_plastic_corrector(trial_state, guess_state, current_state, corrected_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, resi_vec, resi_control_vector, augmented_stress_control_vector)
    # Create some useful extended control vectors
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector, resi_vec, resi_control_vector]
    # Create the bounds on the guess vector.
    left_bound = vcat(-Inf*ones(sum(stress_control_vector)), [0.0])
    right_bound = vcat(Inf*ones(sum(stress_control_vector)), [Inf])
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, sum(stress_control_vector) + 1)
    opt.min_objective = (x, grad) -> minimal_scalar_residual(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-11
    (minf, minimising_state, ret) = optimize(opt, guess_state)
    # Make the first correction step from the calculated minimiser
    corrected_state[1:20] = trial_state - (minimising_state[end]*h_step)*flow_rates(current_state)#first_correction = trial_state - (minimising_state[end]*h_step)*flow_rates(current_state)
    # Insert the stress-controlled entries (if they exist)
    if sum(stress_control_vector) > 0
        corrected_state[resi_control_vector] = minimising_state[1:end - 1]#first_correction[augmented_stress_control_vector] = minimising_state[1:end - 1]
    end
    # Make the elastic porosity rate correction
    first_ε_v_e_inc = ((corrected_state[3] + corrected_state[7] + corrected_state[11]) - (current_state[3] + current_state[7] + current_state[11]))#((first_correction[3] + first_correction[7] + first_correction[11]) - (current_state[3] + current_state[7] + current_state[11]))
    first_φ_e_inc = φ_e_dot_prefactor(corrected_state[1], corrected_state[2])*first_ε_v_e_inc#φ_e_dot_prefactor(first_correction[1], first_correction[2])*first_ε_v_e_inc
    corrected_state[2] = corrected_state[2] + first_φ_e_inc#first_correction[2] = first_correction[2] + first_φ_e_inc
    corrected_state[21] = minimising_state[end]#vcat(first_correction, minimising_state[end])
    return corrected_state
end


stress_control = falses(3, 3)
#stress_control[1, 1] = true
#stress_control[2, 2] = true
#stress_control[3, 3] = true
couple_control = falses(3, 3)
# Re-arrange to vector
stress_control_vector = vcat(reshape(stress_control, (9)), reshape(couple_control, (9)))

# Load rate
γ_t_dot_applied = 0.0025
γ_t_dot = transpose([γ_t_dot_applied 0. 0. 0. -γ_t_dot_applied/2 0. 0. 0. -γ_t_dot_applied/2])
κ_t_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
ε_t_dot = vcat(γ_t_dot, κ_t_dot)
τ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
μ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = vcat(τ_dot, μ_dot)

# Create dumy elastic and plastic loading rates
γ_e_dot = γ_t_dot
γ_p_dot_val = zeros(Float64, (9))
# Time and time-step
#=tmax = 300.0
h_step = 0.05
n_timesteps_simple = Int(ceil(tmax/h_step))=#
γ_e = transpose([0.025 0. 0. 0. 0.025 0. 0. 0. 0.025])
κ_e = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
B = 0.0
φ = 0.5
λ = 0.0
println("y = ", y(B, φ, γ_e, κ_e))
println("target strain = ", γ_t_dot_applied*tmax)


function loading_protocol(τ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
    # Declare storage vectors for the various quantities
    τ_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    μ_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_e_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_e_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    y_vals = zeros(Float64, (n_timesteps_simple + 1))
    γ_e_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_p_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_t_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_p_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_t_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_e_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_p_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_t_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_p_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_t_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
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
    λ_γ_vals = zeros(Float64, (3, 3, n_timesteps_simple + 1))
    λ_κ_vals = zeros(Float64, (3, 3, n_timesteps_simple + 1))
    I_vals = zeros(Float64, (n_timesteps_simple + 1))
    # Declare a holding value for the plastic and total strains and curvatures
    γ_p_accumulated = zeros(Float64, (9))
    γ_t_accumulated = zeros(Float64, (9))
    κ_p_accumulated = zeros(Float64, (9))
    κ_t_accumulated = zeros(Float64, (9))
    # Declare holding values for the incremental stiffness calculations
    dτdγ = zeros(Float64, (3, 3, 3, 3))
    # Declare storage matrices for the incremental stiffnesses
    Eep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Fep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Kep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Mep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))

    # Create the residual vector we will use to hold the residual of the solves
    resi_vec = zeros(Float64, (21))
    # Create an additional control vector for the residual
    resi_control_vector = vcat([false, false], stress_control_vector, [false])
    # Construct the augmented stress control vector for ease of replacement
    augmented_stress_control_vector = vcat([false, false], stress_control_vector)
    # Construct the corrected state vector
    corrected_state = zeros(Float64, (21))
    for time_step in 1:n_timesteps_simple + 1
        # Use a predictor-corrector method, starting with the prediction
        elastic_trial_state = elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
        B_trial = elastic_trial_state[1]
        φ_trial = elastic_trial_state[2]
        γ_e_trial = elastic_trial_state[3:11]
        κ_e_trial = elastic_trial_state[12:20]
        # Then check if correction required, and do it if necessary
        if y(B_trial, φ_trial, γ_e_trial, κ_e_trial) <= 0.0
            # Successful elastic prediction
            println("elastic trial success")
            B = B_trial
            φ_e_dot_val = (φ_trial - φ)/h_step
            φ_dot_val = φ_e_dot_val
            φ = φ_trial
            γ_e_dot = (γ_e_trial - γ_e)/h_step
            γ_e = γ_e_trial
            γ_p_dot_val = zeros(Float64, (9))
            κ_e_dot = (κ_e_trial - κ_e)/h_step
            κ_e = κ_e_trial
            κ_p_dot_val = zeros(Float64, (9))
            φ_p_dot_val = 0.0
            B_dot_val = 0.0
            if sum(stress_control_vector) >= 1
                γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
                κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
            end
            γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
            γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
            κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
            κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
        else
            # Plastic correction required
            println("elastic trial fail, plastic corrector activated")
            # Construct guess state vector (that includes guess of λ)
            guess_state = vcat([B_trial], [φ_trial], γ_e_trial, κ_e_trial, [λ])
            # Note the current state
            current_state = vcat([B], [φ], γ_e, κ_e)
            # Use a scalar predictor-corrector. This allows us to enforce bounds which stops the solver from trying illegal values and causing errors to be thrown
            #corrected_state = scalar_plastic_corrector(elastic_trial_state, guess_state, current_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B_dot_vals[time_step - 1])
            minimal_guess_state = vcat(γ_e_trial[stress_control_vector[1:9]], κ_e_trial[stress_control_vector[10:18]], [λ])
            corrected_state = minimal_scalar_plastic_corrector(elastic_trial_state, minimal_guess_state, current_state, corrected_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, resi_vec, resi_control_vector, augmented_stress_control_vector)
            B_update = corrected_state[1]
            φ_update = corrected_state[2]
            γ_e_update = corrected_state[3:11]
            κ_e_update = corrected_state[12:20]
            λ = corrected_state[21]
            γ_e_dot = (γ_e_update - γ_e)/h_step
            γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
            κ_e_dot = (κ_e_update - κ_e)/h_step
            κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
            φ_e_dot_val = φ_e_dot_prefactor(B_update, φ_update)*ε_v_e(γ_e_dot)
            φ_dot_val = (φ_update - φ)/h_step
            φ_p_dot_val = φ_dot_val - φ_e_dot_val
            B_dot_val = (B_update - B)/h_step
            B = B_update
            φ = φ_update
            γ_e = γ_e_update
            κ_e = κ_e_update
            if sum(stress_control_vector) >= 1
                γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
                κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
            end
            γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
            γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
            κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
            κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
        end

        # Now calculate the secondary quantities that we will use in our LSA
        # We need to reshape and manually allocate because inv has trouble when the array is accessed as a view
        γ_t_dot_reshaped = zeros(Float64, (3, 3))
        κ_t_dot_reshaped = zeros(Float64, (3, 3))
        for i in 1:9
            row_index = ceil(Int64, i/3)
            col_index = (i - 1) % 3 + 1
            γ_t_dot_reshaped[row_index, col_index] = γ_t_dot[i]
            κ_t_dot_reshaped[row_index, col_index] = κ_t_dot[i]
        end
        γ_t_dot_inv = pinv(γ_t_dot_reshaped)
        # Stop a zero κ_dot from blowing it up
        if sum(κ_t_dot_reshaped) > 0.0
            κ_t_dot_inv = pinv(κ_t_dot_reshaped)
        else
            κ_t_dot_inv = zeros(Float64, (3, 3))
        end
        # Find λ_γ by right multiplication
        λ_γ = λ*γ_t_dot_inv
        # We assume λ_κ is zero, as in the circumstances in which we need the tensors there are no curvatures present
        λ_κ = zeros(Float64, (3, 3))
        # We calculate the partial derivative of the stress w.r.t. the elastic strain
        γ_reshape = reshape(γ_e, (3, 3))
        λ_sum = 0
        plastic_reshape = reshape(dyΦdτ(B, φ, γ_e, κ_e), (3, 3))
        dτdφ_val = dτdφ(B, φ, γ_e)
        dτdB_val = dτdB(φ, γ_e)
        for n_index in 1:3
            for m_index in 1:3
                λ_sum = λ_γ[m_index, n_index]*plastic_reshape[m_index, n_index]
            end
        end
        for l in 1:3
            for k in 1:3
                for j in 1:3
                    for i in 1:3
                        Eep_vals[i, j, k, l, time_step] = (dτdγ[i, j, k, l] + dτdφ_val[i, j]*φ_e_dot_prefactor(B, φ)*KroneckerDelta(k, l))*(1 - λ_sum) + λ_γ[k, l]*(dτdφ_val[i, j]*dyΦdEφ(B, φ, γ_e, κ_e) + dτdB_val[i, j]*dyΦdEB(B, φ, γ_e, κ_e))
                    end
                end
            end
        end

        # Save everything
        τ_vals[:, time_step] = τ(B, φ, γ_e)
        μ_vals[:, time_step] = μ(B, κ_e)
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
        I_vals[time_step] = (π/60)*(1 - θ_I*B)*ρ*(dmax^5)
        # We have saved Eep_vals above, Fep and Kep are zero when we don't have Cosserat effects active, so we save only Mep
        Mep_vals[:, :, :, :, time_step] = (1 - θ_κ*B)*(dmax^2)*Delastic_linear_part

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
        println("F = ", F_vals[time_step])
        println("λ = ",  λ)
    end
    return τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, φ_e_dot_vals, φ_p_dot_vals, λ_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals, I_vals
end


results = loading_protocol(τ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
τres = reshape(results[1], (3, 3, n_timesteps_simple + 1))
μres = reshape(results[2], (3, 3, n_timesteps_simple + 1))
γeres = reshape(results[3], (3, 3, n_timesteps_simple + 1))
εveres = results[4]
κeres = reshape(results[5], (3, 3, n_timesteps_simple + 1))
yres = results[6]
γedotres = reshape(results[7], (3, 3, n_timesteps_simple + 1))
γpdotres = reshape(results[8], (3, 3, n_timesteps_simple + 1))
γtdotres = reshape(results[9], (3, 3, n_timesteps_simple + 1))
γpres = reshape(results[10], (3, 3, n_timesteps_simple + 1))
γtotres = reshape(results[11], (3, 3, n_timesteps_simple + 1))
κedotres = reshape(results[12], (3, 3, n_timesteps_simple + 1))
κpdotres = reshape(results[13], (3, 3, n_timesteps_simple + 1))
κtdotres = reshape(results[14], (3, 3, n_timesteps_simple + 1))
κpres = reshape(results[15], (3, 3, n_timesteps_simple + 1))
κtotres = reshape(results[16], (3, 3, n_timesteps_simple + 1))
pres = results[17]
qres = results[18]
Bres = results[19]
Bdotres = results[20]
φres = results[21]
χres = results[22]
Fres = results[23]
EBres = results[24]
ωres = results[25]
φdotres = results[26]
φedotres = results[27]
φpdotres = results[28]
λres = results[29]
Eepres = results[30]
Fepres = results[31]
Kepres = results[32]
Mepres = results[33]
Ires = results[34]
time_vec = 1:n_timesteps_simple + 1

# Now save them
save(integration_save_filename, Dict("Bres"=>Bres, "φres"=>φres, "γeres"=>γeres,
"εveres"=>εveres,"κeres"=>κeres, "τres"=>τres, "μres"=>μres, "pres"=>pres, "qres"=>qres,
"yres"=>yres, "Fres"=>Fres, "EBres"=>EBres, "ωres"=>ωres, "Eepres"=>Eepres, "Fepres"=>Fepres,
"Kepres"=>Kepres, "Mepres"=>Mepres, "γtotres"=>γtotres, "κtotres"=>κtotres, "χres"=>χres,
"γpres"=>γpres, "κpres"=>κpres, "γedotres"=>γedotres, "γpdotres"=>γpdotres, "γtdotres"=>γtdotres,
"κedotres"=>κedotres, "κpdotres"=>κpdotres, "κtdotres"=>κtdotres, "Bdotres"=>Bdotres,
"φdotres"=>φdotres, "φedotres"=>φedotres, "φpdotres"=>φpdotres, "λres"=>λres, "Ires"=>Ires))

println("B_max = ", last(Bres))

# Now plot them
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [τres[1, 1, :], τres[2, 2, :], τres[3, 3, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$")
p2 = plot(time_vec, pres, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, qres, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(pres, qres, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, Bres, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, yres, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, φres, xlabel=L"$t$", ylabel=L"$\phi$",label="")
p8 = plot(time_vec, χres, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p10 = plot(time_vec, [γeres[1, 1, :], γeres[1, 2, :], γeres[1, 3, :], γeres[2, 1, :], γeres[2, 2, :], γeres[2, 3, :], γeres[3, 1, :], γeres[3, 2, :], γeres[3, 3, :]], xlabel=L"$t$", ylabel=L"$\varepsilon^{e}_{11}$", label="")

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
