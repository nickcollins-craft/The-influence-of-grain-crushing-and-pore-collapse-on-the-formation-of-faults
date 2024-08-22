#= This file holds the nonlinear model functions =#
using NLopt
using ForwardDiff
include("nonlinear_material_parameters.jl")


# Kronecker delta function
function Kronecker_δ(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Create the vectorised Kronecker delta function for multiplication purposes
function vectorised_I()
    return [1 0 0 0 1 0 0 0 1]
end


# Macaulay bracket function
function Mac(x)
    if x < 0.0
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


# Write the unmodified stiffness tensors
Celastic_linear_part = zeros(Float64, (3, 3, 3, 3))
Delastic_linear_part = zeros(Float64, (3, 3, 3, 3))
for l in 1:3
    for k in 1:3
        for j in 1:3
            for i in 1:3
                Celastic_linear_part[i, j, k, l] = ((2*K_bar/((n_ε + 1)*(n_ε + 2))) - 2*G_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_bar + Gc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_bar - Gc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic_linear_part[i, j, k, l] = ((2*L_bar/((n_ε + 1)*(n_ε + 2))) - 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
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


# Stress-strain stiffness function
function C_e(γ_e)
    C_val = (ε_v_e(γ_e)^n_ε)*C_matrix
    return C_val
end


# Couple-stress-curvature stiffness function
function D_e(γ_e)
    D_val = (ε_v_e(γ_e)^n_ε)*D_matrix
    return D_val
end


# Trailing term for the stresses
function C_dash_e(γ_e)
    C_dash_val = n_ε*(ε_v_e(γ_e)^(n_ε - 1))*(6*K_bar/((n_ε + 1)*(n_ε + 2)))*vectorised_I()
    return C_dash_val
end


# Trailing term for the couple-stresses
function D_dash_e(γ_e)
    D_dash_val = n_ε*(ε_v_e(γ_e)^(n_ε - 1))*(6*L_bar/((n_ε + 1)*(n_ε + 2)))*vectorised_I()
    return D_dash_val
end


# Deviatoric strain function
function e_e(γ_e)
    e_val = copy(γ_e)
    e_val[1] = e_val[1] - (1/3)*ε_v_e(γ_e)
    e_val[5] = e_val[5] - (1/3)*ε_v_e(γ_e)
    e_val[9] = e_val[9] - (1/3)*ε_v_e(γ_e)
    return e_val
end


# Volumetric curvature function
function κ_v_e(κ_e)
    κ_v = κ_e[1] + κ_e[5] + κ_e[9]
    return κ_v
end


# Deviatoric curvature function
function z(κ_e)
    z_val = copy(κ_e)
    z_val[1] = z_val[1] - (1/3)*κ_v_e(κ_e)
    z_val[5] = z_val[5] - (1/3)*κ_v_e(κ_e)
    z_val[9] = z_val[9] - (1/3)*κ_v_e(κ_e)
    return z_val
end


# Minimum solid fraction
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
    φ_min = 1 - α_lower*((1 - B_use)^l_index)*exp(-l_index*B_use)
    return φ_min
end


# Maximum solid fraction
function φMax(B)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    elseif B == NaN
        B_use = 0.0
    else
        B_use = B
    end
    φ_max = 1 - α_upper*((1 - B_use)^u_index)*exp(-u_index*B_use)
    return φ_max
end


# Relative solid fraction
function χ(B, φ)
    χ_val = (φ - φmin(B))/(φMax(B) - φmin(B))
    return χ_val
end


# Stress function
function τ(B, φ, γ_e, κ_e)
    C_dash_product = (C_dash_e(γ_e)*γ_e)[1]
    D_dash_product = (D_dash_e(γ_e)*κ_e)[1]
    τ_val = (φ^n_φ)*((1 - θ_γ*B)*(C_e(γ_e)*γ_e + C_dash_product*γ_e) + (1 - θ_κ*B)*(dmax^2)*D_dash_product*κ_e) + (1 - χ(B, φ))*n_φ*(φ^n_φ)*((1/2)*(1 - θ_γ*B)*ε_v_e(γ_e)*C_e(γ_e)*γ_e + (1/2)*(1 - θ_κ*B)*(dmax^2)*κ_v_e(κ_e)*D_e(γ_e)*κ_e)
    return τ_val
end


# Mean stress function
function p(B, φ, γ_e, κ_e)
    τ_val = τ(B, φ, γ_e, κ_e)
    p_val = (1/3)*(τ_val[1] + τ_val[5] + τ_val[9])
    return p_val
end


# Deviatoric stress function
function s_dev(B, φ, γ_e, κ_e)
    s_val = τ(B, φ, γ_e, κ_e)
    p_val = p(B, φ, γ_e, κ_e)
    s_val[1] = s_val[1] - p_val
    s_val[5] = s_val[5] - p_val
    s_val[9] = s_val[9] - p_val
    return s_val
end


# Couple stress function
function μ(B, φ, γ_e, κ_e)
    μ_val = (φ^n_φ)*(1 - θ_κ*B)*(dmax^2)*D_e(γ_e)*κ_e
    return μ_val
end


# Mean couple stress function
function p_μ(B, φ, γ_e, κ_e)
    μ_val = μ(B, φ, γ_e, κ_e)
    p_μ_val = (1/3)*(μ_val[1] + μ_val[5] + μ_val[9])
    return p_μ_val
end


# Deviatoric couple function
function m_dev(B, φ, γ_e, κ_e)
    μ_val = μ(B, φ, γ_e, κ_e)
    p_μ_val = p_μ(B, φ, γ_e, κ_e)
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


# Second deviatoric stress invariant
function q(B, φ, γ_e, κ_e)
    s_val = reshape(s_dev(B, φ, γ_e, κ_e), (3, 3))
    m_val = reshape(m_dev(B, φ, γ_e, κ_e), (3, 3))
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
    σ_val = vcat(τ(B, φ, ε_e[1:9], ε_e[10:18]), μ(B, φ, ε_e[1:9], ε_e[10:18]))
    return σ_val
end


# Breakage energy
function EB(φ, γ_e, κ_e)
    first_product = θ_γ*C_e(γ_e)*γ_e
    second_product = θ_κ*D_e(γ_e)*κ_e
    EB_val = (φ^n_φ)*((1/2)*transpose(first_product)*γ_e + (1/2)*((dmax)^2)*transpose(second_product)*κ_e)
    return EB_val[1]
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
    y_val = (F(B, φ, γ_e, κ_e))^2 + (q(B, φ, γ_e, κ_e)/(M*p(B, φ, γ_e, κ_e)))^2 - 1
    return y_val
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
    B_flow_val = Mac(F(B, φ, γ_e, κ_e))*(2*((1 - B))*cos_omega_use^2)/sqrt(EB_use*Ec)
    #println("EB_use = ", EB_use)
    #println("cos_omega_use = ", cos_omega_use)
    #println("F(B, φ, γ_e, κ_e) = ", F(B, φ, γ_e, κ_e))
    #println("ω(B, φ, γ_e, κ_e) = ", ω(B, φ, γ_e, κ_e))
    #println("B = ", B)
    #println("B_flow_val = ", B_flow_val)
    return B_flow_val
end


function dyΦdτ(B, φ, γ_e, κ_e)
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
    # Maybe s should just be (3, 3) anyway?
    s_val = reshape(s_dev(B, φ, γ_e, κ_e), (3, 3))
    s_val_T = transpose(s_val)
    γ_p_flow_val = reshape((2/((M*p(B, φ, γ_e, κ_e))^2))*(h1*s_val + h2*s_val_T), (9))
    vol_part = F(B, φ, γ_e, κ_e)*((2*((1 - B))/(3*p(B, φ, γ_e, κ_e)))*sqrt(EB_use/Ec)*sin_omega_use^2)
    γ_p_flow_val[1] = γ_p_flow_val[1] + vol_part
    γ_p_flow_val[5] = γ_p_flow_val[5] + vol_part
    γ_p_flow_val[9] = γ_p_flow_val[9] + vol_part
    return γ_p_flow_val
end


function dyΦdμ(B, φ, γ_e, κ_e)
    # Maybe m should also just be (3, 3)?
    m_val = reshape(m_dev(B, φ, γ_e, κ_e), (3, 3))
    m_val_T = transpose(m_val)
    κ_p_flow_val = reshape((2/((l_e(B)*M*p(B, φ, γ_e, κ_e))^2))*(h3*m_val + h4*m_val_T), (9))
    return κ_p_flow_val
end


# Group them together as flow rates
function flow_rates(λΔt, state_vec)
    B = state_vec[1]
    φ = state_vec[2]
    γ_e = state_vec[3:11]
    κ_e = state_vec[12:20]
    # Negatives for the B part, because it evolves positively with λ (whereas γ_e and κ_e will reduce in a given time step)
    flow_set = vcat([-λΔt*dyΦdEB(B, φ, γ_e, κ_e)], φ*ε_v_e(λΔt*dyΦdτ(B, φ, γ_e, κ_e)), λΔt*dyΦdτ(B, φ, γ_e, κ_e), λΔt*dyΦdμ(B, φ, γ_e, κ_e))
    # Put a check on the φ part to ensure it doesn't go negative
    if flow_set[2] < 0.0
        flow_set[2] = 0.0
    end
    return flow_set
end


function reduced_stress_rate_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we assume a fully-elastic step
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
    residual = 0. + sqrt(sum(residual_strains.^2))  # Add a zero just for the case where there are no stress-controlled entries
    return residual
end


function elastic_residual_vector_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we assume a fully-elastic step. First extract the known terms from the arguments
    #ε_new = args[1]
    ε_current = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    φ_current = args[5]
    B = args[6]
    #elastic_residual_vector = args[7]
    #elastic_residual_vector = zeros(Float64, (3))
    # Extract the terms that the solver is varying to minimise the residual
    φ_new = state_new_u[1]
    #ε_internal = zeros(Float64, (18))
    ε_new = state_new_u[2:end]
    #ε_internal[.!stress_control_vector] = ε_new[.!stress_control_vector]
    # Calculate the φ part of the residual
    φ_term = φ_new - φ_current - φ_new*(1 - χ(B, φ_new))*(ε_v_e(ε_new) - ε_v_e(ε_current))
    # Calculate the stress and couple-stress part of the residual if it exists
    if sum(stress_control_vector) > 0
        # Calculate the stress residual
        residual_full = ((σ(B, φ_new, ε_new) - σ(B, φ_current, ε_current))/h_step) - σ_dot
        residual_strains = residual_full#[stress_control_vector]
        return vcat(φ_term, residual_strains)
    else
        return [φ_term]
    end
end


function elastic_residual_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we assume a fully-elastic step. First extract the known terms from the arguments
    #ε_new = args[1]
    ε_current = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    φ_current = args[5]
    B = args[6]
    #elastic_residual_vector = args[7]
    # Extract the terms that the solver is varying to minimise the residual
    φ_new = state_new_u[1]
    #ε_new[stress_control_vector] = @view state_new_u[2:end]
    #ε_new = state_new_u[2:end]
    # Calculate the φ part of the residual
    φ_term = φ_new - φ_current# - φ_new*(1 - χ(B, φ_new))*(ε_v_e(ε_new) - ε_v_e(ε_current))
    #println("φ_term = ", φ_term)
    # Calculate the stress and couple-stress part of the residual if it exists
    #if sum(stress_control_vector) > 0
        # Calculate the stress residual
    #    residual_full = ((σ(B, φ_new, ε_new) - σ(B, φ_current, ε_current))/h_step) - σ_dot
    #    residual_strains = residual_full[stress_control_vector]
    #    elastic_residual_vector = vcat(φ_term, residual_strains)
    #else
    elastic_residual_vector = φ_term
    #end
    residual = norm(elastic_residual_vector)
    return residual
end


function elastic_wrapper_function(state_variables, grad, args)
    grad = ForwardDiff.gradient(state_variables -> elastic_residual_function(state_variables, args), state_variables)
    return grad
end


function elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
    # Allocate all strain elastically
    γ_e_new = γ_e + h_step*γ_t_dot
    κ_e_new = κ_e + h_step*κ_t_dot
    ε_e = vcat(γ_e, κ_e)
    ε_e_new = vcat(γ_e_new, κ_e_new)
    # Make a guess for φ via explicit projection 
    ε_v_e_inc = ε_v_e(γ_e_new) - ε_v_e(γ_e)
    println("ε_v_e_inc = ", ε_v_e_inc)
    φ_inc = φ*(1 - χ(B, φ))*ε_v_e_inc
    println("φ_inc = ", φ_inc)
    φ_guess = φ + φ_inc
    println("φ_guess = ", φ_guess)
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
        println("φ_new = ", φ_new)
        ε_e_new[stress_control_vector] = @view state_nl[2:end]
        γ_e_new = ε_e_new[1:9]
        κ_e_new = ε_e_new[10:18]
        γ_e = γ_e_new
        κ_e = κ_e_new
    else
        φ_new = φ_guess
        γ_e = γ_e_new
        κ_e = κ_e_new
    end
    results = vcat([B], [φ_new], γ_e, κ_e)
    readline()
    return results
end


# Write a scalar predictor-corrector that only uses λ and the stress-controlled entries
function minimal_scalar_residual(solver_variables, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    resi_vec = args_vec[5]
    resi_control_vector = args_vec[6]
    # Start with the initial guess forward
    guess_state = trial_state - flow_rates(solver_variables[end]*h_step, current_state)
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
    φ_inc = current_state[2]*(1 - χ(current_state[1], current_state[2]))*ε_v_e_inc
    guess_state[2] = guess_state[2] + φ_inc
    # Now, construct the residual vector
    resi_vec[1:20] = trial_state - guess_state - flow_rates(solver_variables[end]*h_step, guess_state)
    # Append the elastic increment of the solid fraction
    resi_vec[2] = resi_vec[2] + φ_inc
    # Append the yield surface to the residual vector
    resi_vec[21] = 10*y(guess_state[1], guess_state[2], guess_state[3:11], guess_state[12:20])
    # Add this term in because somehow the stress control is lengthening???
    if lastindex(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    residual = sqrt(sum(resi_vec.^2))
    return residual
end


function minimal_scalar_plastic_corrector(trial_state, guess_state, current_state, corrected_state, σ_dot, stress_control_vector, resi_vec, resi_control_vector)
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
    corrected_state[1:20] = trial_state - flow_rates(minimising_state[end]*h_step, current_state)
    # Insert the stress-controlled entries (if they exist)
    if sum(stress_control_vector) > 0
        corrected_state[resi_control_vector] = minimising_state[1:end - 1]
    end
    # Make the elastic porosity rate correction
    first_ε_v_e_inc = ((corrected_state[3] + corrected_state[7] + corrected_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    first_φ_e_inc = corrected_state[2]*(1 - χ(corrected_state[1], corrected_state[2]))*first_ε_v_e_inc
    corrected_state[2] = corrected_state[2] + first_φ_e_inc
    corrected_state[21] = minimising_state[end]
    return corrected_state
end


# Write a function that initialises the system
function initialise_system(ε_crush, p_frac, uniformity, B_nought, φ_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    φ = φ_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    # Work out the ε_v_e that gives the target p_frac
    ε_v_e_target = sqrt(p_frac)*ε_crush
    if uniformity == 1
        γ_e[1] = ε_v_e_target
    elseif uniformity == 2
        γ_e[5] = (1/2)*ε_v_e_target
        γ_e[5] = (1/2)*ε_v_e_target
    elseif uniformity == 3
        γ_e[1] = (1/3)*ε_v_e_target
        γ_e[5] = (1/3)*ε_v_e_target
        γ_e[9] = (1/3)*ε_v_e_target
    else
        ErrorException("Invalid uniformity value, it must be 1, 2 or 3")
    end
    # Set the initial stress rate
    σ_dot = zeros(Float64, (18, 1))
    # Set the initial strain and curvature rates
    γ_t_dot = zeros(Float64, (9, 1))
    κ_t_dot = zeros(Float64, (9, 1))
    # Set the initial stress control vector
    stress_control_vector = falses(18)
    # Now specify some common geotechnical loading types
    if load_type == "constant_volume_shear"
        γ_t_dot[2] = γ_t_dot_applied
        γ_t_dot[4] = γ_t_dot_applied
    elseif load_type == "constant_confining_stress_shear"
        stress_control_vector[1] = true
        γ_t_dot[2] = γ_t_dot_applied
        γ_t_dot[4] = γ_t_dot_applied
    elseif load_type == "biaxial"
        stress_control_vector[5] = true
        γ_t_dot[1] = γ_t_dot_applied
    elseif load_type == "drained_triaxial"
        stress_control_vector[5] = true
        stress_control_vector[9] = true
        γ_t_dot[1] = γ_t_dot_applied
    elseif load_type == "undrained_triaxial"
        γ_t_dot[1] = γ_t_dot_applied
        γ_t_dot[5] = -γ_t_dot_applied/2
        γ_t_dot[9] = -γ_t_dot_applied/2
    elseif load_type == "oedometric"
        γ_t_dot[1] = γ_t_dot_applied
    end
    return B, φ, γ_e, κ_e, σ_dot, γ_t_dot, κ_t_dot, stress_control_vector
end