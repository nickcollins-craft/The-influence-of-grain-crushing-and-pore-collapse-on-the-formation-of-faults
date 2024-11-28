#= This file holds the nonlinear model functions =#
using NLopt
using ForwardDiff
using NonlinearSolve
# Add BenchmarkTools for performance testing
using BenchmarkTools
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
    return [1; 0; 0; 0; 1; 0; 0; 0; 1]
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
    #if flow_set[2] < 0.0
    #    flow_set[2] = 0.0
    #end
    return flow_set
end


# Write the function that returns the scalar residual of the elastic evolution problem
function elastic_residual_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we assume a fully-elastic step. First extract the known terms from the arguments
    ε_current = args[1]
    σ_dot = args[2]
    stress_control_vector = args[3]
    φ_current = args[4]
    B = args[5]
    # Extract the terms that the solver is varying to minimise the residual
    φ_new = state_new_u[1]
    ε_new = state_new_u[2:end]
    # Calculate the φ part of the residual
    φ_term = φ_new - φ_current - φ_new*(1 - χ(B, φ_new))*(ε_v_e(ε_new) - ε_v_e(ε_current))
    # Calculate the stress and couple-stress part of the residual if it exists
    if sum(stress_control_vector) > 0
        # Calculate the stress residual
        residual_full = ((σ(B, φ_new, ε_new) - σ(B, φ_current, ε_current))/h_step) - σ_dot
        # Take only the stress-controlled entries, and norm the stress-rate residual by a stiffness to get a residual with units of strain
        residual_strains = residual_full[stress_control_vector]./(K_bar*(ε_v_e(ε_new)^n_ε))
        elastic_residual_vector = vcat(φ_term, residual_strains)
    else
        elastic_residual_vector = φ_term
    end
    residual = norm(elastic_residual_vector)
    return residual
end


# Write a function that calculates the elastic residual and its gradient, returning the function and modifying the gradient in place
function nlopt_elastic_function(state_variables::Vector, grad::Vector, args)
    if length(grad) > 0
        ForwardDiff.gradient!(grad, state_variables -> elastic_residual_function(state_variables, args), state_variables)
    end
    return elastic_residual_function(state_variables, args)
end


# Write a function that predicts the elastic evolution of the system
function elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
    # Allocate all strain elastically
    γ_e_new = γ_e + h_step*γ_t_dot
    κ_e_new = κ_e + h_step*κ_t_dot
    ε_e = vcat(γ_e, κ_e)
    ε_e_new = vcat(γ_e_new, κ_e_new)
    # Make a guess for φ via explicit projection 
    ε_v_e_inc = ε_v_e(γ_e_new) - ε_v_e(γ_e)
    φ_inc = φ*(1 - χ(B, φ))*ε_v_e_inc
    φ_guess = φ + φ_inc
    # Assemble the vector of arguments that the optimisation function requries
    args_vec = [ε_e, σ_dot, stress_control_vector, φ, B]
    # Check if stress-controlled entries
    #if sum(stress_control_vector) >= 1
    # In this case we need to optimise the stress-controlled entries to match the stress rate
    state_guess = vcat(φ_guess, ε_e_new)[:]
    gradient = zeros(Float64, (19))
    state = zeros(Float64, (19))
    # Solve the function such that the γ_e of the dofs under stress rate control respect that stress rate
    # Declare the optimisation object, the algorithm and tolerance
    opt = Opt(:LD_MMA, 19)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (state, gradient) -> nlopt_elastic_function(state, gradient, args_vec)
    # Get the bounds on the optimisation (Infs for the stress-controlled entries, exact values for the strain-controlled entries and the φ bounds for φ)
    lower_bounds = -Inf*ones(18)
    lower_bounds[.!stress_control_vector] .= ε_e_new[.!stress_control_vector]
    lower_bounds = vcat([φmin(B)], lower_bounds)
    upper_bounds = Inf*ones(18)
    upper_bounds[.!stress_control_vector] .= ε_e_new[.!stress_control_vector]
    upper_bounds = vcat([φMax(B)], upper_bounds)
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    opt.ftol_abs = 1e-11
    # Optimise and get the result
    (minf, state_nl, ret) = optimize(opt, state_guess)
    φ_new = state_nl[1]
    ε_e_new = @view state_nl[2:end]
    γ_e_new = ε_e_new[1:9]
    κ_e_new = ε_e_new[10:18]
    γ_e = γ_e_new
    κ_e = κ_e_new
    #else
    #    """THIS BRANCH HAS NOT BEEN TESTED YET"""
        # In this case we only need to solve for φ
    #    state_guess = [φ_guess]
    #    gradient = zeros(Float64, (1))
    #    state = [0.]
        # Solve the function such that the γ_e of the dofs under stress rate control respect that stress rate
        # Declare the optimisation object, the algorithm and tolerance
    #    opt = Opt(:LD_MMA, 1)
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    #    opt.min_objective = (state, gradient) -> nlopt_elastic_function(state, gradient, args_vec)
        # Get the bounds on the optimisation
    #    opt.lower_bounds = [φmin(B)]
    #    opt.upper_bounds = [φMax(B)]
    #    opt.ftol_abs = 1e-11
        # Optimise and get the result
    #    (minf, state_nl, ret) = optimize(opt, state_guess)
    #    φ_new = state_nl[1]
    #    γ_e = γ_e_new
    #    κ_e = κ_e_new
    #end
    results = vcat([B], [φ_new], γ_e, κ_e)
    return results
end


# Write a function that gives the derivative of the mixed yield surface with respect to the stresses
function dymixdτ(B, φ, γ_e, κ_e)
    dymixdp = -2*(q(B, φ, γ_e, κ_e)^2)/((M^2)*(p(B, φ, γ_e, κ_e)^3))
    dymixdq = 2*q(B, φ, γ_e, κ_e)/((M*p(B, φ, γ_e, κ_e))^2)
    dpdτ = (1/3)*vectorised_I()
    s_dev_val = reshape(s_dev(B, φ, γ_e, κ_e), (3, 3))
    dqdτ = reshape((1/(2*q(B, φ, γ_e, κ_e)))*(h1*s_dev_val + h2*transpose(s_dev_val)), (1, 9))
    dymixdτ_val = dymixdp*dpdτ + dymixdq*dqdτ
    return dymixdτ_val
end


# Write a function that gives the derivative of the mixed yield surface with respect to the couple-stresses
function dymixdμ(B, φ, γ_e, κ_e)
    dymixdq = 2*q(B, φ, γ_e, κ_e)/((M*p(B, φ, γ_e, κ_e))^2)
    m_dev_val = reshape(m_dev(B, φ, γ_e, κ_e), (3, 3))
    dqdμ = reshape((1/(2*q(B, φ, γ_e, κ_e)))*(h3*m_dev_val + h4*transpose(m_dev_val)), (1, 9))
    dymixdμ_val = dymixdq*dqdμ
    return dymixdμ_val
end


# Write a function that gives the derivative of the mixed yield surface with respect to the breakage energy
function dymixdEB(B, φ, γ_e, κ_e)
    dymixdEB_val = ((1 - B)/sqrt(Ec*EB(φ, γ_e, κ_e)))*F(B, φ, γ_e, κ_e)
    return dymixdEB_val
end


# Write a function that gives the derivative of the mixed yield surface with respect to the relative solid fraction
function dymixdχ(B, φ, γ_e, κ_e)
    dymixdχ_val = -2*ζ*F(B, φ, γ_e, κ_e)
    return dymixdχ_val
end


# Write a function that gives the derivative of the mixed yield surface with respect to the breakage
function dymixdB(B, φ, γ_e, κ_e)
    dymixdB = -2*sqrt(EB(φ, γ_e, κ_e)/Ec)*F(B, φ, γ_e, κ_e)
    return dymixdB
end



"""HERE WE WILL DEFINE SOME FUNCTIONS THAT WILL BE USED IN THE CUTTING PLANE ALGORITHM"""
# First, let's write Ψ
function Ψ(state_variables)
    Ψ_val = state_variables[2]^n_φ*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_e(state_variables[3:11])*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_e(state_variables[3:11])*state_variables[12:20])
    return Ψ_val
end


# Then, the first derivatives
function dΨ(state_variables)
    dΨdγ_val = ForwardDiff.gradient(Ψ, state_variables)
    return dΨdγ_val
end


# Then, the second derivatives
function d²Ψ(state_variables)
    d²Ψdγ²_val = ForwardDiff.hessian(Ψ, state_variables)
    return d²Ψdγ²_val
end


# Get τ from the energy potential
function τ_from_Ψ(state_variables)
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ(state_variables[1], state_variables[2]))*dΨ(state_variables)[2]*vectorised_I()
    return τ_val
end


# Get μ from the energy potential
function μ_from_Ψ(state_variables)
    μ_val = dΨ(state_variables)[12:20]
    return μ_val
end


# Write the total stress and couple stress vectors together for convenience
function σ_from_Ψ(state_variables)
    σ_val = vcat(τ_from_Ψ(state_variables), μ_from_Ψ(state_variables))
    return σ_val
end


# Get the breakage energy from the energy potential
function EB_from_Ψ(state_variables)
    EB_val = -1*dΨ(state_variables)[1]
    return EB_val
end


# Now get the derivatives of τ with autodifferentiation
function dτ(state_variables)
    dτdγ_val = ForwardDiff.jacobian(τ_from_Ψ, state_variables)
    return dτdγ_val
end


# Write χ in terms of the state variables vector
function χ_from_state(state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] >= 1.0
        state_variables[1] = 0.9999
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    χ_val = χ(state_variables[1], state_variables[2])
    return χ_val
end


# Now differentiate χ
function dχ(state_variables)
    dχ_val = ForwardDiff.gradient(χ_from_state, state_variables)
    return dχ_val
end


# Write a function that returns A_τ
function A_τ(state_variables)
    dτ_val = dτ(state_variables)
    A_τ_val = dymixdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])*(-(dτ_val[1:9, 3:11] + transpose(dτ_val[1:9, 2]*(1 - χ(state_variables[1], state_variables[2]))*state_variables[2]*vectorised_I()))*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) - dτ_val[1:9, 12:20]*dyΦdμ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) + dτ_val[1:9, 1]*dyΦdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]))
    return A_τ_val[1]
end


# Write a function that returs A_μ
function A_μ(state_variables)
    dμ_val = d²Ψ(state_variables)[12:20, 1:20]
    A_μ_val = dymixdμ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])*(-(dμ_val[1:9, 3:11] + transpose(dμ_val[1:9, 2]*(1 - χ(state_variables[1], state_variables[2]))*state_variables[2]*vectorised_I()))*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) - dμ_val[1:9, 12:20]*dyΦdμ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) + dμ_val[1:9, 1]*dyΦdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]))
    return A_μ_val[1]
end


# Write a function that returns A_EB
function A_EB(state_variables)
    dEB_val = d²Ψ(state_variables)[1, 1:20]
    A_EB_val = dymixdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])*(-transpose(dEB_val[3:11] + transpose(dEB_val[2]*(1 - χ(state_variables[1], state_variables[2]))*state_variables[2]*vectorised_I()))*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) - [transpose(dEB_val[12:20])*dyΦdμ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])])
    return A_EB_val[1]
end


# Write a function that retunrs A_χ
function A_χ(state_variables)
    dχ_val = dχ(state_variables)
    A_χ_val = dymixdχ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])*(-(dχ_val[2]*(1 - χ_from_state(state_variables))*state_variables[2]*vectorised_I() + dχ_val[2]*state_variables[2]*vectorised_I())*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]) + [dχ_val[1]*dyΦdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])])
    return A_χ_val[1]
end


# Write a function that retunrs A_B
function A_B(state_variables)
    A_B_val = dymixdB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])*(-dyΦdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]))
    return A_B_val
end


# Write the cutting-plane algorithm, assuming all entries are strain-controlled
function cutting_plane_algorithm(trial_state, max_iterations)
    # The first step is to set the initial state to the trial state
    state_variables = trial_state
    # Now we need to set the initial value of the yield surface
    y_val = y(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])
    # Set the iteration counter to 0
    iteration_counter = 0
    # Now loop until the yield surface is less than 0, so long as we haven't exceeded the maximum number of iterations
    while y_val >= 0. && iteration_counter <= max_iterations
        # Get the value of λΔt
        λΔt = -y_val/(A_τ(state_variables) + A_μ(state_variables) + A_EB(state_variables) + A_χ(state_variables) + A_B(state_variables))
        # Update the state variables
        B_new = state_variables[1] + λΔt*dyΦdEB(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])
        φ_new = state_variables[2] - λΔt*state_variables[2]*χ(state_variables[1], state_variables[2])*(vectorised_I()*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20]))[1]
        γ_e_new = state_variables[3:11] - λΔt*dyΦdτ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])
        κ_e_new = state_variables[12:20] - λΔt*dyΦdμ(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])
        # Replace the state variables with the new values
        state_variables[1] = B_new
        state_variables[2] = φ_new
        state_variables[3:11] = γ_e_new
        state_variables[12:20] = κ_e_new
        # Update the value of the yield surface
        y_val = y(state_variables[1], state_variables[2], state_variables[3:11], state_variables[12:20])
        # Increment the iteration counter
        iteration_counter += 1
    end
    # If the iteration counter was exceeded, return a failure
    if iteration_counter > max_iterations
        success = false
    else
        success = true
    end
    return state_variables, success
end


# Write a function that returns the residual of the stress-rate controlled entries
function stress_rate_residual_function(new_state_variables, current_state_variables, stress_control_vector, σ_dot)
    # Calculate the residual vector of the stresses
    σ_residual_full = σ_from_Ψ(new_state_variables) - σ_from_Ψ(current_state_variables) - h_step*σ_dot
    # Get the norm of the stress-controlled entries
    residual = norm(σ_residual_full[stress_control_vector])
    return residual
end


# Combine the cutting-plane algorithm with the stress-rate residual function to get a function to minimise
function function_to_minimise(stress_controlled_entries, trial_state, current_state, max_iterations, stress_control_vector, σ_dot)
    # Replace the stress-controlled entries of the trial state with the stress-controlled entries that are being optimised
    trial_state[vcat(false, false, stress_control_vector)] = stress_controlled_entries
    # Now, run the cutting-plane algorithm
    new_state_variables, success = cutting_plane_algorithm(trial_state, max_iterations)
    # Then calculate the stress rate residual
    residual = stress_rate_residual_function(new_state_variables, current_state, stress_control_vector, σ_dot)
    return residual
end


# Write a wrapper function to make the cutting-plane algorithm work in the case of stress-controlled entries
function cutting_plane_wrapper_function(trial_state, current_state, max_iterations, stress_control_vector, σ_dot)
    # Define the function to minimise
    function_to_minimise_wrapper = stress_controlled_entries -> function_to_minimise(stress_controlled_entries, trial_state, current_state, max_iterations, stress_control_vector, σ_dot)
    initial_guess = current_state[vcat(false, false, stress_control_vector)]
    # Now run the optimisation
    opt = Opt(:LD_MMA, sum(stress_control_vector))
    opt.min_objective = function_to_minimise_wrapper
    opt.lower_bounds = -Inf*ones(sum(stress_control_vector))
    opt.upper_bounds = Inf*ones(sum(stress_control_vector))
    opt.ftol_abs = 1e-11
    (minf, state_nl, ret) = optimize(opt, initial_guess)
    # Take the optimised stress-controlled entries and replace them in the trial state, then run the cutting-plane algorithm to get the final state
    trial_state[vcat(false, false, stress_control_vector)] = state_nl
    final_state, success = cutting_plane_algorithm(trial_state, max_iterations)
    return final_state, success
end


# Define some functions that will be used in the fully implicit return map
function F_from_state(state_variables)
    # Protect from nonsenical B values
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    # Protect from nonsensical EB values
    if EB_from_Ψ(state_variables) < 0.0
        EB_use = Inf
    elseif EB_from_Ψ(state_variables) == NaN
        EB_use = Inf
    else
        EB_use = EB_from_Ψ(state_variables)
    end
    F = sqrt(EB_use/Ec)*(1 - state_variables[1]) - ζ*χ_from_state(state_variables)
    return F
end


function ω_from_state(state_variables)
    ω = (π/2)*(1 - χ_from_state(state_variables)*Heaviside(F_from_state(state_variables)))
    return ω
end


function p_from_state(state_variables)
    p_val = (1/3)*(τ_from_Ψ(state_variables)[1] + τ_from_Ψ(state_variables)[5] + τ_from_Ψ(state_variables)[9])
    return p_val
end


function μ_p_from_state(state_variables)
    μ_p_val = (1/3)*(μ_from_Ψ(state_variables)[1] + μ_from_Ψ(state_variables)[5] + μ_from_Ψ(state_variables)[9])
    return μ_p_val
end


function s_from_state(state_variables)
    s_dev_val = reshape(τ_from_Ψ(state_variables) - reshape(p_from_state(state_variables)*vectorised_I(), (9, 1)), (3, 3))
    return s_dev_val
end


function m_from_state(state_variables)
    m_dev_val = reshape(μ_from_Ψ(state_variables) - μ_p_from_state(state_variables)*vectorised_I(), (3, 3))
    return m_dev_val
end


function q_from_state(state_variables)
    s_part = s_from_state(state_variables)
    m_part = m_from_state(state_variables)
    q_val = sqrt(h1*dot(s_part, s_part) + h2*dot(s_part, transpose(s_part)) + (1/l_e(state_variables[1]))^2*(h3*dot(m_part, m_part) + h4*dot(m_part, transpose(m_part))))
    return q_val
end


function y_from_state(state_variables)
    y_val = (F_from_state(state_variables))^2 + (q_from_state(state_variables)/(M*p_from_state(state_variables)))^2 - 1
    return y_val
end


function dyΦdEB_from_state(state_variables)
    # Protect from nonsensical EB values
    if EB_from_Ψ(state_variables) < 0.0
        EB_use = Inf
    elseif EB_from_Ψ(state_variables) == NaN
        EB_use = Inf
    else
        EB_use = EB_from_Ψ(state_variables)
    end
    dyΦdEB_val = Mac(F_from_state(state_variables))*(2*(1 - state_variables[1])/sqrt(EB_use*Ec))*(cos(ω_from_state(state_variables))^2)
    return dyΦdEB_val
end


function dyΦdτ_from_state(state_variables)
    # Protect from nonsensical EB values
    if EB_from_Ψ(state_variables) < 0.0
        EB_use = Inf
    elseif EB_from_Ψ(state_variables) == NaN
        EB_use = Inf
    else
        EB_use = EB_from_Ψ(state_variables)
    end
    dyΦdτ_val = F_from_state(state_variables)*(2*(1 - state_variables[1])/(3*p_from_state(state_variables)))*sqrt(EB_use/Ec)*(sin(ω_from_state(state_variables))^2)*vectorised_I() + (2/((M*p_from_state(state_variables))^2))*reshape(h1*s_from_state(state_variables) + h2*transpose(s_from_state(state_variables)), (9))
    return dyΦdτ_val
end


function dyΦdμ_from_state(state_variables)
    dyΦdμ_val = (2/((l_e(state_variables[1])*M*p_from_state(state_variables))^2))*reshape(h3*m_from_state(state_variables) + h4*transpose(m_from_state(state_variables)), (9))
    return dyΦdμ_val
end


function volumetric_part_of_plastic_flow(state_variables)
    φ_part = dyΦdτ_from_state(state_variables)[1] + dyΦdτ_from_state(state_variables)[5] + dyΦdτ_from_state(state_variables)[9]
    return φ_part
end


function φ_elastic_evolution_func(new_φ, arguments)
    # First part of the arguments is the new state variables, second part is the current state variables
    new_φ = new_φ*(1 - χ_from_state([arguments[1][1], new_φ]))*(ε_v_e(arguments[1][3:11]) - ε_v_e(arguments[2][3:11]))
    return new_φ
end


function elastic_prediction(new_state_variables, current_state_variables, ε_t_dot)
    # The breakage doesn't change during an elastic step
    new_state_variables[1] = current_state_variables[1]
    # The strains and curvatures evolve elastically straighforwardly
    new_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # The plastic multiplier is identically zero during elastic evolution
    new_state_variables[21] = 0.0
    # Initialise a guess for the new φ based on its current value
    new_φ = current_state_variables[2]
    # Run a root-finding algorithm to get the new φ by solving the elastic porosity evolution equation
    prob = NonlinearProblem(φ_elastic_evolution_func, new_φ, [new_state_variables, current_state_variables])
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))))
    # Replace the φ in the new state variables
    new_state_variables[2] = sol.u
    return new_state_variables
end


# Write a function that evaluates the residual of the fully implicit problem in-place
function inplace_implicit_return_map_residual!(residual, new_state, trial_state)
    residual[1] = new_state[1] - trial_state[1] - h_step*new_state[21]*dyΦdEB_from_state(new_state)
    residual[2] = new_state[2] - trial_state[2] - h_step*new_state[21]*new_state[2]*χ(new_state[1], new_state[2])*volumetric_part_of_plastic_flow(new_state)
    residual[3:11] = new_state[3:11] - trial_state[3:11] + h_step*new_state[21]*dyΦdτ_from_state(new_state)
    residual[12:20] = new_state[12:20] - trial_state[12:20] + h_step*new_state[21]*dyΦdμ_from_state(new_state)
    residual[21] = y_from_state(new_state)
    return nothing
end


# Write a function that returns the solution from the fully implicit problem
function implicit_return_map(new_state, trial_state)
    # Set the initial state to the trial state, but with λ = 1
    new_state[1:20] = trial_state[1:20]
    new_state[21] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual!, new_state, trial_state)
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))))
    return sol.u
end


# Write the one-step predictor-corrector algorithm
function one_step_predictor_corrector(new_state_variables, current_state_variables, ε_t_dot)
    # First, predict the elastic evolution
    trial_state_variables = elastic_prediction(new_state_variables, current_state_variables, ε_t_dot)
    # Check the yield surface
    if y_from_state(trial_state_variables) < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables = trial_state_variables
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        new_state_variables = implicit_return_map(new_state_variables, trial_state_variables)
    end
    return new_state_variables
end


# Write a function that returns a residual of the stress-controlled entries after the fully implicit return map
function implicit_return_map_stress_residual(stress_entries, new_state, current_state, ε_t_dot, stress_control_vector, σ_dot)
    # Insert the stress-controlled entries into the ε_t_dot vector
    ε_t_dot[stress_control_vector] = stress_entries
    # Run the predictor-corrector algorithm
    new_state = one_step_predictor_corrector(new_state, current_state, ε_t_dot)
    # Calculate the stress rate residual
    σ_residual_full = σ_from_Ψ(new_state) - σ_from_Ψ(current_state) - h_step*σ_dot
    # Get the norm of the stress-controlled entries
    residual = norm(σ_residual_full[stress_control_vector])
    return residual
end


# Write a function that can be used for stress-control. 
function implicit_return_map_stress_control_wrapper_function(new_state, current_state, ε_t_dot, stress_control_vector, σ_dot)
    if sum(stress_control_vector) == 0
        # If the stress control vector is all false, we can directly apply the one-step predictor-corrector algorithm
        new_state = one_step_predictor_corrector(new_state, current_state, ε_t_dot)
    else
        # In the case of stress control, we need to use optimisation to find the strain rates thtat satisfy the stress rate
        # The initial guess is simply the current values of the stress-controlled entries
        initial_guess = ε_t_dot[stress_control_vector]
        # Now run the optimisation
        opt = Opt(:LN_NELDERMEAD, sum(stress_control_vector))
        # Define the function to minimise
        opt.min_objective = (stress_entries, grad) -> implicit_return_map_stress_residual(stress_entries, new_state, current_state, ε_t_dot, stress_control_vector, σ_dot)
        opt.ftol_abs = 1e-11
        # Do some printing beforehand
        println("ε_t_dot (before optimisation): ", ε_t_dot)
        println("new_state (before optimisation): ", new_state)
        (minf, optimal_ε_t, ret) = optimize(opt, initial_guess)
        # Print the optimal ε_t
        println("optimal_ε_t: ", optimal_ε_t)
        println("ε_t_dot (after optimisation but no replacement): ", ε_t_dot)
        println("new_state (after optimisation but no replacement): ", new_state)
        readline()
    end
    return nothing
end


# Write a function that returns the scalar residual of the plastic evolution problem
function plastic_residual_function(state_new_u, args)
    # Extract the known terms from the arguments
    current_state = args[1]
    σ_dot = args[2]
    ε_t_dot = args[3]
    stress_control_vector = args[4]
    residual_weights = args[5]
    # Extract the terms that the solver is varying to minimise the residual
    B_new = state_new_u[1]
    φ_new = state_new_u[2]
    ε_new = state_new_u[3:20]
    λ = state_new_u[end]
    # Extract the known terms from the current state
    B_current = current_state[1]
    φ_current = current_state[2]
    ε_current = current_state[3:20]
    # Get the elastic part of the variable evolution
    elastic_inc = vcat([0.], [φ_new - φ_current - φ_new*(1 - χ(B_new, φ_new))*(ε_v_e(ε_new) - ε_v_e(ε_current))], h_step*ε_t_dot)
    # Calculate the residual assuming full strain control
    residual_vector = state_new_u[1:20] .- current_state .- elastic_inc .- flow_rates(h_step*λ, state_new_u[1:20])
    # Now replace any stress-controlled entries with the stress rate residuals
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state
        σ_residual_full = ((σ(B_new, φ_new, ε_new) - σ(B_current, φ_current, ε_current))/h_step) - σ_dot
        # Take only the stress-controlled entries, and norm the stress-rate residual by a stiffness to get a residual with units of strain
        residual_strains = σ_residual_full[stress_control_vector]./(K_bar*(ε_v_e(ε_new)^n_ε))
        # Replace the stress controlled entries of the residual vector with the stress residuals
        residual_vector[vcat(false, false, stress_control_vector)] = residual_strains
    end
    # Append the value of the yield surface to the residual vector
    residual_vector = vcat(residual_vector, y(B_new, φ_new, ε_new[1:9], ε_new[10:18]))
    # Multiply the residual vector by the weights
    residual_vector = residual_vector.*residual_weights
    # Norm and return the residual
    residual = norm(residual_vector)
    return residual 
end


# Write a function that calculates the plastic residual and its gradient, returning the function and modifying the gradient in place
function nlopt_plastic_function(state_variables::Vector, grad::Vector, args)
    if length(grad) > 0
        ForwardDiff.gradient!(grad, state_variables -> plastic_residual_function(state_variables, args), state_variables)
    end
    return plastic_residual_function(state_variables, args)
end


# Write a function that predicts the plastic evolution of the system
function plastic_predictor(current_state, trial_state, σ_dot, ε_t_dot, stress_control_vector, residual_weights, plastic_residual_stress_control_vector, plastic_lower_bounds_vector, plastic_upper_bounds_vector)
    # Assemble the arguments that the optimisation function requries
    args = (current_state, σ_dot, ε_t_dot, stress_control_vector, residual_weights)
    # In initialise the gradient and state vectors
    gradient = zeros(Float64, (21))
    state = zeros(Float64, (21))
    # Declare the optimisation object, the algorithm and tolerance
    opt = Opt(:LD_LBFGS, 21)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (state, gradient) -> nlopt_plastic_function(state, gradient, args)
    # Get the bounds on the optimisation
    # Start with the current state as the lower bounds and the trial state as the upper bounds
    plastic_lower_bounds_vector[1:20] = current_state[:]
    plastic_upper_bounds_vector[1:20] = trial_state[:]
    # The stress-controlled entries are unbounded, so we need to replace them with +/- Inf
    plastic_lower_bounds_vector[plastic_residual_stress_control_vector] .= -Inf*ones(sum(stress_control_vector))
    plastic_upper_bounds_vector[plastic_residual_stress_control_vector] .= Inf*ones(sum(stress_control_vector))
    # The lower bound on φ is the minimum value with the current B, the upper bound of B and φ is 1.0
    plastic_lower_bounds_vector[2] = φmin(B)
    plastic_upper_bounds_vector[1] = 1.0
    plastic_upper_bounds_vector[2] = 1.0
    # The lower bound on λ is 0.0, the upper bound is Inf
    plastic_lower_bounds_vector[end] = 0.0
    plastic_upper_bounds_vector[end] = Inf
    opt.lower_bounds = plastic_lower_bounds_vector
    opt.upper_bounds = plastic_upper_bounds_vector
    opt.ftol_abs = 1e-7
    # Initialise the state guess with the trial state
    state_guess = vcat(trial_state, [1.0])
    # Optimise and get the result (and return it directly)
    (minf, state_nl, ret) = optimize(opt, state_guess)
    println("The optimisation result is: ", minf)
    println("state_nl is: ", state_nl)
    println("ret is: ", ret)
    #readline()
    return state_nl
end


# Write a function that returns the scalar residual of the plastic evolution problem, assuming that only λ, φ and the stress-controlled entries are varied
function minimal_plastic_residual_function(state_new_u, args)
    # Extract the known terms from the arguments
    current_state = args[1]
    trial_state = args[2]
    σ_dot = args[3]
    ε_t_dot = args[4]
    stress_control_vector = args[5]
    residual_weights = args[6]
    state_stress_control_vector = vcat(false, false, stress_control_vector)
    # Extract the terms that the solver is varying to minimise the residual
    φ_new = state_new_u[1]
    ε_new_stress_controlled = state_new_u[2:end - 1]
    λ = state_new_u[end]
    # Extract the known terms from the current state
    B_current = current_state[1]
    φ_current = current_state[2]
    ε_current = current_state[3:20]
    # Initiliase a guess for the strain-controlled part of the state and B
    state_new = trial_state[:]
    state_new[state_stress_control_vector] = ε_new_stress_controlled
    state_new[2] = φ_new
    state_new[1] = state_new[1] + h_step*λ*dyΦdEB(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
    state_new[3:11] = state_new[3:11] - h_step*λ*dyΦdτ(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
    state_new[12:20] = state_new[12:20] - h_step*λ*dyΦdμ(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
    # Get an error measure that will let us know when the strain-controlled entries have converged
    error_measure = 10.0
    # Enter into a loop to converge the values of the strain-controlled entries
    loop_index = 0
    while error_measure > 1e-6
        # Store the old values of the strain-controlled entries
        ε_old = state_new[3:end]
        # Calculate the new values of the strain-controlled entries
        state_new[1] = trial_state[1] + h_step*λ*dyΦdEB(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
        state_new[3:11] = trial_state[3:11] - h_step*λ*dyΦdτ(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
        state_new[12:20] = trial_state[12:end] - h_step*λ*dyΦdμ(state_new[1], state_new[2], state_new[3:11], state_new[12:20])
        # Reimpose the values passed by the optimisation function
        state_new[2] = φ_new
        state_new[state_stress_control_vector] .= ε_new_stress_controlled
        # Calculate the error measure
        error_measure = norm(state_new[3:end] - ε_old)
        println("loop_index is: ", loop_index)
        println("error_measure is: ", error_measure)
        println("state_new is: ", state_new)
        readline()
        loop_index += 1
    end
    # Get the elastic part of the variable evolution
    elastic_inc = vcat([0.], [φ_new - φ_current - φ_new*(1 - χ(state_new[1], φ_new))*(ε_v_e(state_new[3:11]) - ε_v_e(ε_current))], h_step*ε_t_dot)
    # Calculate the residual assuming full strain control
    residual_vector = state_new[1:20] .- current_state .- elastic_inc .- flow_rates(h_step*λ, state_new[1:20])
    # Now replace any stress-controlled entries with the stress rate residuals
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state
        σ_residual_full = ((σ(state_new[1], φ_new, state_new[3:20]) - σ(B_current, φ_current, ε_current))/h_step) - σ_dot
        # Take only the stress-controlled entries, and norm the stress-rate residual by a stiffness to get a residual with units of strain
        residual_strains = σ_residual_full[stress_control_vector]./(K_bar*(ε_v_e(state_new[3:11])^n_ε))
        # Replace the stress controlled entries of the residual vector with the stress residuals
        residual_vector[vcat(false, false, stress_control_vector)] = residual_strains
    end
    # Append the value of the yield surface to the residual vector
    residual_vector = vcat(residual_vector, y(state_new[1], φ_new, state_new[3:11], state_new[12:20]))
    # Multiply the residual vector by the weights
    residual_vector = residual_vector.*residual_weights
    # Norm and return the residual
    residual = norm(residual_vector)
    return residual 
end


# Write a function that calculates the plastic residual and its gradient, returning the function and modifying the gradient in place
function nlopt_minimal_plastic_function(state_variables::Vector, grad::Vector, args)
    if length(grad) > 0
        ForwardDiff.gradient!(grad, state_variables -> minimal_plastic_residual_function(state_variables, args), state_variables)
    end
    return minimal_plastic_residual_function(state_variables, args)
end


# Write a function that only uses λ, φ and the stress-controlled entries to calculate the plastic residual
function minimal_plastic_predictor(current_state, trial_state, σ_dot, ε_t_dot, stress_control_vector, residual_weights, plastic_residual_stress_control_vector, plastic_lower_bounds_vector, plastic_upper_bounds_vector)
    # Assemble the arguments that the optimisation function requries
    args = (current_state, σ_dot, ε_t_dot, stress_control_vector, residual_weights)
    # In initialise the gradient and state vectors
    gradient = zeros(Float64, (2 + sum(stress_control_vector)))
    state = zeros(Float64, (2 + sum(stress_control_vector)))
    # Declare the optimisation object, the algorithm and tolerance
    opt = Opt(:LD_LBFGS, 2 + sum(stress_control_vector))
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
    opt.min_objective = (state, gradient) -> nlopt_minimal_plastic_function(state, gradient, args)
    # Get the bounds on the optimisation
    # Start with the current state as the lower bounds and the trial state as the upper bounds
    plastic_lower_bounds_vector[1:20] = zeros(Float64, (2 + sum(stress_control_vector)))
    plastic_upper_bounds_vector[1:20] = ones(Float64, (2 + sum(stress_control_vector)))
    # The stress-controlled entries are unbounded, so we need to replace them with +/- Inf
    plastic_lower_bounds_vector[plastic_residual_stress_control_vector] .= -Inf*ones(sum(stress_control_vector))
    plastic_upper_bounds_vector[plastic_residual_stress_control_vector] .= Inf*ones(sum(stress_control_vector))
    # The lower bound on φ is the minimum value with the current B, the upper bound of B and φ is 1.0
    plastic_lower_bounds_vector[2] = φmin(B)
    plastic_upper_bounds_vector[1] = 1.0
    plastic_upper_bounds_vector[2] = 1.0
    # The lower bound on λ is 0.0, the upper bound is Inf
    plastic_lower_bounds_vector[end] = 0.0
    plastic_upper_bounds_vector[end] = Inf
    opt.lower_bounds = plastic_lower_bounds_vector
    opt.upper_bounds = plastic_upper_bounds_vector
    opt.ftol_abs = 1e-7
    # Initialise the state guess with the trial state
    state_guess = vcat(trial_state, [1.0])
    # Optimise and get the result (and return it directly)
    (minf, state_nl, ret) = optimize(opt, state_guess)
    println("The optimisation result is: ", minf)
    println("state_nl is: ", state_nl)
    println("ret is: ", ret)
    #readline()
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