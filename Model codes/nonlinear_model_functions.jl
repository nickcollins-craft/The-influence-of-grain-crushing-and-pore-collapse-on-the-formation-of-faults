#= This file holds the nonlinear model functions. The state variables are defined by [γ_e, κ_e, ρ, φ, B] i.e. the first 9 entries are the elastic strains, the second nine are the elastic curvatures, followed by the density, the solid fraction and the breakage index =#
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
using NLopt
include("nonlinear_material_parameters_2.jl")

# ----------------------------------------------------------------------------------------------- #
# ---------------------- We start with some generic mathematical functions ---------------------- #
# ----------------------------------------------------------------------------------------------- #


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


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Now the constant part of the stiffnesses ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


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


# ----------------------------------------------------------------------------------------------- #
# ------------------- Now the very basic functions that act on the state ------------------------ #
# ----------------------------------------------------------------------------------------------- #


# Volumetric strain function
function ε_v_e(state_variables)
    ε_v = state_variables[1] + state_variables[5] + state_variables[9]
    return ε_v
end


# Strain hat function
function ε_hat(state_variables)
    # First get the elastic volumetric strain
    ε_v = ε_v_e(state_variables)
    # Now apply the hat function
    if ε_v <= 0.0
        ε_hat_val = 1.0
    else
        ε_hat_val = ε_v^n_ε
    end
    return ε_hat_val
end


# Potential energy function
function Ψ(state_variables)
    Ψ_val = ((state_variables[19]/ρ_s_star)^n_φ)*ε_hat(state_variables)*(0.5*(1 - θ_γ*state_variables[21])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[21])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Get τ from the energy potential
function τ_e!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Get η from the energy potential
function η!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = dΨ_val[19]
end

# Get the thermodynamic pressure from the energy potential
function p_t!(kinetic_variables, state_variables)
    kinetic_variables[20] = state_variables[19]*kinetic_variables[19] - Ψ(state_variables)
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[21] = -1*dΨ_val[21]
    # Put protection against nonsensical values
    if kinetic_variables[21] < 0.0
        kinetic_variables[21] = 0.0
    elseif kinetic_variables[21] == NaN
        kinetic_variables[21] = 0.0
    end
end


# Get the total stress
function τ!(kinetic_variables)
    kinetic_variables[22:30] = kinetic_variables[1:9] + kinetic_variables[20]*vectorised_I()
end


# Get the elastic mean stress
function p_e!(kinetic_variables)
    kinetic_variables[31] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Get the elastic deviatoric stress
function s_e!(kinetic_variables)
    kinetic_variables[32:40] = kinetic_variables[1:9] - kinetic_variables[31]*vectorised_I()
end


# Get the mean couple stress
function μ_p!(kinetic_variables)
    kinetic_variables[41] = (1/3)*(kinetic_variables[10] + kinetic_variables[14] + kinetic_variables[18])
end


# Get the deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[42:50] = kinetic_variables[10:19] - kinetic_variables[41]*vectorised_I()
end


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[51] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[21])
end


function q!(kinetic_variables)
    kinetic_variables[52] = NaNMath.sqrt(h1*dot(kinetic_variables[32:40], kinetic_variables[32:40]) + h2*dot(kinetic_variables[32:40], kinetic_variables[32:40][transpose_9x1]) + (1/kinetic_variables[51]^2)*(h3*dot(kinetic_variables[42:50], kinetic_variables[42:50]) + h4*dot(kinetic_variables[42:50], kinetic_variables[42:50][transpose_9x1])))
end


# Minimum solid fraction
function φmin!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[53] = 1 - α_lower*((1 - state_variables[21])^l_index)*exp(-l_index*state_variables[21])
end


# Maximum solid fraction
function φMax!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[54] = 1 - α_upper*((1 - state_variables[21])^u_index)*exp(-u_index*state_variables[21])
end


# Relative solid fraction
function χ!(kinetic_variables, state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[21] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        kinetic_variables[55] = 1
    else
        kinetic_variables[55] = (state_variables[20] - kinetic_variables[53])/(kinetic_variables[54] - kinetic_variables[53])
    end
    # Also protect against nonsensical values that may arise from accumulation of numerical errors
    if kinetic_variables[55] < 0.0
        kinetic_variables[55] = 0.0
    elseif kinetic_variables[55] > 1.0
        kinetic_variables[55] = 1.0
    end
end


# State locator function
function F!(kinetic_variables, state_variables)
    # Protect from nonsenical B values
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[56] = NaNMath.sqrt(kinetic_variables[21]/Ec)*(1 - state_variables[21]) - ζ*kinetic_variables[55]
end


# Yield surface
"""ATTENTION I MAY NEED TO COME BACK TO THIS ONE"""
function y!(kinetic_variables, state_variables)
    kinetic_variables[57] = kinetic_variables[56]^2 + (kinetic_variables[52]/(M*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
end


function ω!(kinetic_variables, state_variables)
    kinetic_variables[58] = (π/2)*(1 - kinetic_variables[55]*Heaviside(kinetic_variables[56]))
end

"""UP TO HERE"""
function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[48] = Mac(kinetic_variables[45])*(2*(1 - state_variables[100])/NaNMath.sqrt(kinetic_variables[5]*Ec))*(cos(kinetic_variables[47])^2)
end


function dyΦdτ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[49:57] = (kinetic_variables[45] - NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[100])*(state_variables[200]/kinetic_variables[24])*dΨ_val[2])*(2*(1 - state_variables[100])/(3*kinetic_variables[24]))*NaNMath.sqrt(kinetic_variables[5]/Ec)*(sin(kinetic_variables[47])^2)*vectorised_I() + (2/((M*kinetic_variables[24] + state_variables[200]*(1 - state_variables[100])*c)^2))*(h1*kinetic_variables[25:33] + h2*kinetic_variables[25:33][transpose_9x1])
end


function dyΦdμ!(kinetic_variables, state_variables)
    kinetic_variables[58:66] = (2/((kinetic_variables[1]*(M*kinetic_variables[24] + state_variables[200]*(1 - state_variables[100])*c))^2))*(h3*kinetic_variables[35:43] + h4*kinetic_variables[35:43][transpose_9x1])
end


function volumetric_part_of_plastic_flow!(kinetic_variables)
    kinetic_variables[67] = kinetic_variables[49] + kinetic_variables[53] + kinetic_variables[57]
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # We start by updating the internal length scale, the minimum and maximum solid fractions, and the relative solid fraction
    l_e!(kinetic_variables, state_variables)
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    χ!(kinetic_variables, state_variables)
    # Entry 5 is the breakage energy, entries 6:15 are the stress components and entries 16:23 are the couple stress components
    EB!(kinetic_variables, dΨ_val)
    τ!(kinetic_variables, dΨ_val, state_variables)
    μ!(kinetic_variables, dΨ_val)
    # Then, the mean stress is entry 24, and the deviatoric stress is entries 25:33
    p!(kinetic_variables)
    s!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 34, and the deviatoric couple-stress is entries 35:43
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The second deviatoric stress invariant is entry 44
    q!(kinetic_variables)
    # Then, F, y and ω are entries 45, 46 and 47, respectively
    F!(kinetic_variables, state_variables)
    y!(kinetic_variables, dΨ_val, state_variables)
    ω!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with B_dot in entry 48, γ_p_dot in entries 49:57 and κ_p_dot in entries 58:66. The volumetric part of γ_p_dot is in entry 67
    dyΦdEB!(kinetic_variables, state_variables)
    dyΦdτ!(kinetic_variables, dΨ_val, state_variables)
    dyΦdμ!(kinetic_variables, state_variables)
    volumetric_part_of_plastic_flow!(kinetic_variables)
end


# Write the function that calculates the tortuosity as a function of the solid fraction
function tortuosity(state_variables)
    # In principal this should have a coefficient in front of it, but this will be absorbed when we calculate the relative permeability
    tortuosity_val = (1 - state_variables[200])^(-5)
    return tortuosity_val
end


# Get the harmonic mean of the current grain size distribution
function d_H(state_variables)
    d_H_val = ((1 - state_variables[100])*(1/dmax) + state_variables[100]*(1/d_Hu))^(-1)
    return d_H_val
end


# Now get the permeability ratio as a function of the tortuosity and the harmonic mean grain size
function permeability_ratio(state_variables)
    permeability_ratio_val = ((((1 - state_variables[200])^3)*(T_nought^2))/(((1 - φ_nought)^3)*(tortuosity(state_variables)^2)))*(d_H(state_variables)/dmax)^2
    return permeability_ratio_val
end


# ----------------------------------------------------------------------------------------------- #
# ----------------- Now the functions that implement the return mapping ------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:20] = current_state_variables[1:20]
    trial_state_variables[21] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # If the increment of volumetric strain is zero, then the solid fraction is constant (we use a small numeric value for consistency with libplast code)
    if abs(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]) <= 1e-12
        trial_state_variables[200] = current_state_variables[200]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        quad_a = h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9])
        quad_b = (1 - h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]))*kinetic_variables[3] - kinetic_variables[2]
        quad_c = -1*(kinetic_variables[3] - kinetic_variables[2])*current_state_variables[200]
        trial_state_variables[200] = (-1*quad_b + NaNMath.sqrt(quad_b^2 - 4*quad_a*quad_c))/(2*quad_a)
         # Protect against nonsensical values
         if trial_state_variables[200] < kinetic_variables[2]
            trial_state_variables[200] = kinetic_variables[2]
        elseif trial_state_variables[200] > kinetic_variables[3]
            trial_state_variables[200] = kinetic_variables[3]
        elseif isnan(trial_state_variables[200])
            trial_state_variables[200] = current_state_variables[200]
        end
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place when all elements are under strain control
function inplace_implicit_return_map_residual_strain_control!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables))
    # Protect against NaN values breaking the system
    new_state_variables[isnan.(new_state_variables)] = trial_state_variables[isnan.(new_state_variables)]
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    new_kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state
    residual[1] = new_state_variables[100] - trial_state_variables[100] - h_step*new_state_variables[21]*kinetic_variables_from_preallocation[48]
    residual[2] = new_state_variables[200] - trial_state_variables[200] - h_step*new_state_variables[21]*new_state_variables[200]*kinetic_variables_from_preallocation[4]*kinetic_variables_from_preallocation[67]
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[49:57]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[58:66]
    residual[21] = kinetic_variables_from_preallocation[46]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all elements are under strain control
function implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:20] = trial_state[1:20]
    new_state_variables[21] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual_strain_control!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when all elements are under strain control
function one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    # First, predict the elastic evolution
    elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[46] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
        else
            println("plastic solution retcode is ", plastic_solution.retcode)
            ErrorException("retcode is not Success, terminating")
        end
    end
    return new_state_variables
end


# Try writing a function that will be passed to an optimisation solver
function elastic_prediction_stress_control_residual!(generalised_strain_guess, gradient, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Protect against NaN values breaking the system
    if any(isnan.(generalised_strain_guess))
        residual_norm = Inf
    else
        # Read the unknown generalised strain guess into the trial state variables
        trial_state_variables[extended_stress_control_vector] = generalised_strain_guess
        # Get the increment of volumetric strain
        Δε_v = h_step*(trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])
        if abs(Δε_v) <= 1e-12
            trial_state_variables[200] = current_state_variables[200]
        else
            # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
            quad_a = Δε_v
            quad_b = (1 - Δε_v)*kinetic_variables[3] - kinetic_variables[2]
            quad_c = -1*(kinetic_variables[3] - kinetic_variables[2])*current_state_variables[200]
            trial_state_variables[200] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
             # Protect against nonsensical values
            if trial_state_variables[200] < kinetic_variables[2]
                trial_state_variables[200] = kinetic_variables[2]
            elseif trial_state_variables[200] > kinetic_variables[3]
                trial_state_variables[200] = kinetic_variables[3]
            elseif isnan(trial_state_variables[200])
                trial_state_variables[200] = current_state_variables[200]
            end
        end
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # First get the residual of the strain-controlled entries
        # Now get the solid fraction residual
        residual_vec[1] = trial_state_variables[200] - current_state_variables[200] - trial_state_variables[200]*(1 - kinetic_variables[4])*Δε_v
        # Finally, get the residual of the stress-controlled entries
        residual_vec[2:end] = (kinetic_variables[6:23] - σ_at_previous_time_step - h_step*σ_dot)[stress_control_vector]
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that implements the optimisation-based elastic prediction under stress control
function elastic_prediction_stress_control!(trial_state_variables, (dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1:2] = current_state_variables[1:2]
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    trial_state_variables[21] = 0.0
    # Get the increment of volumetric strain
    Δε_v = h_step*(trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])
    if abs(Δε_v) <= 1e-12
        trial_state_variables[200] = current_state_variables[200]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        quad_a = Δε_v
        quad_b = (1 - Δε_v)*kinetic_variables[3] - kinetic_variables[2]
        quad_c = -1*(kinetic_variables[3] - kinetic_variables[2])*current_state_variables[200]
        trial_state_variables[200] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
         # Protect against nonsensical values
         if trial_state_variables[200] < kinetic_variables[2]
            trial_state_variables[200] = kinetic_variables[2]
        elseif trial_state_variables[200] > kinetic_variables[3]
            trial_state_variables[200] = kinetic_variables[3]
        elseif isnan(trial_state_variables[200])
            trial_state_variables[200] = current_state_variables[200]
        end
    end
    # Initialise the unknown strain guess
    ε_u = trial_state_variables[extended_stress_control_vector]
    # Establish the residual vector
    residual_vec = zeros(size(ε_u)[1] + 1)
    # Establish the optimisation problem, starting with the choice of algorithm
    opt = Opt(:LN_NELDERMEAD, size(ε_u)[1])
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (ε_u, grad) -> elastic_prediction_stress_control_residual!(ε_u, grad, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    opt.ftol_abs = 1e-12
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    (minf, minimiser, ret) = optimize(opt, ε_u)
    if ret == :XTOL_REACHED || ret == :FTOL_REACHED || ret == :SUCCESS || ret == :STOPVAL_REACHED
        # We have a successful minimiser, so update the trial state variables
        trial_state_variables[extended_stress_control_vector] = minimiser
        # Get the corresponding solid fraction that goes with it
        Δε_v = h_step*(trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])
        if abs(Δε_v) <= 1e-12
            trial_state_variables[200] = current_state_variables[200]
        else
            # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
            quad_a = Δε_v
            quad_b = (1 - Δε_v)*kinetic_variables[3] - kinetic_variables[2]
            quad_c = -1*(kinetic_variables[3] - kinetic_variables[2])*current_state_variables[200]
            trial_state_variables[200] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
        end
    else
        # We have not found a successful minimiser, so throw an error
        println("ret is ", ret)
        ErrorException("ret is not Success, terminating")
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place
function inplace_implicit_return_map_stress_control_residual!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    # Try using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    new_kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state and the current state (for the solid fraction)
    residual[1] = new_state_variables[100] - trial_state_variables[100] - h_step*new_state_variables[21]*kinetic_variables_from_preallocation[48]
    residual[2] = (1 - (1 - kinetic_variables_from_preallocation[4])*(new_state_variables[1] + new_state_variables[5] + new_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9]))*new_state_variables[200] - current_state_variables[200] - h_step*new_state_variables[21]*new_state_variables[200]*kinetic_variables_from_preallocation[4]*kinetic_variables_from_preallocation[67]
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[49:57]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[58:66]
    residual[21] = kinetic_variables_from_preallocation[46]
    # Now calculate the residual of the stress-controlled entries
    residual[extended_stress_control_vector] = (kinetic_variables_from_preallocation[6:23] .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
    return nothing
end


# Write a function that solves the return map under stress control
function implicit_return_map_stress_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:20] = trial_state_variables[1:20]
    new_state_variables[21] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_stress_control_residual!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm under stress control
function one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_stress_control!(trial_state_variables, (dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Update the gradient of with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[46] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables = trial_state_variables
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_stress_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
        else
            println("plastic solution retcode is ", plastic_solution.retcode)
            ErrorException("retcode is not Success, terminating")
        end
    end
    return new_state_variables
end


# Write the predictor-corrector algorithm for the fully implicit return map, regardless of loading condition
function one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Determine which loading condition we are under, and hence which algorithm to use
    if sum(stress_control_vector) == 0
        # If we are under strain control, use the strain control algorithm
        new_state_variables = one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    else
        # If we are under stress control, use the stress control algorithm
        new_state_variables = one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    end
    return new_state_variables
end


# Write the consistent elastoplastic tangent operator function, obtained by differentiating the stress update with respect to the trial strains and curvatures
function consistent_elastoplastic_tangent_operator(trial_state_variables::Vector{Float64}, dΨ_val::Vector{Float64}, kinetic_variables::Vector{Float64}, new_state_variables::Vector{Float64})
    # Define the stress update function that includes the implicit return map
    function σ_update(x)
        # Create local copies that can work with dual numbers
        dΨ_local = similar(x, length(dΨ_val))
        kinetic_local = similar(x, length(kinetic_variables))
        new_state_local = similar(x, length(new_state_variables))
        
        # Initialize with original values
        copyto!(dΨ_local, dΨ_val)
        copyto!(kinetic_local, kinetic_variables)
        copyto!(new_state_local, new_state_variables)  # Keep original new_state_variables
        
        # Update gradient and kinetic variables with trial state (x)
        dΨ!(dΨ_local, x)
        new_kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Check yield condition
        if kinetic_local[46] < 0.0
            return kinetic_local[6:23]
        else
            # Plastic solution with implicit return map
            plastic_solution = implicit_return_map_strain_control(new_state_local, dΨ_local, kinetic_local, x)
            # Check success of solution
            if SciMLBase.successful_retcode(plastic_solution)
                new_state_local = plastic_solution.u
                # Update gradient and kinetic variables with converged solution
                dΨ!(dΨ_local, new_state_local)
                new_kinetic_variables!(kinetic_local, dΨ_local, new_state_local)
                return kinetic_local[6:23]
            else
                return fill(convert(eltype(x), Inf), 18)
            end
        end
    end

    # Calculate the Jacobian including the implicit return map
    full_derivative_set = ForwardDiff.jacobian(σ_update, trial_state_variables)
    dσdε_trial = full_derivative_set[:, 3:20]
    return dσdε_trial
end


# Write the function that is optimised in order to find the strains associated with a given uniform confining pressure
function p_target_optimisation_function(γ_e, gradient, (p_target, B_nought, φ_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Set the state variables
    state_variables[100] = B_nought
    state_variables[200] = φ_nought
    # We only pass in γ_11, γ_22 and γ_33
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[2]
    state_variables[9] = γ_e[3]
    # We want to make sure we apply uniform streses, so get the stress state by updating the kinetic variables
    dΨ!(dΨ_val, state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Get the value of the pressure difference, making sure each entry is counted individually
    opt_val = norm(kinetic_variables[6:14] - p_target*vectorised_I())
    return opt_val
end


# Write a function that does the optimisation
function p_target_strain_finder(p_target, B_nought, φ_nought)
   # Initialise the state variables
   state_variables = zeros(Float64, 20)
   dΨ_val = zeros(Float64, 21)
   kinetic_variables = zeros(Float64, 67)
   # Set the initial values
   # Set up the optimisation problem
   opt = Opt(:LN_NELDERMEAD, 3)
   # Set the tolerance
   opt.ftol_abs = 1e-11
   opt.xtol_abs = 1e-11
   # Set the bounds, making sure we don't go negative, nor unreasonably large
   opt.lower_bounds = [0.0, 0.0, 0.0]
   opt.upper_bounds = [0.2, 0.2, 0.2]
   # Make an initial guess
   γ_e = 0.001*ones(Float64, 3)
   # Set the function to optimise
   opt.min_objective = (γ_e, grad) -> p_target_optimisation_function(γ_e, grad, (p_target, B_nought, φ_nought, state_variables, dΨ_val, kinetic_variables))
   # Optimise
   (minf, minx, ret) = optimize(opt, γ_e)
   return minx
end


# Write a function that initialises the system
function initialise_system(p_target, B_nought, φ_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    φ = φ_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    λ = 0.0
    γ_target = p_target_strain_finder(p_target, B_nought, φ_nought)
    γ_e[1] = γ_target[1]
    γ_e[5] = γ_target[2]
    γ_e[9] = γ_target[3]
    # Set the initial strain and curvature rates
    γ_t_dot = zeros(Float64, (9, 1))
    κ_t_dot = zeros(Float64, (9, 1))
    # Set the initial stress and couple-stress rates
    τ_dot = zeros(Float64, (9, 1))
    μ_dot = zeros(Float64, (9, 1))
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
    elseif load_type == "volumetric"
        γ_t_dot[1] = γ_t_dot_applied
        γ_t_dot[5] = γ_t_dot_applied
        γ_t_dot[9] = γ_t_dot_applied
    else
        ErrorException("Invalid loading type, please choose from: constant_volume_shear, constant_confining_stress_shear, biaxial, drained_triaxial, undrained_triaxial, oedometric, volumetric")
    end
    return B, φ, γ_e, κ_e, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector
end


function σ_analytical(t, load_type, σ_dot, σ_initial)
    σ = zeros(Float64, (18))
    if load_type == "constant_volume_shear" || load_type == "undrained_triaxial" || load_type == "volumetric" || load_type == "oedometric"
        # Fully strain-controlled loading types, so we don't care about the stress rate
    elseif load_type == "constant_confining_stress_shear"
        # Make sure we are always referring back to the original stress
        σ[1] = σ_initial[1] + σ_dot[1]*t
    elseif load_type == "biaxial"
        # Make sure we are always referring back to the original stress
        σ[5] = σ_initial[5] + σ_dot[5]*t
    elseif load_type == "drained_triaxial"
        # Make sure we are always referring back to the original stress
        σ[5] = σ_initial[5] + σ_dot[5]*t
        σ[9] = σ_initial[9] + σ_dot[9]*t
    else
        ErrorException("Invalid loading type, please choose from: constant_volume_shear, constant_confining_stress_shear, biaxial, drained_triaxial, undrained_triaxial, oedometric, volumetric")
    end
    return σ
end