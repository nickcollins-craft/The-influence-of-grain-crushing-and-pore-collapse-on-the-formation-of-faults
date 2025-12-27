#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This file holds the model functions from the paper "A Cosserat Breakage Mechanics model for brittle granular media", by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020). 
Published version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
Open access version: https://hal.science/hal-03120686v1 =#
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
using NLopt
using FiniteDiff
include("original_CBM_material_parameters.jl")

# ----------------------------------------------------------------------------------------------- #
# ---------------------- We start with some generic mathematical functions ---------------------- #
# ----------------------------------------------------------------------------------------------- #


# Kronecker δ function
function Kronecker_δ(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Create the vectorised Kronecker δ function for multiplication purposes
function vectorised_I()
    return [1; 0; 0; 0; 1; 0; 0; 0; 1]
end


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Now the constant part of the stiffnesses ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Fill out the elastic stiffness tensors
Celastic = zeros(Float64, (3, 3, 3, 3))
Delastic = zeros(Float64, (3, 3, 3, 3))
for i = 1:3
    for j = 1:3
        for k = 1:3
            for l = 1:3
                Celastic[i, j, k, l] = (K - 2*G/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G + Gc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G - Gc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic[i, j, k, l] = (L - 2*H/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H + Hc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H - Hc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
            end
        end
    end
end
# Reshape the tensors to be matrices
C_matrix = reshape(Celastic, (9, 9))
D_matrix = reshape(Delastic, (9, 9))


# ----------------------------------------------------------------------------------------------- #
# ------------------- Now the very basic functions that act on the state ------------------------ #
# ----------------------------------------------------------------------------------------------- #


# Potential energy function
function Ψ(state_variables)
    Ψ_val = 0.5*(1 - θ_γ*state_variables[19])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[19])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18]
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Get stress from the energy potential
function τ!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Couple-stress from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = -1*dΨ_val[19]
    # Put protection against nonsensical values
    if kinetic_variables[19] < 0.0
        kinetic_variables[19] = 0.0
    elseif kinetic_variables[19] == NaN
        kinetic_variables[19] = 0.0
    end
end


# Mean stress
function p!(kinetic_variables)
    kinetic_variables[20] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Deviatoric stress
function s!(kinetic_variables)
    kinetic_variables[21:29] = kinetic_variables[1:9] - kinetic_variables[20]*vectorised_I()
end


# Mean couple-stress
function μ_p!(kinetic_variables)
    kinetic_variables[30] = (1/3)*(kinetic_variables[10] + kinetic_variables[15] + kinetic_variables[18])
end


# Deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[31:39] = kinetic_variables[10:18] - kinetic_variables[30]*vectorised_I()
end


# Internal length scale
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[40] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[19])
end


# Second deviatoric stress invariant
function q!(kinetic_variables)
    kinetic_variables[41] = NaNMath.sqrt(h1*dot(kinetic_variables[21:29], kinetic_variables[21:29]) + h2*dot(kinetic_variables[21:29], kinetic_variables[21:29][transpose_9x1]) + (1/kinetic_variables[40]^2)*(h3*dot(kinetic_variables[31:39], kinetic_variables[31:39]) + h4*dot(kinetic_variables[31:39], kinetic_variables[31:39][transpose_9x1])))
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[42] = (kinetic_variables[19]/Ec)*((1 - state_variables[19])^2) + (kinetic_variables[41]/(M*kinetic_variables[20]))^2 - 1
end


# Plastic strain rate flow rule
function ∂yΦ∂τ!(kinetic_variables, state_variables)
    kinetic_variables[43:51] = (2*kinetic_variables[19]*((1 - state_variables[19])^2)*(sind(ω)^2))/(3*kinetic_variables[20]*Ec)*vectorised_I() + (2/((M*kinetic_variables[20])^2))*(h1*kinetic_variables[21:29] + h2*kinetic_variables[21:29][transpose_9x1])
end


# Plastic curvature rate flow rule
function ∂yΦ∂μ!(kinetic_variables)
    kinetic_variables[52:60] = (2/((kinetic_variables[40]*(M*kinetic_variables[20]))^2))*(h3*kinetic_variables[31:39] + h4*kinetic_variables[31:39][transpose_9x1])
end


# Breakage rate flow rule
function ∂yΦ∂EB!(kinetic_variables, state_variables)
    kinetic_variables[61] = 2*(((1 - state_variables[19])*cosd(ω))^2)/Ec
end


# Write the kinetic variable update function
function kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Entries 1:9 are the stress components and entries 10:18 are the couple stress components
    τ!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    # The breakage enery is entry 19
    EB!(kinetic_variables, dΨ_val)
    # The mean stress is entry 20, and the deviatoric stress is entries 21:29
    p!(kinetic_variables)
    s!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 30, and the deviatoric couple-stress is entries 31:39
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The internal length scale is entry 40
    l_e!(kinetic_variables, state_variables)
    # The second deviatoric stress invariant is entry 41
    q!(kinetic_variables)
    # Then y is 42
    y!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with γ_p_dot in entries 43:51, κ_p_dot in entries 52:60 and B_dot in entry 61.
    ∂yΦ∂τ!(kinetic_variables, state_variables)
    ∂yΦ∂μ!(kinetic_variables)
    ∂yΦ∂EB!(kinetic_variables, state_variables)
end


# ------------------------------------------------------------------------------------------------- #
# -Now some functions that we don't need for the integration, but produce useful information for us-#
# ------------------------------------------------------------------------------------------------- #


# Volumetric strain function
function ε_v(state_variables)
    ε_v_val = state_variables[1] + state_variables[5] + state_variables[9]
    return ε_v_val
end


# Deviatoric strain function
function e(state_variables)
    e_val = state_variables[1:9] - (1/3)*(state_variables[1] + state_variables[5] + state_variables[9])*vectorised_I()
    return e_val
end


# Deviatoric curvature function
function z(state_variables)
    z_val = state_variables[10:18] - (1/3)*(state_variables[10] + state_variables[14] + state_variables[18])*vectorised_I()
    return z_val
end


# Shear strain invariant function
function γ_s(kinetic_variables, state_variables)
    γ_s_val = sqrt(g1*dot(e(state_variables), e(state_variables)) + g2*dot(e(state_variables), e(state_variables)[transpose_9x1]) + (kinetic_variables[51]^2)*(g3*dot(z(state_variables), z(state_variables)) + g4*dot(z(state_variables), z(state_variables)[transpose_9x1])))
    return γ_s_val
end


# ----------------------------------------------------------------------------------------------- #
# ----------------- Now the functions that implement the return mapping ------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write a function that makes the elastic prediction when all entries are under strain control
function elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:19] = current_state_variables[1:19]
    trial_state_variables[20] = 0.0
    # Increment the strains and curvatures by the generalised strain rates
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
end


# Write a function that evaluates the residual of the fully implicit problem in-place when all entries are under strain control
function inplace_implicit_return_map_residual_strain_control!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables))
    # Protect against NaN values breaking the system
    new_state_variables[isnan.(new_state_variables)] = trial_state_variables[isnan.(new_state_variables)]
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state, first starting with the elastic strains and curvatures
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[43:51]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[52:60]
    # Residual 19 is the breakage index, with a negative sign in front of the plastic flow rules
    residual[19] = new_state_variables[19] - trial_state_variables[19] - h_step*new_state_variables[20]*kinetic_variables_from_preallocation[61]
    # Residual 20 is the yield surface
    residual[20] = kinetic_variables_from_preallocation[42]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all entries are under strain control
function implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:19] = trial_state_variables[1:19]
    new_state_variables[20] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual_strain_control!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when all entries are under strain control
function one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    # First, predict the elastic evolution
    elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[42] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
        else
            error("The implicit return map failed to converge")
        end
    end
    return new_state_variables
end


# Write a function that returns the elastic residual when the system has entries under stress control
function elastic_prediction_stress_control_residual!(ε_u, gradient, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Protect against NaN values breaking the system
    if any(isnan.(ε_u))
        residual_norm = Inf
    else
        # Read the unknown generalised strain guess into the trial state variables
        trial_state_variables[extended_stress_control_vector] = ε_u
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Get the residual of the stress-controlled entries
        residual_vec = (kinetic_variables[1:18] .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that returns the solution from the fully implicit problem when some elements are under stress control
function elastic_prediction_stress_control!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
    trial_state_variables[19] = current_state_variables[19]
    trial_state_variables[20] = 0.0
    # Initialise the unknown strain vector
    ε_u = trial_state_variables[extended_stress_control_vector]
    # Establish the residual vector
    residual_vec = zeros(size(ε_u)[1])
    # Establish the optimisation problem, starting with the choice of algorithm
    opt = Opt(:LN_NELDERMEAD, size(ε_u)[1])
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (ε_u, grad) -> elastic_prediction_stress_control_residual!(ε_u, grad, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    opt.ftol_abs = 1e-12
    # Optimise and get the result
    (minf, minimiser, ret) = optimize(opt, ε_u)
    if ret == :XTOL_REACHED || ret == :FTOL_REACHED || ret == :SUCCESS || ret == :STOPVAL_REACHED
        # We have a successful minimiser, so update the trial state variables
        trial_state_variables[extended_stress_control_vector] = minimiser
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
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state and the current state, starting with strains and curvatures
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[43:51]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[52:60]
    # The breakage index proceeds normally
    residual[19] = new_state_variables[19] - trial_state_variables[19] - h_step*new_state_variables[20]*kinetic_variables_from_preallocation[61]
    residual[20] = kinetic_variables_from_preallocation[42]
    # Now calculate the residual of the stress-controlled entries
    residual[extended_stress_control_vector] = (kinetic_variables_from_preallocation[1:18] .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
    return nothing
end


# Write a function that solves the return map under stress control
function implicit_return_map_stress_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:19] = trial_state_variables[1:19]
    new_state_variables[20] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_stress_control_residual!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when some entries are under stress control
function one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_stress_control!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[42] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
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


# Write a function that returns the elastic residual when the system is under drained triaxial loading condtions
function elastic_prediction_drained_triaxial_residual!(reduced_variable_vec, gradient, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Protect against NaN values breaking the system
    if any(isnan.(reduced_variable_vec))
        residual_norm = Inf
    else
        # Read the unknown generalised strain guess into the trial state variables
        trial_state_variables[5] = reduced_variable_vec[1]
        trial_state_variables[9] = reduced_variable_vec[1]
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Get the residual of the stress-controlled entries
        residual_vec[1] = kinetic_variables[5] .- σ_at_previous_time_step[5] .- h_step*σ_dot[5]
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that returns the solution from the fully implicit problem when some elements are under stress control
function elastic_prediction_drained_triaxial!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
    # The breakage doesn't change
    trial_state_variables[19] = current_state_variables[19]
    # Initialise the reduced state variable vector that holds the unknown strain, and initialise it with the first guesses
    reduced_variable_vec = zeros(Float64, 1)
    reduced_variable_vec[1] = trial_state_variables[5]
    # Establish the residual vector
    residual_vec = zeros(Float64, 1)
    # Establish the optimisation problem, starting with the choice of algorithm
    opt = Opt(:LN_NELDERMEAD, 1)
    # Establish upper and lower bounds on the values of the unknown strains.
    lower_bounds = zeros(Float64, size(reduced_variable_vec)[1])
    upper_bounds = zeros(Float64, size(reduced_variable_vec)[1])
    # The lower strain bounds are given by the incompressible limit where the axial strain is perfectly balanced by the lateral strains
    lower_bounds[1] = current_state_variables[5] .- ((trial_state_variables[1] - current_state_variables[1])/2)
    # The upper strain bounds are given by the incompressible limit where the axial strain is perfectly transferred to the lateral strains
    upper_bounds[1] = current_state_variables[5] .+ ((trial_state_variables[1] - current_state_variables[1])/2)
    # Ensure that the bounds are the right way round, and that the initial guess is within them
    for i in 1:length(lower_bounds)
        if lower_bounds[i] > upper_bounds[i]
            temp = lower_bounds[i]
            lower_bounds[i] = upper_bounds[i]
            upper_bounds[i] = temp
        end
        if reduced_variable_vec[i] < lower_bounds[i]
            reduced_variable_vec[i] = lower_bounds[i] + 1e-6
        elseif reduced_variable_vec[i] > upper_bounds[i]
            reduced_variable_vec[i] = upper_bounds[i] - 1e-6
        end
    end
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (reduced_variable_vec, grad) -> elastic_prediction_drained_triaxial_residual!(reduced_variable_vec, grad, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot))
    opt.ftol_abs = 1e-12
    opt.xtol_abs = 1e-12
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    (minf, minimiser, ret) = optimize(opt, reduced_variable_vec)
    if ret == :XTOL_REACHED || ret == :FTOL_REACHED || ret == :SUCCESS || ret == :STOPVAL_REACHED
        # We have a successful minimiser, so update the trial state variables with the minimiser, then update the solid fraction
        trial_state_variables[5] = minimiser[1]
        trial_state_variables[9] = minimiser[1]
    else
        # We have not found a successful minimiser, so throw an error
        ErrorException("ret is not Success, terminating")
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place under drained triaxial conditions
function inplace_implicit_return_map_drained_triaxial_residual!(residual_vec, reduced_new_state_variables, (dΨ_val, kinetic_variables, new_state_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot))
    # Using preallocation tools to get the right types.
    dΨ_from_preallocation = get_tmp(dΨ_val, reduced_new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, reduced_new_state_variables)
    new_state_variables_from_preallocation = get_tmp(new_state_variables, reduced_new_state_variables)
    # Now read our reduced new state variables into the new state variables array
    new_state_variables_from_preallocation[1] = reduced_new_state_variables[1]
    new_state_variables_from_preallocation[5] = reduced_new_state_variables[2]
    new_state_variables_from_preallocation[9] = reduced_new_state_variables[2]
    new_state_variables_from_preallocation[19:20] = reduced_new_state_variables[3:4]
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables_from_preallocation)
    # Update the kinetic variables with the new state variables
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables_from_preallocation)
    # Calculate the residual of the fully implicit problem using the trial state and the current state, starting with strains (curvatures can be ignored in this condition).
    residual_vec[1] = reduced_new_state_variables[1] - trial_state_variables[1] + h_step*reduced_new_state_variables[4]*kinetic_variables_from_preallocation[43]
    # Now we write the residual_vec for the stress-controlled entries and insert the stress residuals
    residual_vec[2] = kinetic_variables_from_preallocation[5] .- σ_at_previous_time_step[5] .- h_step*σ_dot[5]
    # The breakage index proceeds normally
    residual_vec[3] = reduced_new_state_variables[3] - trial_state_variables[19] - h_step*reduced_new_state_variables[4]*kinetic_variables_from_preallocation[61]
    # residual_vec 4 is the yield surface.
    residual_vec[4] = kinetic_variables_from_preallocation[42]
end


# Write a function that solves the return map under stress control
function implicit_return_map_drained_triaxial(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:19] = trial_state_variables[1:19]
    new_state_variables[20] = 1.0
    # Establish the optimisation problem on a reduced set of state variables, γ_e_11/22, ρ, φ, B and λ
    reduced_new_state_variables = zeros(Float64, 4)
    residual_vec = zeros(Float64, 4)
    reduced_new_state_variables[1] = new_state_variables[1]
    reduced_new_state_variables[2] = new_state_variables[5]
    reduced_new_state_variables[3:4] = new_state_variables[19:20]
    prob = NonlinearProblem(inplace_implicit_return_map_drained_triaxial_residual!, reduced_new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), DiffCache(new_state_variables), trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoFiniteDiff()), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when some entries are under stress control
function one_step_predictor_corrector_drained_triaxial(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_drained_triaxial!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[42] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_drained_triaxial(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        new_state_variables[1] = plastic_solution[1]
        new_state_variables[5] = plastic_solution[2]
        new_state_variables[9] = plastic_solution[2]
        new_state_variables[19:20] = plastic_solution[3:4]
        # Update dΨ and kinetic variables one last time
        dΨ!(dΨ_val, new_state_variables)
        kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)
    end
    return new_state_variables
end


# Write the predictor-corrector algorithm for the fully implicit return map, regardless of loading condition
function one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Determine which loading condition we are under, and hence which algorithm to use
    if sum(stress_control_vector) == 0
        # If we are under strain control, use the strain control algorithm
        new_state_variables = one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    elseif load_type == "drained_triaxial"
        # If we are under drained triaxial conditions, use the drained triaxial algorithm
        new_state_variables = one_step_predictor_corrector_drained_triaxial(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    else
        # If we are under stress control, use the stress control algorithm
        new_state_variables = one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    end
    return new_state_variables
end


# Write a function that initialises the system
function initialise_system(p_target, B_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    λ = 0.0
    γ_target = p_target/(3*(1 - θ_γ*B_nought)*K)
    γ_e[1] = γ_target
    γ_e[5] = γ_target
    γ_e[9] = γ_target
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
    return γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector
end


# Write a function that calculates the analytical stress evolution for a given loading type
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


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Get the incremental matrices required for the LSA ---------------------- #
# ----------------------------------------------------------------------------------------------- #


# Pre-allocating version for computing the Jacobian of τ
function dτ!(dτ, state_variables) 
    # Create a function that works with ForwardDiff
    function τ_for_diff(x)
        # Create arrays with the same element type as x (dual numbers)
        dΨ_local = similar(x, 20)
        kinetic_local = similar(x, 61)
        result_local = similar(x, 9)
        
        # Update gradient and kinetic variables
        dΨ!(dΨ_local, x)
        kinetic_variables!(kinetic_local, dΨ_local, x)

        # Extract the total stress (entries 1:9 in kinetic_variables)
        result_local[:] = kinetic_local[1:9]
        return result_local
    end
    
    # Compute the Jacobian
    ForwardDiff.jacobian!(dτ, τ_for_diff, state_variables)
end


# Compute the Jacobian of μ
function dμ!(dμ, state_variables)
    # Create a function that works with ForwardDiff
    function μ_for_diff(x)
        # Create arrays with the same element type as x (dual numbers)
        dΨ_local = similar(x, 20)
        kinetic_local = similar(x, 61)

        # Update gradient and kinetic variables
        dΨ!(dΨ_local, x)
        kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Return the couple-stress (entries 10:18 in kinetic_variables)
        return kinetic_local[10:18]
    end
    
    # Compute the Jacobian
    ForwardDiff.jacobian!(dμ, μ_for_diff, state_variables)
end


# Create a pre-allocating wrapper function for y
function yfunc_preallocated!(y_val, kinetic_variables, dΨ_val, state_variables)
    # Update gradient and kinetic variables using pre-allocated arrays
    dΨ!(dΨ_val, state_variables)
    kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    
    # Return the yield surface value
    y_val[1] = kinetic_variables[42]
end


# Wrapper for ForwardDiff
function yfunc(state_variables)
    # Create arrays with correct sizes
    dΨ_val = similar(state_variables, 20)
    kinetic_variables = similar(state_variables, 61)
    y_temp = similar(state_variables, 1)
    
    yfunc_preallocated!(y_temp, kinetic_variables, dΨ_val, state_variables)
    return y_temp[1]
end


# Get the gradient
function dy!(dy, state_variables)
    ForwardDiff.gradient!(dy, yfunc, state_variables)
    problem_found = false
    # Now check dy for NaNs or Infs
    for i in 1:length(dy)
        if isnan(dy[i]) || isinf(dy[i])
            # There is a problem with the gradient, so break the loop
            problem_found = true
            break
        end
    end
    # Now, if there is a problem, we use finite differences to get the gradient
    if problem_found
        cache = FiniteDiff.GradientCache(dy, state_variables)
        FiniteDiff.finite_difference_gradient!(dy, yfunc, state_variables, cache)
    end
end


# Get a sequence of helper functions on the way to λ
function λ_den_γ_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂γ*∂y∂τ
    λ_variables[1] = transpose(dy[1:9])*kinetic_variables[43:51]
end


function λ_den_κ_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂κ*∂y∂μ
    λ_variables[2] = transpose(dy[10:18])*kinetic_variables[52:60]
end


function λ_den_B_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂B*∂y∂EB
    λ_variables[3] = dy[19]*kinetic_variables[61]
end


function λ_den!(λ_variables)
    # Sum of the denominator parts (negative for the breakage)
    λ_variables[4] = λ_variables[1] + λ_variables[2] - λ_variables[3]
end


function λ_γ_numerator!(λ_variables, dy)
    # ∂y∂γ. This term will be multiplied with γ̇_dot when forming λ
    λ_variables[5:13] = dy[1:9]
end


function λ_κ_numerator!(λ_variables, dy)
    λ_variables[14:22] = dy[10:18]
end


function λ_γ!(λ_variables)
    λ_variables[23:31] = λ_variables[5:13]/λ_variables[4]
end


function λ_κ!(λ_variables)
    λ_variables[32:40] = λ_variables[14:22]/λ_variables[4]
end


# Get λ for the sake of completeness
function λfunc!(λ_variables, γ_t_dot, κ_t_dot)
    λ_variables[41] = transpose(λ_variables[23:31])*γ_t_dot + transpose(λ_variables[32:40])*κ_t_dot
end


# Get a function that updates all of the λs
function λ_variables!(λ_variables, kinetic_variables, dy, γ_t_dot, κ_t_dot)
    λ_den_γ_part!(λ_variables, kinetic_variables, dy)
    λ_den_κ_part!(λ_variables, kinetic_variables, dy)
    λ_den_B_part!(λ_variables, kinetic_variables, dy)
    λ_den!(λ_variables)
    λ_γ_numerator!(λ_variables, dy)
    λ_κ_numerator!(λ_variables, dy)
    λ_γ!(λ_variables)
    λ_κ!(λ_variables)
    λfunc!(λ_variables, γ_t_dot, κ_t_dot)
end


# Elastoplastic tangent components
function Eepfunc!(Eep_val, dτ, kinetic_variables, λ_variables, state_variables)
    # If the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[20] > 0.0
        # ∂τ∂γ - (∂τ∂γ*∂yΦ∂τ + ∂τ∂κ*∂yΦ∂μ - ∂τ∂B*∂yΦ∂EB)*λ_γ^T
        Eep_val[:, :] = dτ[:, 1:9] - (dτ[:, 1:9]*kinetic_variables[43:51] + dτ[:, 10:18]*kinetic_variables[52:60] - dτ[:, 19]*kinetic_variables[61])*transpose(λ_variables[23:31])
    else
        Eep_val[:, :] = dτ[:, 1:9]
    end
end


function Fepfunc!(Fep_val, dτ, kinetic_variables, λ_variables, state_variables)
    # If the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[20] > 0.0
        # ∂τ∂κ - (∂τ∂γ*∂yΦ∂τ + ∂τ∂κ*∂yΦ∂μ - ∂τ∂B*∂yΦ∂EB)*λ_κ^T
        Fep_val[:, :] = dτ[:, 10:18] - (dτ[:, 1:9]*kinetic_variables[43:51] + dτ[:, 10:18]*kinetic_variables[52:60] - dτ[:, 19]*kinetic_variables[61])*transpose(λ_variables[32:40])
    else
        Fep_val[:, :] = dτ[:, 10:18]
    end
end


function Kepfunc!(Kep_val, dμ, kinetic_variables, λ_variables, state_variables)
    # If the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[20] > 0.0
        # ∂μ∂γ - (∂μ∂γ*∂yΦ∂τ + ∂μ∂κ*∂yΦ∂μ - ∂μ∂B*∂yΦ∂EB)*λ_γ^T
        Kep_val[:, :] = dμ[:, 1:9] - (dμ[:, 1:9]*kinetic_variables[43:51] + dμ[:, 10:18]*kinetic_variables[52:60] - dμ[:, 19]*kinetic_variables[61])*transpose(λ_variables[23:31])
    else
        Kep_val[:, :] = dμ[:, 1:9]
    end
end


function Mepfunc!(Mep_val, dμ, kinetic_variables, λ_variables, state_variables)
    # If the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[20] > 0.0
        # ∂μ∂κ - (∂μ∂γ*∂yΦ∂τ + ∂μ∂κ*∂yΦ∂μ - ∂μ∂B*∂yΦ∂EB)*λ_κ^T
        Mep_val[:, :] = dμ[:, 10:18] - (dμ[:, 1:9]*kinetic_variables[43:51] + dμ[:, 10:18]*kinetic_variables[52:60] - dμ[:, 19]*kinetic_variables[61])*transpose(λ_variables[32:40])
    else
        Mep_val[:, :] = dμ[:, 10:18]
    end
end