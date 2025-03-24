#= This file holds the model functions from the paper "A Cosserat Breakage Mechanics model for brittle granular media",
 by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020). 
 Publsihed version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
 Open access version: https://hal.science/hal-03120686v1 =#

# Import the necessary packages
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
using NLopt
include("original_CBM_material_parameters.jl")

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


# Volumetric strain function
function ε_v_e(state_variables)
    ε_v = state_variables[3] + state_variables[7] + state_variables[11]
    return ε_v
end



# Potential energy function
function Ψ(state_variables)
    Ψ_val = 0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[2:10])*C_matrix*state_variables[2:10] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[11:19])*D_matrix*state_variables[11:19]
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[1] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[1])
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[2] = -1*dΨ_val[1]
    # Put protection against nonsensical values
    if kinetic_variables[2] < 0.0
        kinetic_variables[2] = 0.0
    elseif kinetic_variables[2] == NaN
        kinetic_variables[2] = 0.0
    end
end


# Get τ from the energy potential
function τ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[3:11] = dΨ_val[2:10]
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[12:20] = dΨ_val[11:19]
end


function p!(kinetic_variables)
    kinetic_variables[21] = (1/3)*(kinetic_variables[3] + kinetic_variables[7] + kinetic_variables[11])
end


function s!(kinetic_variables)
    kinetic_variables[22:30] = kinetic_variables[3:11] - kinetic_variables[21]*vectorised_I()
end


function μ_p!(kinetic_variables)
    kinetic_variables[31] = (1/3)*(kinetic_variables[12] + kinetic_variables[16] + kinetic_variables[20])
end


function m!(kinetic_variables)
    kinetic_variables[32:40] = kinetic_variables[12:20] - kinetic_variables[31]*vectorised_I()
end


function q!(kinetic_variables)
    kinetic_variables[41] = NaNMath.sqrt(h1*dot(kinetic_variables[22:30], kinetic_variables[22:30]) + h2*dot(kinetic_variables[22:30], kinetic_variables[22:30][transpose_9x1]) + (1/kinetic_variables[1]^2)*(h3*dot(kinetic_variables[32:40], kinetic_variables[32:40]) + h4*dot(kinetic_variables[32:40], kinetic_variables[32:40][transpose_9x1])))
end


function y!(kinetic_variables, state_variables)
    kinetic_variables[42] = (kinetic_variables[2]/Ec)*((1 - state_variables[1])^2) + (kinetic_variables[41]/(M*kinetic_variables[21]))^2 - 1
end


function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[43] = 2*(((1 - state_variables[1])*cosd(ω))^2)/Ec
end


function dyΦdτ!(kinetic_variables, state_variables)
    kinetic_variables[44:52] = (2*kinetic_variables[2]*((1 - state_variables[1])^2)*(sind(ω)^2))/(3*kinetic_variables[21]*Ec)*vectorised_I() + (2/((M*kinetic_variables[21])^2))*(h1*kinetic_variables[22:30] + h2*kinetic_variables[22:30][transpose_9x1])
end


function dyΦdμ!(kinetic_variables)
    kinetic_variables[53:61] = (2/((kinetic_variables[1]*(M*kinetic_variables[21]))^2))*(h3*kinetic_variables[32:40] + h4*kinetic_variables[32:40][transpose_9x1])
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # We start by updating the internal length scale
    l_e!(kinetic_variables, state_variables)
    # Entry 2 is the breakage energy, entries 3:11 are the stress components and entries 12:20 are the couple stress components
    EB!(kinetic_variables, dΨ_val)
    τ!(kinetic_variables, dΨ_val, state_variables)
    μ!(kinetic_variables, dΨ_val)
    # Then, the mean stress is entry 21, and the deviatoric stress is entries 22:30
    p!(kinetic_variables)
    s!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 31, and the deviatoric couple-stress is entries 32:40
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The second deviatoric stress invariant is entry 41
    q!(kinetic_variables)
    # Then y is 42
    y!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with B_dot in entry 43, γ_p_dot in entries 44:52 and κ_p_dot in entries 53:61.
    dyΦdEB!(kinetic_variables, state_variables)
    dyΦdτ!(kinetic_variables, state_variables)
    dyΦdμ!(kinetic_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----------------- Now the functions that implement the return mapping ------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:19] = current_state_variables[1:19]
    trial_state_variables[20] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[2:19] = current_state_variables[2:19] + h_step*ε_t_dot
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
    residual[1] = new_state_variables[1] - trial_state_variables[1] - h_step*new_state_variables[20]*kinetic_variables_from_preallocation[43]
    residual[2:10] = new_state_variables[2:10] - trial_state_variables[2:10] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[44:52]
    residual[11:19] = new_state_variables[11:19] - trial_state_variables[11:19] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[53:61]
    residual[20] = kinetic_variables_from_preallocation[42]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all elements are under strain control
function implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:19] = trial_state[1:19]
    new_state_variables[20] = 1.0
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
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Finally, get the residual of the stress-controlled entries
        residual_vec = (kinetic_variables[3:20] - σ_at_previous_time_step - h_step*σ_dot)[stress_control_vector]
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that implements the optimisation-based elastic prediction under stress control
function elastic_prediction_stress_control!(trial_state_variables, (dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1] = current_state_variables[1]
    trial_state_variables[2:19] = current_state_variables[2:19] + h_step*ε_t_dot
    trial_state_variables[20] = 0.0
    # Initialise the unknown strain guess
    ε_u = trial_state_variables[extended_stress_control_vector]
    # Establish the residual vector
    residual_vec = zeros(size(ε_u)[1])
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
    residual[1] = new_state_variables[1] - trial_state_variables[1] - h_step*new_state_variables[20]*kinetic_variables_from_preallocation[43]
    residual[2:10] = new_state_variables[2:10] - trial_state_variables[2:10] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[44:52]
    residual[11:19] = new_state_variables[11:19] - trial_state_variables[11:19] + h_step*new_state_variables[20]*kinetic_variables_from_preallocation[53:61]
    residual[20] = kinetic_variables_from_preallocation[42]
    # Now calculate the residual of the stress-controlled entries
    residual[extended_stress_control_vector] = (kinetic_variables_from_preallocation[3:20] .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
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


# Write the one-step predictor-corrector algorithm under stress control
function one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_stress_control!(trial_state_variables, (dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Update the gradient of with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[42] < 0.0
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


# Write a function that initialises the system
function initialise_system(ε_crush, p_frac, uniformity, B_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    λ = 0.0
    if uniformity == 1
        γ_e[1] = p_frac*ε_crush
    elseif uniformity == 2
        γ_e[5] = (1/2)*p_frac*ε_crush
        γ_e[5] = (1/2)*p_frac*ε_crush
    elseif uniformity == 3
        γ_e[1] = (1/3)*p_frac*ε_crush
        γ_e[5] = (1/3)*p_frac*ε_crush
        γ_e[9] = (1/3)*p_frac*ε_crush
    else
        ErrorException("Invalid uniformity value, it must be 1, 2 or 3")
    end
    # Set the initial stress and couple-stress rates
    τ_dot = zeros(Float64, (9, 1))
    μ_dot = zeros(Float64, (9, 1))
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
    elseif load_type == "volumetric"
        γ_t_dot[1] = γ_t_dot_applied
        γ_t_dot[5] = γ_t_dot_applied
        γ_t_dot[9] = γ_t_dot_applied
    else
        ErrorException("Invalid loading type, please choose from: constant_volume_shear, constant_confining_stress_shear, biaxial, drained_triaxial, undrained_triaxial, oedometric, volumetric")
    end
    return B, γ_e, κ_e, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector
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