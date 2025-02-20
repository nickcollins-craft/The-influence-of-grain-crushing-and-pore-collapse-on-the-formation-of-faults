#= This file holds the nonlinear model functions =#
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
include("nonlinear_material_parameters.jl")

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
    ε_v = state_variables[3] + state_variables[7] + state_variables[11]
    return ε_v
end


# Potential energy function
function Ψ(state_variables)
    Ψ_val = (state_variables[2]^n_φ)*((state_variables[3] + state_variables[7] + state_variables[11])^n_ε)*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_matrix*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_matrix*state_variables[12:20])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# Write an allocating version of the relative solid fraction
function χ_allocating(state_variables)
    χ_val = (state_variables[2] - (1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])))/((1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])) - (1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])))
    return χ_val
end


# Write allocating versions of the stress and couple-stress tensors
function τ_allocating(state_variables)
    τ = ForwardDiff.gradient(Ψ, state_variables)[3:11] + state_variables[2]*(1 - χ_allocating(state_variables))*ForwardDiff.gradient(Ψ, state_variables)[2]*vectorised_I()
    return τ
end


function μ_allocating(state_variables)
    μ = ForwardDiff.gradient(Ψ, state_variables)[12:20]
    return μ
end


# Get the derivatives of the allocating functions
function dτ(state_variables)
    dτ_val = ForwardDiff.jacobian(τ_allocating, state_variables)
    return dτ_val
end


function dμ(state_variables)
    dμ_val = ForwardDiff.jacobian(μ_allocating, state_variables)
    return dμ_val
end


# Get the incremental continuum elastic stiffness matrix
function E_matrix(state_variables)
    E_matrix = [dτ(state_variables)[:, 3:20];
                dμ(state_variables)[:, 3:20]]
    return E_matrix
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[1] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[1])
end


# Minimum solid fraction
function φmin!(kinetic_variables, state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[2] = 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
end


# Maximum solid fraction
function φMax!(kinetic_variables, state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[3] = 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
end


# Relative solid fraction
function χ!(kinetic_variables, state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[1] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        kinetic_variables[4] = 1
    else
        kinetic_variables[4] = (state_variables[2] - kinetic_variables[2])/(kinetic_variables[3] - kinetic_variables[2])
    end
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[5] = -1*dΨ_val[1]
    # Put protection against nonsensical values
    if kinetic_variables[5] < 0.0
        kinetic_variables[5] = 0.0
    elseif kinetic_variables[5] == NaN
        kinetic_variables[5] = 0.0
    end
end


# Get τ from the energy potential
function τ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[6:14] = dΨ_val[3:11] + state_variables[2]*(1 - kinetic_variables[4])*dΨ_val[2]*vectorised_I()
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[15:23] = dΨ_val[12:20]
end


function p!(kinetic_variables)
    kinetic_variables[24] = (1/3)*(kinetic_variables[6] + kinetic_variables[10] + kinetic_variables[14])
end


function s!(kinetic_variables)
    kinetic_variables[25:33] = kinetic_variables[6:14] - kinetic_variables[24]*vectorised_I()
end


function μ_p!(kinetic_variables)
    kinetic_variables[34] = (1/3)*(kinetic_variables[15] + kinetic_variables[19] + kinetic_variables[23])
end


function m!(kinetic_variables)
    kinetic_variables[35:43] = kinetic_variables[15:23] - kinetic_variables[34]*vectorised_I()
end


function q!(kinetic_variables)
    kinetic_variables[44] = NaNMath.sqrt(h1*dot(kinetic_variables[25:33], kinetic_variables[25:33]) + h2*dot(kinetic_variables[25:33], kinetic_variables[25:33][transpose_9x1]) + (1/kinetic_variables[1]^2)*(h3*dot(kinetic_variables[35:43], kinetic_variables[35:43]) + h4*dot(kinetic_variables[35:43], kinetic_variables[35:43][transpose_9x1])))
end


# Define some functions that will be used in the fully implicit return map
function F!(kinetic_variables, state_variables)
    # Protect from nonsenical B values
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[45] = NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1]) - ζ*kinetic_variables[4]
end


function y!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[46] = kinetic_variables[45]^2 + ((kinetic_variables[5]/Ec)*((1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])^2 - 2*kinetic_variables[45]*NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])*(sin(kinetic_variables[47])^2) + (kinetic_variables[44]/(M*kinetic_variables[24]))^2 - 1
end


function ω!(kinetic_variables, state_variables)
    kinetic_variables[47] = (π/2)*(1 - kinetic_variables[4]*Heaviside(F!(kinetic_variables, state_variables)))
end


function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[48] = Mac(kinetic_variables[45])*(2*(1 - state_variables[1])/NaNMath.sqrt(kinetic_variables[5]*Ec))*(cos(kinetic_variables[47])^2)
end


function dyΦdτ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[49:57] = (kinetic_variables[45] - NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])*(2*(1 - state_variables[1])/(3*kinetic_variables[24]))*NaNMath.sqrt(kinetic_variables[5]/Ec)*(sin(kinetic_variables[47])^2)*vectorised_I() + (2/((M*kinetic_variables[24])^2))*(h1*kinetic_variables[25:33] + h2*kinetic_variables[25:33][transpose_9x1])
end


function dyΦdμ!(kinetic_variables)
    kinetic_variables[58:66] = (2/((kinetic_variables[1]*M*kinetic_variables[24])^2))*(h3*kinetic_variables[35:43] + h4*kinetic_variables[35:43][transpose_9x1])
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
    dyΦdμ!(kinetic_variables)
    volumetric_part_of_plastic_flow!(kinetic_variables)
end


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:20] = current_state_variables[1:20]
    trial_state_variables[21] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # If the increment of volumetric strain is zero, then the solid fraction is constant (we use a small numeric value for consistency with libplast code)
    if (ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]) <= 1e-12
        trial_state_variables[2] = current_state_variables[2]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        a = h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9])
        b = (1 - h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]))*kinetic_variables[3] - kinetic_variables[4]
        c = -1*(kinetic_variables[3] - kinetic_variables[4])*current_state_variables[2]
        trial_state_variables[2] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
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
    residual[1] = new_state_variables[1] - trial_state_variables[1] - h_step*new_state_variables[21]*kinetic_variables_from_preallocation[48]
    residual[2] = new_state_variables[2] - trial_state_variables[2] - h_step*new_state_variables[21]*new_state_variables[2]*kinetic_variables_from_preallocation[4]*kinetic_variables_from_preallocation[67]
    residual[3:11] = new_state_variables[3:11] - trial_state_variables[3:11] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[49:57]
    residual[12:20] = new_state_variables[12:20] - trial_state_variables[12:20] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[58:66]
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


# Write a function that loops and adds increments until convergence is reached
function elastic_prediction_stress_control!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[:] = current_state_variables[:]
    trial_state_variables[21] = 0.0
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # Get the known strain increment
    Δε_full = h_step*ε_t_dot
    Δε_K = Δε_full[.!stress_control_vector]
    if abs(Δε_full[1] + Δε_full[5] + Δε_full[9]) <= 1e-12
        trial_state_variables[2] = current_state_variables[2]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        a = Δε_full[1] + Δε_full[5] + Δε_full[9]
        b = (1 - (Δε_full[1] + Δε_full[5] + Δε_full[9]))*kinetic_variables[3] - kinetic_variables[4]
        c = -1*(kinetic_variables[3] - kinetic_variables[4])*current_state_variables[2]
        trial_state_variables[2] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
    end
    # Get initial estimate of stress increment
    dΨ!(dΨ_val, trial_state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    Δσ_measured_full = kinetic_variables[6:23] - σ_at_previous_time_step
    Δσ_measured = Δσ_measured_full[stress_control_vector]
    Δσ_K = σ_dot[stress_control_vector]*h_step
    residual = Δσ_measured - Δσ_K
    println("residual is ", residual)
    # Now loop until the residual is small
    if norm(residual) > 1e-5
        # Get the incremental elastic stiffness matrix and slice it into the parts we need
        E_matrix_val = E_matrix(trial_state_variables)
        E_KK = E_matrix_val[stress_control_vector, .!stress_control_vector]
        E_KU = E_matrix_val[stress_control_vector, stress_control_vector]
        println("E_KU is ", E_KU)
        E_KU_inv = inv(E_matrix_val[stress_control_vector, stress_control_vector])
        # Get the strain increment via inversion
        Δε_u = E_KU_inv*(Δσ_K - E_KK*Δε_K)
        # Add the increment to the trial state variables
        trial_state_variables[extended_stress_control_vector] += Δε_u
        Δε_full = trial_state_variables[3:20] - current_state_variables[3:20]
        if abs(Δε_full[1] + Δε_full[5] + Δε_full[9]) <= 1e-12
            trial_state_variables[2] = current_state_variables[2]
        else
            # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
            a = Δε_full[1] + Δε_full[5] + Δε_full[9]
            b = (1 - (Δε_full[1] + Δε_full[5] + Δε_full[9]))*kinetic_variables[3] - kinetic_variables[4]
            c = -1*(kinetic_variables[3] - kinetic_variables[4])*current_state_variables[2]
            trial_state_variables[2] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
        end
        # Update the gradient of Ψ and the kinetic variables with the new trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Get the new measured stress increment
        Δσ_measured_full = kinetic_variables[6:23] - σ_at_previous_time_step
        Δσ_measured = Δσ_measured_full[stress_control_vector]
        residual = Δσ_measured - Δσ_K
        println("residual is ", residual)
        readline()
    end
end


# Now write a function that does the elastic prediction under stress control
function elastic_prediction_stress_control_version_2(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, stress_control_vector, σ_dot, σ_at_previous_time_step, extended_stress_control_vector)
    # Set the trial state to the current state and set λ = 0
    trial_state_variables[1:21] = current_state_variables[1:21]
    trial_state_variables[21] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # Get the initial guess of the unknown new elastic strains and curvatures
    #ε_u = trial_state_variables[extended_stress_control_vector]
    # Establish the problem for NonlinearSolve to solve
    prob = NonlinearProblem(elastic_stress_control_residual!, trial_state_variables, (current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector, DiffCache(dΨ_val), DiffCache(kinetic_variables)))
    # Solve the problem
    elastic_solution = solve(prob, LevenbergMarquardt())#NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12, verbose = false)
    # Check the quality of the solution, and if it is good, update the trial state variables
    if SciMLBase.successful_retcode(elastic_solution)
        trial_state_variables[extended_stress_control_vector] = elastic_solution.u
    else
        println("elastic solution retcode is ", elastic_solution.retcode)
        ErrorException("retcode is not Success, terminating")
    end
    return trial_state_variables
end


# Write a third attempt at the elastic prediction under stress control
function elastic_prediction_stress_control_residual_version_3!(residual, trial_state_variables, (dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Protect against NaN values breaking the system
    trial_state_variables[isnan.(trial_state_variables)] = current_state_variables[isnan.(trial_state_variables)]
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, trial_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, trial_state_variables)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_from_preallocation, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    new_kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, trial_state_variables)
    Δε_v = h_step*(trial_state_variables[3] + trial_state_variables[7] + trial_state_variables[11] - current_state_variables[3] - current_state_variables[7] - current_state_variables[11])
    # Calculate the residual of the fully implicit problem using the trial state
    residual[2] = trial_state_variables[2] - current_state_variables[2] - trial_state_variables[2]*(1 - kinetic_variables_from_preallocation[4])*Δε_v
    println("residual is, ", residual)
    println("extended_stress_control_vector is ", extended_stress_control_vector)
    println("stress_control_vector is ", stress_control_vector)
    println("kinetic_variables_from_preallocation is ", kinetic_variables_from_preallocation)
    println("σ_at_previous_time_step is ", σ_at_previous_time_step)
    println("σ_dot is ", σ_dot)
    readline()
    residual[extended_stress_control_vector] = (kinetic_variables_from_preallocation[6:23] - σ_at_previous_time_step - h_step*σ_dot)[stress_control_vector]
    return nothing
end



# Write a function that gets the residual of the elastic problem under stress control
function inplace_implicit_elastic_solid_fraction_residual_stress_control(solid_fraction_residual, new_state_variables, (dΨ_val, kinetic_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    # Try using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    if any(isnan.(new_state_variables))
        solid_fraction_residual[:] = ones(21)
        return nothing
    else
        println("dΨ_from_preallocation is ", dΨ_from_preallocation)
        println("kinetic_variables_from_preallocation is ", kinetic_variables_from_preallocation)
        println("new_state_variables is ", new_state_variables)
        # Update the gradient of Ψ with the new state variables
        dΨ!(dΨ_from_preallocation, new_state_variables)
        println("dΨ_from_preallocation (after update) is ", dΨ_from_preallocation)
        # Update the kinetic variables with the new state variables
        new_kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
        println("kinetic_variables_from_preallocation (after update) is ", kinetic_variables_from_preallocation)
        # Calculate the residual of the elastic solid fraction evolution equation
        solid_fraction_residual[:] = zeros(Float64, (21))
        solid_fraction_residual[2] = new_state_variables[2] - current_state_variables[2] - new_state_variables[2]*(1 - kinetic_variables_from_preallocation[4])*(new_state_variables[3] + new_state_variables[7] + new_state_variables[11] - current_state_variables[3] - current_state_variables[7] - current_state_variables[11])
        println("solid_fraction_residual[2] is ", solid_fraction_residual[2])
        # Calculate the residual of the stress-controlled entries
        full_stress_residual = (kinetic_variables_from_preallocation[6:23] .- σ_at_previous_time_step .- h_step*σ_dot)/(K_bar*new_state_variables[2])
        println("full_stress_residual is ", full_stress_residual)
        solid_fraction_residual[extended_stress_control_vector] = full_stress_residual[stress_control_vector]
        if any(isnan.(solid_fraction_residual))
            solid_fraction_residual[:] = ones(21)
        end
        println("solid_fraction_residual is ", solid_fraction_residual)
        readline()
        return nothing
    end
end


# Write a function that makes the elastic prediction under stress control
function elastic_prediction_stress_control(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, stress_control_vector, σ_dot, σ_at_previous_time_step, extended_stress_control_vector)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:20] = current_state_variables[1:20]
    trial_state_variables[21] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[3:20] = current_state_variables[3:20] + h_step*ε_t_dot
    # Make a guess of the new value of φ. If the increment of volumetric strain is zero, then the solid fraction is constant (we use a small numeric value for consistency with libplast code)
    if (ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]) <= 1e-12
        trial_state_variables[2] = current_state_variables[2]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        a = h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9])
        b = (1 - h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]))*kinetic_variables[3] - kinetic_variables[4]
        c = -1*(kinetic_variables[3] - kinetic_variables[4])*current_state_variables[2]
        trial_state_variables[2] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
    end
    # Run the elastic solid fraction evolution equation
    prob = NonlinearProblem(elastic_prediction_stress_control_residual_version_3!, trial_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12, verbose = false)
    return sol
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
    residual[1] = new_state_variables[1] - trial_state_variables[1] - h_step*new_state_variables[21]*kinetic_variables_from_preallocation[48]
    residual[2] = (1 - (1 - kinetic_variables_from_preallocation[4])*(new_state_variables[3] + new_state_variables[7] + new_state_variables[11] - current_state_variables[3] - current_state_variables[7] - current_state_variables[11]))*new_state_variables[2] - current_state_variables[2] - h_step*new_state_variables[21]*new_state_variables[2]*kinetic_variables_from_preallocation[4]*kinetic_variables_from_preallocation[67]
    residual[3:11] = new_state_variables[3:11] - trial_state_variables[3:11] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[49:57]
    residual[12:20] = new_state_variables[12:20] - trial_state_variables[12:20] + h_step*new_state_variables[21]*kinetic_variables_from_preallocation[58:66]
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
    elastic_sol = elastic_prediction_stress_control(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, stress_control_vector, σ_dot, σ_at_previous_time_step, extended_stress_control_vector)
    println("elastic_sol is ", elastic_sol)
    readline()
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


# Write a function that initialises the system
function initialise_system(ε_crush, p_frac, uniformity, B_nought, φ_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    φ = φ_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    λ = 0.0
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