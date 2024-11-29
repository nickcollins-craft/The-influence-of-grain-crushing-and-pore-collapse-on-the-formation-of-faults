#= This file holds the nonlinear model functions =#
using NLopt
using ForwardDiff
using NonlinearSolve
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


# Stress-strain stiffness function
function C_e(state_variables)
    C_val = (ε_v_e(state_variables)^n_ε)*C_matrix
    return C_val
end


# Couple-stress-curvature stiffness function
function D_e(state_variables)
    D_val = (ε_v_e(state_variables)^n_ε)*D_matrix
    return D_val
end


# Now we can write Ψ as a function of the state variables
function Ψ(state_variables)
    Ψ_val = state_variables[2]^n_φ*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_e(state_variables)*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_e(state_variables)*state_variables[12:20])
    return Ψ_val
end


# Then, the first derivatives using automatic differentiation
function dΨ(state_variables)
    dΨdγ_val = ForwardDiff.gradient(Ψ, state_variables)
    return dΨdγ_val
end


# Then, the second derivatives, likewise with automatic differentiation
"""THIS ONE MAY NOT BE NEEDED, DEPENDS ON IF I WANT TO HAVE THE LSA FUNCTIONS IN THIS FILE"""
function d²Ψ(state_variables)
    d²Ψdγ²_val = ForwardDiff.hessian(Ψ, state_variables)
    return d²Ψdγ²_val
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[1] = dmax*sqrt(1 - θ_κ*state_variables[1])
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
    # Protect the case of B=1 from causing a divide by zero
    if state_variables[1] == 1.0
        """NEED TO CHECK THIS ONE USING L'HÔPITAL'S RULE"""
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        kinetic_variables[4] = 1
    else
        kinetic_variables[4] = (state_variables[2] - kinetic_variables[2])/(kinetic_variables[3] - kinetic_variables[2])
    end
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, state_variables)
    kinetic_variables[5] = -1*dΨ(state_variables)[1]
    # Put protection against nonsensical values
    if kinetic_variables[5] < 0.0
        kinetic_variables[5] = 0.0
    elseif kinetic_variables[5] == NaN
        kinetic_variables[5] = 0.0
    end
end


# Get τ from the energy potential
function τ!(kinetic_variables, state_variables)
    kinetic_variables[6:14] = dΨ(state_variables)[3:11] + state_variables[2]*(1 - kinetic_variables[4])*dΨ(state_variables)[2]*vectorised_I()
end


# Get μ from the energy potential
function μ!(kinetic_variables, state_variables)
    kinetic_variables[15:23] = dΨ(state_variables)[12:20]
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
    kinetic_variables[44] = sqrt(h1*dot(kinetic_variables[25:33], kinetic_variables[25:33]) + h2*dot(kinetic_variables[25:33], kinetic_variables[25:33][transpose_9x1]) + (1/kinetic_variables[1])^2*(h3*dot(kinetic_variables[35:43], kinetic_variables[35:43]) + h4*dot(kinetic_variables[35:43], kinetic_variables[35:43][transpose_9x1])))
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
    kinetic_variables[45] = sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1]) - ζ*kinetic_variables[4]
end


function y!(kinetic_variables)
    kinetic_variables[46] = kinetic_variables[45]^2 + (kinetic_variables[44]/(M*kinetic_variables[24]))^2 - 1
end


function ω!(kinetic_variables, state_variables)
    kinetic_variables[47] = (π/2)*(1 - kinetic_variables[4]*Heaviside(F!(kinetic_variables, state_variables)))
end


function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[48] = Mac(kinetic_variables[45])*(2*(1 - state_variables[1])/sqrt(kinetic_variables[5]*Ec))*(cos(kinetic_variables[47])^2)
end


function dyΦdτ!(kinetic_variables, state_variables)
    kinetic_variables[49:57] = kinetic_variables[45]*(2*(1 - state_variables[1])/(3*kinetic_variables[24]))*sqrt(kinetic_variables[5]/Ec)*(sin(kinetic_variables[47])^2)*vectorised_I() + (2/((M*kinetic_variables[24])^2))*(h1*kinetic_variables[25:33] + h2*kinetic_variables[25:33][transpose_9x1])
end


function dyΦdμ!(kinetic_variables)
    kinetic_variables[58:66] = (2/((kinetic_variables[1]*M*kinetic_variables[24])^2))*(h3*kinetic_variables[35:43] + h4*kinetic_variables[35:43][transpose_9x1])
end


function volumetric_part_of_plastic_flow!(kinetic_variables)
    kinetic_variables[67] = kinetic_variables[49] + kinetic_variables[53] + kinetic_variables[57]
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, state_variables)
    # We start by updating the internal length scale, the minimum and maximum solid fractions, and the relative solid fraction
    l_e!(kinetic_variables, state_variables)
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    χ!(kinetic_variables, state_variables)
    # Entry 5 is the breakage energy, entries 6:15 are the stress components and entries 16:23 are the couple stress components
    EB!(kinetic_variables, state_variables)
    τ!(kinetic_variables, state_variables)
    μ!(kinetic_variables, state_variables)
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
    y!(kinetic_variables)
    ω!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with B_dot in entry 48, γ_p_dot in entries 49:57 and κ_p_dot in entries 58:66. The volumetric part of γ_p_dot is in entry 67
    dyΦdEB!(kinetic_variables, state_variables)
    dyΦdτ!(kinetic_variables, state_variables)
    dyΦdμ!(kinetic_variables)
    volumetric_part_of_plastic_flow!(kinetic_variables)
end


function φ_elastic_evolution_func(new_φ, arguments)
    # First part of the arguments is the new state variables, second part is the current state variables
    new_φ = new_φ*(1 - χ!(([arguments[1][1], new_φ])))*(ε_v_e(arguments[1][3:11]) - ε_v_e(arguments[2][3:11]))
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
    prob = NonlinearProblem(φ_elastic_evolution_func, new_φ, (new_state_variables, current_state_variables))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))))
    # Replace the φ in the new state variables
    new_state_variables[2] = sol.u
    return new_state_variables
end


# Write a function that evaluates the residual of the fully implicit problem in-place
function inplace_implicit_return_map_residual!(residual, new_state, parameters)
    # Update the kinetic variables (first element of the parameters) with the new state variables
    new_kinetic_variables!(parameters[1], new_state)
    # Calculate the residual of the fully implicit problem using the trial state (second element of the parameters)
    residual[1] = new_state[1] - parameters[2][1] - h_step*new_state[21]*parameters[1][48]
    residual[2] = new_state[2] - parameters[2][2] - h_step*new_state[21]*new_state[2]*parameters[1][4]*parameters[1][67]
    residual[3:11] = new_state[3:11] - parameters[2][3:11] + h_step*new_state[21]*parameters[1][49:57]
    residual[12:20] = new_state[12:20] - parameters[2][12:20] + h_step*new_state[21]*parameters[1][58:66]
    residual[21] = parameters[1][46]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem
function implicit_return_map(new_state, kinetic_variables, trial_state)
    # Set the initial state to the trial state, but with λ = 1
    new_state[1:20] = trial_state[1:20]
    new_state[21] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual!, eltype(kinetic_variables).(new_state), (kinetic_variables, trial_state))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))))
    return sol.u
end


# Write the one-step predictor-corrector algorithm
function one_step_predictor_corrector(new_state_variables, current_state_variables, kinetic_variables, ε_t_dot)
    # First, predict the elastic evolution
    trial_state_variables = elastic_prediction(new_state_variables, current_state_variables, ε_t_dot)
    # Check the yield surface
    if kinetic_variables[46] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables = trial_state_variables
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        new_state_variables = implicit_return_map(new_state_variables, kinetic_variables, trial_state_variables)
    end
    return new_state_variables
end


# Write a function that returns a residual of the stress-controlled entries after the fully implicit return map
function implicit_return_map_stress_residual(stress_entries, new_state, current_state, new_kinetic_variables, current_kinetic_variables, ε_t_dot, stress_control_vector, σ_dot)
    # Insert the stress-controlled entries into the ε_t_dot vector
    ε_t_dot[stress_control_vector] = stress_entries
    # Run the predictor-corrector algorithm
    new_state = one_step_predictor_corrector(new_state, current_state, new_kinetic_variables, ε_t_dot)
    # Calculate the stress rate residual
    σ_residual_full = σ_from_Ψ(new_kinetic_variables, new_state) - σ_from_Ψ(current_kinetic_variables, current_state) - h_step*σ_dot
    # Get the norm of the stress-controlled entries
    residual = norm(σ_residual_full[stress_control_vector])
    return residual
end


# Write a function that can be used for stress-control. 
function implicit_return_map_stress_control_wrapper_function(new_state, current_state, new_kinetic_variables, current_kinetic_variables, ε_t_dot, stress_control_vector, σ_dot)
    if sum(stress_control_vector) == 0
        # If the stress control vector is all false, we can directly apply the one-step predictor-corrector algorithm
        new_state = one_step_predictor_corrector(new_state, current_state, new_kinetic_variables, ε_t_dot)
    else
        # In the case of stress control, we need to use optimisation to find the strain rates thtat satisfy the stress rate
        # The initial guess is simply the current values of the stress-controlled entries
        initial_guess = ε_t_dot[stress_control_vector]
        # Now run the optimisation
        opt = Opt(:LN_NELDERMEAD, sum(stress_control_vector))
        # Define the function to minimise
        opt.min_objective = (stress_entries, grad) -> implicit_return_map_stress_residual(stress_entries, new_state, current_state, new_kinetic_variables, current_kinetic_variables, ε_t_dot, stress_control_vector, σ_dot)
        opt.ftol_abs = 1e-11
        (minf, optimal_ε_t, ret) = optimize(opt, initial_guess)
        # Inser the optimal value of the stress-controlled entries into the ε_t_dot vector and run the predictor-corrector algorithm one final time
        ε_t_dot[stress_control_vector] = optimal_ε_t
        new_state = one_step_predictor_corrector(new_state, current_state, new_kinetic_variables, ε_t_dot)
    end
    return new_state, ε_t_dot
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