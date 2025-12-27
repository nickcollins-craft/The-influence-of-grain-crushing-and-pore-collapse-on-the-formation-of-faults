#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to integrate the Cosserat Breakage Mechanics model under arbitrary boundary conditions i.e. with stress, strain or mixed controls. The model is described in the paper "A Cosserat Breakage Mechanics model for brittle granular media", by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020).
Published version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
Open access version: https://hal.science/hal-03120686v1 =#
using FileIO
using ProgressMeter
using JLD2


# Import the necessary functions and parameters
include("original_CBM_material_parameters.jl")
include("original_CBM_model_functions.jl")

# Print what we're doing
println("loadtype = ", load_type, " ω = ", ω, " p_target = ", p_target)

# Initialise the model
γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector = initialise_system(p_target, B_nought, load_type, γ_t_dot_applied)


# Run the loading protocol
function loading_protocol(γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector)
    # Declare storage vectors for the state variables (we treat λ as a state variable for numerical purposes, even though it is not a state variable in the sense of the model)
    γ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    B_vals = zeros(Float64, (n_timesteps + 1))
    λ_vals = zeros(Float64, (n_timesteps + 1))

    # Declare storage vectors for the various quantities we produce in the kinetic variables vector and want to save
    τ_vals = zeros(Float64, (9, n_timesteps + 1))
    μ_vals = zeros(Float64, (9, n_timesteps + 1))
    EB_vals = zeros(Float64, (n_timesteps + 1))
    p_vals = zeros(Float64, (n_timesteps + 1))
    q_vals = zeros(Float64, (n_timesteps + 1))
    y_vals = zeros(Float64, (n_timesteps + 1))

    # Now we declare storage vectors for various other quantities we want to save
    γ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    B_dot_vals = zeros(Float64, (n_timesteps + 1))
    γ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    ε_v_p_dot_vals = zeros(Float64, (n_timesteps + 1))
    γ_s_p_dot_vals = zeros(Float64, (n_timesteps + 1))
    ρ_vals = zeros(Float64, (n_timesteps + 1))
    I_vals = zeros(Float64, (3, 3, n_timesteps + 1))
    ε_v_e_vals = zeros(Float64, (n_timesteps + 1))
    ε_v_p_vals = zeros(Float64, (n_timesteps + 1))
    ε_v_t_vals = zeros(Float64, (n_timesteps + 1))

    # Initialise the current state, the new state and the trial state
    current_state_variables = vcat(γ_e, κ_e, [B], [λ])
    new_state_variables = zeros(Float64, (20))
    trial_state_variables = zeros(Float64, (20))
    # Define ε_t_dot and σ_dot
    ε_t_dot = vcat(γ_t_dot, κ_t_dot)
    σ_dot = vcat(τ_dot, μ_dot)
    # Construct the dΨ and kinetic variables vectors and initialise them
    dΨ_val = zeros(Float64, (20))
    kinetic_variables = zeros(Float64, (61))
    dΨ!(dΨ_val, current_state_variables)
    kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
    # Construct the extended stress control vector
    extended_stress_control_vector = vcat(stress_control_vector, [false, false])
    # Get the initial values of the total stresses
    σ_original = kinetic_variables[1:9]

    # Save the initial values of the state variables
    γ_e_vals[:, 1] = current_state_variables[1:9]
    κ_e_vals[:, 1] = current_state_variables[10:18]
    B_vals[1] = current_state_variables[19]

    # Then save any other quantities that could or should be non-zero at initialisation
    τ_vals[:, 1] = kinetic_variables[1:9]
    μ_vals[:, 1] = kinetic_variables[10:18]
    EB_vals[1] = kinetic_variables[19]
    p_vals[1] = kinetic_variables[20]
    q_vals[1] = kinetic_variables[41]
    y_vals[1] = kinetic_variables[42]
    ρ_vals[1] = ρ_s
    I_vals[:, :, 1] = (π/60)*(1 - θ_I*current_state_variables[19])*ρ_s*(dmax^5)*I(3)
    ε_v_e_vals[1] = ε_v(current_state_variables)
    ε_v_t_vals[1] = ε_v(current_state_variables)
    γ_t_acc_vals[:, 1] = current_state_variables[1:9]
     
    # Now iterate through the time steps
    progress = Progress(length(1:n_timesteps), color=:white)
    for time_step in 1:n_timesteps
        # Get the (generalised) stresses at the previous time step
        σ_at_previous_time_step = σ_analytical((time_step - 1)*h_step, load_type, σ_dot, σ_original)
        # Apply the predictor-corrector method to find the new state variables
        new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)

        # Make sure that dΨ and kinetic variables are updated (they should be anyway, this is insurance)
        dΨ!(dΨ_val, new_state_variables)
        kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)

        # Get the increments of the state variables
        γ_e_dot = (new_state_variables[1:9] - current_state_variables[1:9])/h_step
        κ_e_dot = (new_state_variables[10:18] - current_state_variables[10:18])/h_step
        B_dot = (new_state_variables[19] - current_state_variables[19])/h_step
        # Get the increments of the plastic parts of the strains and curvatures
        γ_p_dot = new_state_variables[20]*kinetic_variables[43:51]
        κ_p_dot = new_state_variables[20]*kinetic_variables[52:60]
        # Get the total increments and insert into ε_t_dot (taking care only to replace the unknown values)
        γ_t_dot = γ_e_dot + γ_p_dot
        κ_t_dot = κ_e_dot + κ_p_dot
        ε_t_dot_composed = vcat(γ_t_dot, κ_t_dot)
        ε_t_dot[stress_control_vector] = ε_t_dot_composed[stress_control_vector]

        # Update the system
        current_state_variables[:] = new_state_variables[:]

        # Save the (augmented) state variables
        γ_e_vals[:, time_step + 1] = current_state_variables[1:9]
        κ_e_vals[:, time_step + 1] = current_state_variables[10:18]
        B_vals[time_step + 1] = current_state_variables[19]
        λ_vals[time_step + 1] = current_state_variables[20]
        
        # Save the kinetic variables that we want
        τ_vals[:, time_step + 1] = kinetic_variables[1:9]
        μ_vals[:, time_step + 1] = kinetic_variables[10:18]
        EB_vals[time_step + 1] = kinetic_variables[19]
        p_vals[time_step + 1] = kinetic_variables[20]
        q_vals[time_step + 1] = kinetic_variables[41]
        y_vals[time_step + 1] = kinetic_variables[42]

        # Save the other quantities we want
        γ_e_dot_vals[:, time_step + 1] = γ_e_dot
        γ_p_dot_vals[:, time_step + 1] = γ_p_dot
        γ_t_dot_vals[:, time_step + 1] = γ_t_dot
        γ_p_acc_vals[:, time_step + 1] = γ_p_acc_vals[:, time_step] + h_step*γ_p_dot
        γ_t_acc_vals[:, time_step + 1] = γ_t_acc_vals[:, time_step] + h_step*γ_t_dot
        κ_e_dot_vals[:, time_step + 1] = κ_e_dot
        κ_p_dot_vals[:, time_step + 1] = κ_p_dot
        κ_t_dot_vals[:, time_step + 1] = κ_t_dot
        κ_p_acc_vals[:, time_step + 1] = κ_p_acc_vals[:, time_step] + h_step*κ_p_dot
        κ_t_acc_vals[:, time_step + 1] = κ_t_acc_vals[:, time_step] + h_step*κ_t_dot
        ε_v_p_dot_vals[time_step + 1] = ε_v(γ_p_dot)
        γ_s_p_dot_vals[time_step + 1] = γ_s(kinetic_variables, vcat(γ_p_dot, κ_p_dot))
        B_dot_vals[time_step + 1] = B_dot
        ρ_vals[time_step + 1] = ρ_s
        I_vals[:, :, time_step + 1] = (π/60)*(1 - θ_I*current_state_variables[19])*ρ_s*(dmax^5)*I(3)
        ε_v_e_vals[time_step + 1] = ε_v(current_state_variables)
        ε_v_p_vals[time_step + 1] = ε_v(γ_p_acc_vals[:, time_step + 1])
        ε_v_t_vals[time_step + 1] = ε_v(γ_t_acc_vals[:, time_step + 1])

        # Update the progress bar
        next!(progress)
    end
    # Do some reshaping and return the results
    γ_e_vals = reshape(γ_e_vals, (3, 3, n_timesteps + 1))
    κ_e_vals = reshape(κ_e_vals, (3, 3, n_timesteps + 1))
    τ_vals = reshape(τ_vals, (3, 3, n_timesteps + 1))
    μ_vals = reshape(μ_vals, (3, 3, n_timesteps + 1))
    γ_e_dot_vals = reshape(γ_e_dot_vals, (3, 3, n_timesteps + 1))
    γ_p_dot_vals = reshape(γ_p_dot_vals, (3, 3, n_timesteps + 1))
    γ_t_dot_vals = reshape(γ_t_dot_vals, (3, 3, n_timesteps + 1))
    γ_p_acc_vals = reshape(γ_p_acc_vals, (3, 3, n_timesteps + 1))
    γ_t_acc_vals = reshape(γ_t_acc_vals, (3, 3, n_timesteps + 1))
    κ_e_dot_vals = reshape(κ_e_dot_vals, (3, 3, n_timesteps + 1))
    κ_p_dot_vals = reshape(κ_p_dot_vals, (3, 3, n_timesteps + 1))
    κ_t_dot_vals = reshape(κ_t_dot_vals, (3, 3, n_timesteps + 1))
    κ_p_acc_vals = reshape(κ_p_acc_vals, (3, 3, n_timesteps + 1))
    κ_t_acc_vals = reshape(κ_t_acc_vals, (3, 3, n_timesteps + 1))
    # Create a dictionary to hold the results
    results = Dict("γ_e_res"=>γ_e_vals, "κ_e_res"=>κ_e_vals, "Bres"=>B_vals, "λres"=>λ_vals, "τres"=>τ_vals, "μres"=>μ_vals, "EBres"=>EB_vals, "pres"=>p_vals, "qres"=>q_vals, "yres"=>y_vals, "γ_e_dot_res"=>γ_e_dot_vals, "γ_p_dot_res"=>γ_p_dot_vals, "γ_t_dot_res"=>γ_t_dot_vals, "γ_p_accumulated_res"=>γ_p_acc_vals, "γ_t_accumulated_res"=>γ_t_acc_vals, "κ_e_dot_res"=>κ_e_dot_vals, "κ_p_dot_res"=>κ_p_dot_vals, "κ_t_dot_res"=>κ_t_dot_vals, "κ_p_accumulated_res"=>κ_p_acc_vals, "κ_t_accumulated_res"=>κ_t_acc_vals, "ε_v_p_dot_res"=>ε_v_p_dot_vals, "γ_s_p_dot_res"=>γ_s_p_dot_vals, "B_dot_res"=>B_dot_vals, "ρres"=>ρ_vals, "I_res"=>I_vals, "ε_v_e_res"=>ε_v_e_vals, "ε_v_p_res"=>ε_v_p_vals, "ε_v_t_res"=>ε_v_t_vals, "time_vec"=>(1:n_timesteps + 1))
    return results
end


# Get the results of the simulation
results = loading_protocol(γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector)

# Now save them
save(integration_save_filename, results)
