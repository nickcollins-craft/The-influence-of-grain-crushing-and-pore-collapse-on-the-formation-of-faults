#= This is a code to integrate the Cosserat Breakage Mechanics model under arbitrary boundary conditions i.e. with stress, strain or mixed controls. 
 The file contains two models, a classical hyperplastic model and an h²plasticity model, both described in the paper "A Cosserat Breakage Mechanics model for brittle granular media",
 by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020). 
 Publsihed version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
 Open access version: https://hal.science/hal-03120686v1 =#

 # Import the necessary packages
 using Revise
 using Plots
 using LaTeXStrings
 using FileIO
 using LinearAlgebra
 using ProgressBars
 using JLD2


# Import the necessary functions and parameters
include("original_CBM_material_parameters.jl")
include("original_CBM_model_functions.jl")
#include("original_CBM_model_LSA_functions.jl")

# Initialise the system
γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector = initialise_system(p_target, B_nought, load_type, γ_t_dot_applied)

println("target strain = ", γ_t_dot_applied*tmax)
println("γ_e = ", γ_e)
readline()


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
    
    # Declare storage matrices for the incremental stiffnesses
    #Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))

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
    new_kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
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
    I_vals[:, :, 1] = (π/60)*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
    ε_v_e_vals[1] = ε_v(current_state_variables)
    ε_v_t_vals[1] = ε_v(current_state_variables)
    γ_t_acc_vals[:, 1] = current_state_variables[1:9]
     
    #Eep_vals[:, :, 1] = Eepfunc(current_state_variables)
    #Fep_vals[:, :, 1] = Fepfunc(current_state_variables)
    #Kep_vals[:, :, 1] = Kepfunc(current_state_variables)
    #Mep_vals[:, :, 1] = Mepfunc(current_state_variables)
    for time_step in ProgressBar(1:n_timesteps)
        # Get the (generalised) stresses at the previous time step
        σ_at_previous_time_step = σ_analytical((time_step - 1)*h_step, load_type, σ_dot, σ_original)
        # Apply the predictor-corrector method to find the new state variables
        new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)

        # Make sure that dΨ and kinetic variables are updated (should be anyway, this is insurance)
        dΨ!(dΨ_val, new_state_variables)
        new_kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)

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
        γ_p_acc_vals[:, time_step + 1] =  γ_p_acc_vals[:, time_step] + h_step*γ_p_dot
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
        I_vals[:, :, time_step + 1] = (π/60)*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
        ε_v_e_vals[time_step + 1] = ε_v(current_state_variables)
        ε_v_p_vals[time_step + 1] = ε_v(γ_p_acc_vals)
        ε_v_t_vals[time_step + 1] = ε_v(γ_t_acc_vals)
        # Save all the incremental tensors as well
        #Eep_vals[:, :, time_step + 1] = Eepfunc(current_state_variables)
        #Fep_vals[:, :, time_step + 1] = Fepfunc(current_state_variables)
        #Kep_vals[:, :, time_step + 1] = Kepfunc(current_state_variables)
        #Mep_vals[:, :, time_step + 1] = Mepfunc(current_state_variables)
    end
    return γ_e_vals, κ_e_vals, B_vals, λ_vals, τ_vals, μ_vals, EB_vals, p_vals, q_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, ε_v_p_dot_vals, γ_s_p_dot_vals, B_dot_vals, ρ_vals, I_vals, ε_v_e_vals, ε_v_p_vals, ε_v_t_vals#, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


# Get the results of the simulation
results = loading_protocol(γ_e, κ_e, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector)
γeres = reshape(results[1], (3, 3, n_timesteps + 1))
κeres = reshape(results[2], (3, 3, n_timesteps + 1))
Bres = results[3]
λres = results[4]
τres = reshape(results[5], (3, 3, n_timesteps + 1))
μres = reshape(results[6], (3, 3, n_timesteps + 1))
EBres = results[7]
pres = results[8]
qres = results[9]
yres = results[10]
γedotres = reshape(results[11], (3, 3, n_timesteps + 1))
γpdotres = reshape(results[12], (3, 3, n_timesteps + 1))
γtdotres = reshape(results[13], (3, 3, n_timesteps + 1))
γpres = reshape(results[14], (3, 3, n_timesteps + 1))
γtotres = reshape(results[15], (3, 3, n_timesteps + 1))
κedotres = reshape(results[16], (3, 3, n_timesteps + 1))
κpdotres = reshape(results[17], (3, 3, n_timesteps + 1))
κtdotres = reshape(results[18], (3, 3, n_timesteps + 1))
κpres = reshape(results[19], (3, 3, n_timesteps + 1))
κtotres = reshape(results[20], (3, 3, n_timesteps + 1))
εvpdotres = results[21]
γspdotres = results[22]
Bdotres = results[23]
ρres = results[24]
Ires = results[25]
εveres = results[26]
εvpres = results[27]
εvtres = results[28]
time_vec = 1:n_timesteps + 1

# Now save them
#save(integration_save_filename, Dict(
#    "γ_e_res"=>γeres, "κ_e_res"=>κeres, "Bres"=>Bres, "λres"=>λres, "τres"=>τres, "μres"=>μres, "EBres"=>EBres, "pres"=>pres, "qres"=>qres, "yres"=>yres, "ωres"=>ωres, "γ_e_dot_res"=>γedotres, "γ_p_dot_res"=>γpdotres, "γ_t_dot_res"=>γtdotres, "γ_p_accumulated_res"=>γpres, "γ_t_accumulated_res"=>γtotres, "κ_e_dot_res"=>κedotres, "κ_p_dot_res"=>κpdotres, "κ_t_dot_res"=>κtdotres, "κ_p_accumulated_res"=>κpres, "κ_t_accumulated_res"=>κtotres, "ε_v_p_dot_res"=>εvpdotres, "γ_s_p_dot_res"=>γspdotres, "B_dot_res"=>Bdotres, "ρres"=>ρres, "I_res"=>Ires, "ε_v_e_res"=>εveres, "ε_v_p_res"=>εvpres, "ε_v_t_res"=>εvtres, "time_vec"=>time_vec)
#    )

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
p7 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")

plot(p1, p2, p3, p4, p5, p6, p7, layout = (4, 2))
