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
include("original_CBM_model_LSA_functions.jl")

# Initialise the system
B, γ_e, κ_e, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector = initialise_system(ε_crush, p_frac, uniformity, B_nought, load_type, γ_t_dot_applied)
println("B = ", B)
println("γ_e = ", γ_e)
println("γ_t_dot = ", γ_t_dot)
readline()


# Specify the classical hyperplastic model loading protocol, using a predictor-corrector method
function loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector, B, λ)
    # Declare storage vectors for the various quantities
    τ_vals = zeros(Float64, (9, n_timesteps + 1))
    μ_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    ε_v_e_vals = zeros(Float64, (n_timesteps + 1))
    y_vals = zeros(Float64, (n_timesteps + 1))
    γ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    p_vals = zeros(Float64, (n_timesteps + 1))
    q_vals = zeros(Float64, (n_timesteps + 1))
    B_vals = zeros(Float64, (n_timesteps + 1))
    B_dot_vals = zeros(Float64, (n_timesteps + 1))
    EB_vals = zeros(Float64, (n_timesteps + 1))
    λ_vals = zeros(Float64, (n_timesteps + 1))
    I_vals = zeros(Float64, (3, 3, n_timesteps + 1))
    ρ_vals = zeros(Float64, (n_timesteps + 1))
    # Declare a holding value for the plastic and total strains and curvatures
    γ_p_accumulated = zeros(Float64, (9))
    γ_t_accumulated = zeros(Float64, (9))
    κ_p_accumulated = zeros(Float64, (9))
    κ_t_accumulated = zeros(Float64, (9))
    # Declare storage matrices for the incremental stiffnesses
    Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))

    # Initialise the current state, the new state and the trial state
    current_state_variables = vcat([B], γ_e, κ_e, [λ])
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
    extended_stress_control_vector = vcat([false], stress_control_vector, [false])

    # Save the initial values of quantities that could/should be non-zero
    B_vals[1] = current_state_variables[1]
    γ_e_vals[:, 1] = current_state_variables[2:10]
    κ_e_vals[:, 1] = current_state_variables[11:19]
    λ_vals[1] = current_state_variables[20]
    ε_v_e_vals[1] = ε_v_e(current_state_variables)
    EB_vals[1] = kinetic_variables[2]
    τ_vals[:, 1] = kinetic_variables[3:11]
    μ_vals[:, 1] = kinetic_variables[12:20]
    σ_original = kinetic_variables[3:20]
    p_vals[1] = kinetic_variables[21]
    q_vals[1] = kinetic_variables[41]
    y_vals[1] = kinetic_variables[42]
    ρ_vals[1] = ρ_s
    I_vals[:, :, 1] = (π/60)*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
    Eep_vals[:, :, 1] = Eepfunc(current_state_variables)
    Fep_vals[:, :, 1] = Fepfunc(current_state_variables)
    Kep_vals[:, :, 1] = Kepfunc(current_state_variables)
    Mep_vals[:, :, 1] = Mepfunc(current_state_variables)
    for time_step in ProgressBar(1:n_timesteps)
        # Get the (generalised) stresses at the previous time step
        σ_at_previous_time_step = σ_analytical((time_step - 1)*h_step, load_type, σ_dot, σ_original)
        # Apply the predictor-corrector method to find the new state variables
        new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        # Get the increments of the state variables
        B_dot = (new_state_variables[1] - current_state_variables[1])/h_step
        γ_e_dot = (new_state_variables[2:10] - current_state_variables[2:10])/h_step
        κ_e_dot = (new_state_variables[11:19] - current_state_variables[11:19])/h_step
        # Make sure that dΨ and kinetic variables are updated (should be anyway, this is insurance)
        dΨ!(dΨ_val, new_state_variables)
        new_kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)
        # Get the increments of the plastic parts
        γ_p_dot = new_state_variables[20]*kinetic_variables[44:52]
        κ_p_dot = new_state_variables[20]*kinetic_variables[53:61]
        # Get the total increments and insert into ε_t_dot (taking care only to replace the unknown values)
        γ_t_dot = γ_e_dot + γ_p_dot
        κ_t_dot = κ_e_dot + κ_p_dot
        ε_t_dot_composed = vcat(γ_t_dot, κ_t_dot)
        ε_t_dot[stress_control_vector] = ε_t_dot_composed[stress_control_vector]
        # Accumulate the plastic and total parts
        γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot
        γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
        κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot
        κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot

        # Update the system
        current_state_variables[:] = new_state_variables[:]

        # Save everything
        # Save everything
        B_vals[time_step + 1] = current_state_variables[1]
        γ_e_vals[:, time_step + 1] = current_state_variables[2:10]
        κ_e_vals[:, time_step + 1] = current_state_variables[11:19]
        λ_vals[time_step + 1] = current_state_variables[20]
        ε_v_e_vals[time_step + 1] = ε_v_e(current_state_variables)
        EB_vals[time_step + 1] = kinetic_variables[2]
        τ_vals[:, time_step + 1] = kinetic_variables[3:11]
        μ_vals[:, time_step + 1] = kinetic_variables[12:20]
        p_vals[time_step + 1] = kinetic_variables[21]
        q_vals[time_step + 1] = kinetic_variables[41]
        y_vals[time_step + 1] = kinetic_variables[42]
        ρ_vals[time_step + 1] = ρ_s
        I_vals[:, :, time_step + 1] = (π/60)*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
        B_dot_vals[time_step + 1] = B_dot
        γ_e_dot_vals[:, time_step + 1] = γ_e_dot
        γ_p_dot_vals[:, time_step + 1] = γ_p_dot
        γ_t_dot_vals[:, time_step + 1] = γ_t_dot
        γ_p_acc_vals[:, time_step + 1] = γ_p_accumulated
        γ_t_acc_vals[:, time_step + 1] = γ_t_accumulated
        κ_e_dot_vals[:, time_step + 1] = κ_e_dot
        κ_p_dot_vals[:, time_step + 1] = κ_p_dot
        κ_t_dot_vals[:, time_step + 1] = κ_t_dot
        κ_p_acc_vals[:, time_step + 1] = κ_p_accumulated
        κ_t_acc_vals[:, time_step + 1] = κ_t_accumulated
        # Save all the incremental tensors as well
        Eep_vals[:, :, time_step + 1] = Eepfunc(current_state_variables)
        Fep_vals[:, :, time_step + 1] = Fepfunc(current_state_variables)
        Kep_vals[:, :, time_step + 1] = Kepfunc(current_state_variables)
        Mep_vals[:, :, time_step + 1] = Mepfunc(current_state_variables)
    end
    return τ_vals, μ_vals, γ_e_vals, ε_v_e_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, EB_vals, λ_vals, ρ_vals, I_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


# Get the results of the simulation
results = loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector, B, λ)
τres = reshape(results[1], (3, 3, n_timesteps + 1))
μres = reshape(results[2], (3, 3, n_timesteps + 1))
γeres = reshape(results[3], (3, 3, n_timesteps + 1))
εveres = results[4]
κeres = reshape(results[5], (3, 3, n_timesteps + 1))
yres = results[6]
γedotres = reshape(results[7], (3, 3, n_timesteps + 1))
γpdotres = reshape(results[8], (3, 3, n_timesteps + 1))
γtdotres = reshape(results[9], (3, 3, n_timesteps + 1))
γpres = reshape(results[10], (3, 3, n_timesteps + 1))
γtotres = reshape(results[11], (3, 3, n_timesteps + 1))
κedotres = reshape(results[12], (3, 3, n_timesteps + 1))
κpdotres = reshape(results[13], (3, 3, n_timesteps + 1))
κtdotres = reshape(results[14], (3, 3, n_timesteps + 1))
κpres = reshape(results[15], (3, 3, n_timesteps + 1))
κtotres = reshape(results[16], (3, 3, n_timesteps + 1))
pres = results[17]
qres = results[18]
Bres = results[19]
Bdotres = results[20]
EBres = results[21]
λres = results[22]
ρres = results[23]
Ires = results[24]
Eepres = reshape(results[25], (3, 3, 3, 3, n_timesteps + 1))
Fepres = reshape(results[26], (3, 3, 3, 3, n_timesteps + 1))
Kepres = reshape(results[27], (3, 3, 3, 3, n_timesteps + 1))
Mepres = reshape(results[28], (3, 3, 3, 3, n_timesteps + 1))
time_vec = 1:n_timesteps + 1

# Now save them
save(integration_save_filename, Dict("Bres"=>Bres, "γeres"=>γeres,"κeres"=>κeres, "τres"=>τres, "μres"=>μres, "pres"=>pres, "qres"=>qres,"yres"=>yres, "EBres"=>EBres, "Eepres"=>Eepres, "Fepres"=>Fepres, "Kepres"=>Kepres, "Mepres"=>Mepres, "γtotres"=>γtotres, "κtotres"=>κtotres, "γpres"=>γpres, "κpres"=>κpres, "γedotres"=>γedotres, "γpdotres"=>γpdotres, "γtdotres"=>γtdotres, "κedotres"=>κedotres, "κpdotres"=>κpdotres, "κtdotres"=>κtdotres, "Bdotres"=>Bdotres, "λres"=>λres, "Ires"=>Ires, "ρres"=>ρres, "time_vec"=>time_vec))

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
#p7 = plot(time_vec, φres, xlabel=L"$t$", ylabel=L"$\phi$",label="")
#p8 = plot(time_vec, χres, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
#p10 = plot(time_vec, Fres, xlabel=L"$t$", ylabel=L"$F$", label="")

plot(p1, p2, p3, p4, p5, p6, p9, layout = (4, 2))
