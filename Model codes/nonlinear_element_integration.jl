#=This file instantiates a particular loading protocol and solves the model equations for the given loading protocol, saves the results, then plots them=#
using Revise
using Plots
using LaTeXStrings
using FileIO
using LinearAlgebra
using ProgressBars
# Add BenchmarkTools for performance testing
using BenchmarkTools
include("nonlinear_material_parameters.jl")
include("nonlinear_model_functions.jl")
include("lsa_functions.jl")

# Print what we're doing
println("loadtype = ", load_type, " χ = ", χ_nought, " ζ = ", ζ, " p_frac = ", p_frac)


# Initialise the model, setting ε_crush to be ε_ref
B, φ, γ_e, κ_e, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector = initialise_system(0.0075, p_frac, 3, B_nought, φ_nought, load_type, γ_t_dot_applied)
println("target strain = ", γ_t_dot_applied*tmax)


function loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector, B, φ, λ)
    # Declare storage vectors for the various quantities
    τ_vals = zeros(Float64, (9, n_timesteps + 1))
    μ_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_e_v_vals = zeros(Float64, (n_timesteps + 1))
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
    φ_vals = zeros(Float64, (n_timesteps + 1))
    χ_vals = zeros(Float64, (n_timesteps + 1))
    F_vals = zeros(Float64, (n_timesteps + 1))
    EB_vals = zeros(Float64, (n_timesteps + 1))
    ω_vals = zeros(Float64, (n_timesteps + 1))
    λ_vals = zeros(Float64, (n_timesteps + 1))
    φ_dot_vals = zeros(Float64, (n_timesteps + 1))
    I_vals = zeros(Float64, (3, 3, n_timesteps + 1))
    ρ_vals = zeros(Float64, (n_timesteps + 1))
    # Declare a holding value for the plastic and total strains and curvatures
    γ_p_accumulated = zeros(Float64, (9))
    γ_t_accumulated = zeros(Float64, (9))
    κ_p_accumulated = zeros(Float64, (9))
    κ_t_accumulated = zeros(Float64, (9))

    # Initialise the current state, the new state and the trial state
    current_state_variables = vcat([B], [φ], γ_e, κ_e, [λ])
    new_state_variables = zeros(Float64, (21))
    trial_state_variables = zeros(Float64, (21))
    # Define ε_t_dot and σ_dot
    ε_t_dot = vcat(γ_t_dot, κ_t_dot)
    σ_dot = vcat(τ_dot, μ_dot)
    # Declare matrices for the instantaneous incremental stiffnesses
    #Eep = zeros(Float64, (9, 9))
    #Fep = zeros(Float64, (9, 9))
    #Kep = zeros(Float64, (9, 9))
    #Mep = zeros(Float64, (9, 9))
    # Declare storage matrices for the incremental stiffnesses
    #Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    #Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))

    # Construct the dΨ and kinetic variables vectors and initialise them
    dΨ_val = zeros(Float64, (21))
    kinetic_variables = zeros(Float64, (67))
    dΨ!(dΨ_val, current_state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
    # Construct the extended stress control vector
    extended_stress_control_vector = vcat([false, false], stress_control_vector, [false])
    for time_step in ProgressBar(1:n_timesteps + 1)
        # Get the (generalised) stresses at the previous time step
        σ_at_previous_time_step = kinetic_variables[6:23]
        # Apply the predictor-corrector method to find the new state variables
        #new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
        new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        # Get the increments of the state variables
        B_dot = (new_state_variables[1] - current_state_variables[1])/h_step
        φ_dot = (new_state_variables[2] - current_state_variables[2])/h_step
        γ_e_dot = (new_state_variables[3:11] - current_state_variables[3:11])/h_step
        κ_e_dot = (new_state_variables[12:20] - current_state_variables[12:20])/h_step
        # Make sure that dΨ and kinetic variables are updated (should be anyway, this is insurance)
        dΨ!(dΨ_val, new_state_variables)
        new_kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)
        # Get the increments of the plastic parts
        γ_p_dot = new_state_variables[21]*kinetic_variables[49:57]
        κ_p_dot = new_state_variables[21]*kinetic_variables[58:66]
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
        B_vals[time_step] = current_state_variables[1]
        φ_vals[time_step] = current_state_variables[2]
        γ_e_vals[:, time_step] = current_state_variables[3:11]
        κ_e_vals[:, time_step] = current_state_variables[12:20]
        λ_vals[time_step] = current_state_variables[21]
        γ_e_v_vals[time_step] = ε_v_e(current_state_variables)
        χ_vals[time_step] = kinetic_variables[4]
        EB_vals[time_step] = kinetic_variables[5]
        τ_vals[:, time_step] = kinetic_variables[6:14]
        μ_vals[:, time_step] = kinetic_variables[15:23]
        p_vals[time_step] = kinetic_variables[24]
        q_vals[time_step] = kinetic_variables[44]
        F_vals[time_step] = kinetic_variables[45]
        y_vals[time_step] = kinetic_variables[46]
        ω_vals[time_step] = kinetic_variables[47]
        ρ_vals[time_step] = current_state_variables[2]*ρ_s
        I_vals[:, :, time_step] = (π/60)*current_state_variables[2]*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
        B_dot_vals[time_step] = B_dot
        φ_dot_vals[time_step] = φ_dot
        γ_e_dot_vals[:, time_step] = γ_e_dot
        γ_p_dot_vals[:, time_step] = γ_p_dot
        γ_t_dot_vals[:, time_step] = γ_t_dot
        γ_p_acc_vals[:, time_step] = γ_p_accumulated
        γ_t_acc_vals[:, time_step] = γ_t_accumulated
        κ_e_dot_vals[:, time_step] = κ_e_dot
        κ_p_dot_vals[:, time_step] = κ_p_dot
        κ_t_dot_vals[:, time_step] = κ_t_dot
        κ_p_acc_vals[:, time_step] = κ_p_accumulated
        κ_t_acc_vals[:, time_step] = κ_t_accumulated
        println("λ = ", λ_func(current_state_variables, γ_t_dot, κ_t_dot))
        #println("dχdφ = ", dχdφ(current_state_variables))
        #println("dEBdγ = ", dEBdγ(current_state_variables))
        #println("dEBdκ = ", dEBdκ(current_state_variables))
        readline()
        #Eep_vals[:, :, time_step] = Eep
        #Fep_vals[:, :, time_step] = Fep
        #Kep_vals[:, :, time_step] = Kep
        #Mep_vals[:, :, time_step] = Mep
    end
    return τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, λ_vals, I_vals, ρ_vals
    #τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, λ_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals, I_vals, ρ_vals
end


results = loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector, B, φ, λ)
# Unpack the results and reshape them to the tensor form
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
φres = results[21]
χres = results[22]
Fres = results[23]
EBres = results[24]
ωres = results[25]
φdotres = results[26]
λres = results[27]
Ires = results[28]
ρres = results[29]
#Eepres = reshape(results[30], (3, 3, 3, 3, n_timesteps + 1))
#Fepres = reshape(results[31], (3, 3, 3, 3, n_timesteps + 1))
#Kepres = reshape(results[32], (3, 3, 3, 3, n_timesteps + 1))
#Mepres = reshape(results[33], (3, 3, 3, 3, n_timesteps + 1))
time_vec = 1:n_timesteps + 1

# Now save them
#save(integration_save_filename, Dict("Bres"=>Bres, "φres"=>φres, "γeres"=>γeres,
#"εveres"=>εveres,"κeres"=>κeres, "τres"=>τres, "μres"=>μres, "pres"=>pres, "qres"=>qres,
#"yres"=>yres, "Fres"=>Fres, "EBres"=>EBres, "ωres"=>ωres, "Eepres"=>Eepres, "Fepres"=>Fepres,
#"Kepres"=>Kepres, "Mepres"=>Mepres, "γtotres"=>γtotres, "κtotres"=>κtotres, "χres"=>χres,
#"γpres"=>γpres, "κpres"=>κpres, "γedotres"=>γedotres, "γpdotres"=>γpdotres, "γtdotres"=>γtdotres,
#"κedotres"=>κedotres, "κpdotres"=>κpdotres, "κtdotres"=>κtdotres, "Bdotres"=>Bdotres,
#"φdotres"=>φdotres, "φedotres"=>φedotres, "φpdotres"=>φpdotres, "λres"=>λres, "Ires"=>Ires, "ρres"=>ρres))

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
p7 = plot(time_vec, φres, xlabel=L"$t$", ylabel=L"$\phi$",label="")
p8 = plot(time_vec, χres, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p10 = plot(time_vec, [γeres[1, 1, :], γeres[1, 2, :], γeres[1, 3, :], γeres[2, 1, :], γeres[2, 2, :], γeres[2, 3, :], γeres[3, 1, :], γeres[3, 2, :], γeres[3, 3, :]], xlabel=L"$t$", ylabel=L"$\gamma^{e}$", label=[L"\gamma_{11}" L"\gamma_{12}" L"\gamma_{13}" L"\gamma_{21}" L"\gamma_{22}" L"\gamma_{23}" L"\gamma_{31}" L"\gamma_{32}" L"\gamma_{33}"])

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
