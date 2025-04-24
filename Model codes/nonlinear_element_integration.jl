#=This file instantiates a particular loading protocol and solves the model equations for the given loading protocol, saves the results, then plots them=#
using Revise
using Plots
using LaTeXStrings
using FileIO
using LinearAlgebra
using ProgressBars
using JLD2
include("nonlinear_material_parameters_2.jl")
include("nonlinear_model_functions.jl")
include("nonlinear_lsa_functions.jl")

# Print what we're doing
println("loadtype = ", load_type, " χ = ", χ_nought, " ζ = ", ζ, " p_target = ", p_target)


# Initialise the model, setting ε_crush to be ε_ref
γ_e, κ_e, ρ, φ, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector = initialise_system(p_target, B_nought, φ_nought, load_type, γ_t_dot_applied)

println("target strain = ", γ_t_dot_applied*tmax)
println("γ_e = ", γ_e)
println("κ_e = ", κ_e)
println("ρ = ", ρ)
println("φ = ", φ)
println("B = ", B)
readline()


function loading_protocol(γ_e, κ_e, ρ, φ, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector)
    # Declare storage vectors for the state variables (we treat λ as a state variable for numerical purposes, even though it is not a state variable in the sense of the model)
    γ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    ρ_vals = zeros(Float64, (n_timesteps + 1))
    φ_vals = zeros(Float64, (n_timesteps + 1))
    B_vals = zeros(Float64, (n_timesteps + 1))
    λ_vals = zeros(Float64, (n_timesteps + 1))

    # Declare storage vectors for the various quantities we produce in the kinetic variables vector and want to save
    τ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    μ_vals = zeros(Float64, (9, n_timesteps + 1))
    η_vals = zeros(Float64, (n_timesteps + 1))
    p_t_vals = zeros(Float64, (n_timesteps + 1))
    EB_vals = zeros(Float64, (n_timesteps + 1))
    τ_vals = zeros(Float64, (9, n_timesteps + 1))
    p_e_vals = zeros(Float64, (n_timesteps + 1))
    q_e_vals = zeros(Float64, (n_timesteps + 1))
    χ_vals = zeros(Float64, (n_timesteps + 1))
    F_vals = zeros(Float64, (n_timesteps + 1))
    χ_cs_vals = zeros(Float64, (n_timesteps + 1))
    β_Lode_vals = zeros(Float64, (n_timesteps + 1))
    M0_vals = zeros(Float64, (n_timesteps + 1))
    M_vals = zeros(Float64, (n_timesteps + 1))
    y_vals = zeros(Float64, (n_timesteps + 1))
    ω_vals = zeros(Float64, (n_timesteps + 1))

    # Now we declare storage vectors for various other quantities we want to save
    γ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    ρ_dot_vals = zeros(Float64, (n_timesteps + 1))
    φ_dot_vals = zeros(Float64, (n_timesteps + 1))
    B_dot_vals = zeros(Float64, (n_timesteps + 1))
    γ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_dot_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_p_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_t_acc_vals = zeros(Float64, (9, n_timesteps + 1))
    p_vals = zeros(Float64, (n_timesteps + 1))
    I_vals = zeros(Float64, (3, 3, n_timesteps + 1))
    ε_v_e_vals = zeros(Float64, (n_timesteps + 1))
    ε_v_p_vals = zeros(Float64, (n_timesteps + 1))
    ε_v_t_vals = zeros(Float64, (n_timesteps + 1))
    
    # Declare storage matrices for the incremental stiffnesses
    Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
    # Declare storarge vector for the permeability ratio
    permeability_ratio_vec = zeros(Float64, (n_timesteps + 1))

    # Initialise the current state, the new state and the trial state
    current_state_variables = vcat(γ_e, κ_e, [ρ], [φ], [B], [λ])
    new_state_variables = zeros(Float64, (22))
    trial_state_variables = zeros(Float64, (22))
    # Define ε_t_dot and σ_dot
    ε_t_dot = vcat(γ_t_dot, κ_t_dot)
    σ_dot = vcat(τ_dot, μ_dot)
    # Construct the dΨ and kinetic variables vectors and initialise them
    dΨ_val = zeros(Float64, (22))
    kinetic_variables = zeros(Float64, (91))
    dΨ!(dΨ_val, current_state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
    # Construct the extended stress control vector
    extended_stress_control_vector = vcat(stress_control_vector, [false, false, false, false])
    # Get the initial values of the total stresses
    σ_original = kinetic_variables[22:30]

    # Save the initial values of the state variables
    γ_e_vals[:, 1] = current_state_variables[1:9]
    κ_e_vals[:, 1] = current_state_variables[10:18]
    ρ_vals[1] = current_state_variables[19]
    φ_vals[1] = current_state_variables[20]
    B_vals[1] = current_state_variables[21]
    
    # Then save any other quantities that could or should be non-zero at initialisation
    τ_e_vals[:, 1] = kinetic_variables[1:9]
    μ_vals[:, 1] = kinetic_variables[10:18]
    η_vals[1] = kinetic_variables[19]
    p_t_vals[1] = kinetic_variables[20]
    EB_vals[1] = kinetic_variables[21]
    τ_vals[:, 1] = kinetic_variables[22:30]
    p_e_vals[1] = kinetic_variables[31]
    q_e_vals[1] = kinetic_variables[52]
    χ_vals[1] = kinetic_variables[55]
    F_vals[1] = kinetic_variables[56]
    χ_cs_vals[1] = kinetic_variables[57]
    β_Lode_vals[1] = kinetic_variables[58]
    M0_vals[1] = kinetic_variables[59]
    M_vals[1] = kinetic_variables[60]
    y_vals[1] = kinetic_variables[61]
    ω_vals[1] = kinetic_variables[62]
    p_vals[1] = kinetic_variables[20] + kinetic_variables[31]
    I_vals[:, :, 1] = (π/60)*current_state_variables[19]*(1 - θ_I*current_state_variables[1])*(dmax^5)*I(3)
    ε_v_e_vals[1] = ε_v_e(current_state_variables)
    ε_v_t_vals[1] = ε_v_e(current_state_variables)
    γ_t_acc_vals[:, 1] = current_state_variables[1:9]
    #Eep_vals[:, :, 1] = Eepfunc(current_state_variables)
    #Fep_vals[:, :, 1] = Fepfunc(current_state_variables)
    #Kep_vals[:, :, 1] = Kepfunc(current_state_variables)
    #Mep_vals[:, :, 1] = Mepfunc(current_state_variables)
    permeability_ratio_vec[1] = permeability_ratio(current_state_variables)

    # Now iterate through the time steps
    for time_step in ProgressBar(1:n_timesteps)
        # Get the (generalised) stresses at the previous time step
        σ_at_previous_time_step = σ_analytical((time_step - 1)*h_step, load_type, σ_dot, σ_original)
        # Apply the predictor-corrector method to find the new state variables
        new_state_variables = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        # Get the increments of the state variables
        γ_e_dot = (new_state_variables[1:9] - current_state_variables[1:9])/h_step
        κ_e_dot = (new_state_variables[10:18] - current_state_variables[10:18])/h_step
        ρ_dot = (new_state_variables[19] - current_state_variables[19])/h_step
        φ_dot = (new_state_variables[20] - current_state_variables[20])/h_step
        B_dot = (new_state_variables[21] - current_state_variables[21])/h_step
       
        # Make sure that dΨ and kinetic variables are updated (should be anyway, this is insurance)
        dΨ!(dΨ_val, new_state_variables)
        new_kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)
        # Get the increments of the plastic parts of the strains and curvatures
        κ_p_dot = new_state_variables[22]*kinetic_variables[72:80]
        γ_p_dot = new_state_variables[22]*kinetic_variables[83:91]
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
        ρ_vals[time_step + 1] = current_state_variables[19]
        φ_vals[time_step + 1] = current_state_variables[20]
        B_vals[time_step + 1] = current_state_variables[21]
        λ_vals[time_step + 1] = current_state_variables[22]

        # Save the kinetic variables that we want
        τ_e_vals[:, time_step + 1] = kinetic_variables[1:9]
        μ_vals[:, time_step + 1] = kinetic_variables[10:18]
        η_vals[time_step + 1] = kinetic_variables[19]
        p_t_vals[time_step + 1] = kinetic_variables[20]
        EB_vals[time_step + 1] = kinetic_variables[21]
        τ_vals[:, time_step + 1] = kinetic_variables[22:30]
        p_e_vals[time_step + 1] = kinetic_variables[31]
        q_e_vals[time_step + 1] = kinetic_variables[52]
        χ_vals[time_step + 1] = kinetic_variables[55]
        F_vals[time_step + 1] = kinetic_variables[56]
        χ_cs_vals[time_step + 1] = kinetic_variables[57]
        β_Lode_vals[time_step + 1] = kinetic_variables[58]
        M0_vals[time_step + 1] = kinetic_variables[59]
        M_vals[time_step + 1] = kinetic_variables[60]
        y_vals[time_step + 1] = kinetic_variables[61]
        ω_vals[time_step + 1] = kinetic_variables[62]
        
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
        ρ_dot_vals[time_step + 1] = ρ_dot
        φ_dot_vals[time_step + 1] = φ_dot
        B_dot_vals[time_step + 1] = B_dot
        p_vals[time_step + 1] = kinetic_variables[20] + kinetic_variables[31]
        I_vals[:, :, time_step + 1] = (π/60)*current_state_variables[19]*(1 - θ_I*current_state_variables[1])*(dmax^5)*I(3)
        ε_v_e_vals[time_step + 1] = ε_v_e(current_state_variables)
        ε_v_p_vals[time_step + 1] = ε_v_e(γ_p_acc_vals)
        ε_v_t_vals[time_step + 1] = ε_v_e(γ_t_acc_vals)
        #Eep_vals[:, :, time_step + 1] = Eepfunc(current_state_variables)
        #Fep_vals[:, :, time_step + 1] = Fepfunc(current_state_variables)
        #Kep_vals[:, :, time_step + 1] = Kepfunc(current_state_variables)
        #Mep_vals[:, :, time_step + 1] = Mepfunc(current_state_variables)
        permeability_ratio_vec[time_step  + 1] = permeability_ratio(current_state_variables)
    end
    return γ_e_vals, κ_e_vals, ρ_vals, φ_vals, B_vals, λ_vals, τ_e_vals, μ_vals, η_vals, p_t_vals, EB_vals, τ_vals, p_e_vals, q_e_vals, χ_vals, F_vals, χ_cs_vals, β_Lode_vals, M0_vals, M_vals, y_vals, ω_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, ρ_dot_vals, φ_dot_vals, B_dot_vals, p_vals, I_vals, ε_v_e_vals, ε_v_p_vals, ε_v_t_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals, permeability_ratio_vec
end


results = loading_protocol(γ_e, κ_e, ρ, φ, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector)
# Unpack the results and reshape them to the tensor form. N.B. the reshape does things in column major order, but so long as everything is consistent this is fine
γeres = reshape(results[1], (3, 3, n_timesteps + 1))
κeres = reshape(results[2], (3, 3, n_timesteps + 1))
ρres = results[3]
φres = results[4]
Bres = results[5]
λres = results[6]
τ_e_res = reshape(results[7], (3, 3, n_timesteps + 1))
μres = reshape(results[8], (3, 3, n_timesteps + 1))
η_res = results[9]
p_t_res = results[10]
EBres = results[11]
τres = reshape(results[12], (3, 3, n_timesteps + 1))
p_e_res = results[13]
q_e_res = results[14]
χres = results[15]
Fres = results[16]
χcsres = results[17]
βLoderes = results[18]
M0res = results[19]
Mres = results[20]
yres = results[21]
ωres = results[22]
γedotres = reshape(results[23], (3, 3, n_timesteps + 1))
γpdotres = reshape(results[24], (3, 3, n_timesteps + 1))
γtdotres = reshape(results[25], (3, 3, n_timesteps + 1))
γpres = reshape(results[26], (3, 3, n_timesteps + 1))
γtotres = reshape(results[27], (3, 3, n_timesteps + 1))
κedotres = reshape(results[28], (3, 3, n_timesteps + 1))
κpdotres = reshape(results[29], (3, 3, n_timesteps + 1))
κtdotres = reshape(results[30], (3, 3, n_timesteps + 1))
κpres = reshape(results[31], (3, 3, n_timesteps + 1))
κtotres = reshape(results[32], (3, 3, n_timesteps + 1))
ρdotres = results[33]
φdotres = results[34]
Bdotres = results[35]
pres = results[36]
Ires = results[37]
εveres = results[38]
εvpres = results[39]
εvtres = results[40]
Eepres = reshape(results[41], (3, 3, 3, 3, n_timesteps + 1))
Fepres = reshape(results[42], (3, 3, 3, 3, n_timesteps + 1))
Kepres = reshape(results[43], (3, 3, 3, 3, n_timesteps + 1))
Mepres = reshape(results[44], (3, 3, 3, 3, n_timesteps + 1))
permeability_ratio_res = results[45]
time_vec = 1:n_timesteps + 1

# Now save them
save(integration_save_filename, Dict(
    "γ_e_res"=>γeres, "κ_e_res"=>κeres, "ρres"=>ρres, "φres"=>φres, "Bres"=>Bres, "λres"=>λres, "τ_e_res"=>τ_e_res, "μres"=>μres, "ηres"=>η_res, "p_t_res"=>p_t_res, "EBres"=>EBres, "τres"=>τres, "p_e_res"=>p_e_res, "q_e_res"=>q_e_res, "χres"=>χres, "Fres"=>Fres,"χcsres"=>χcsres, "βLoderes"=>βLoderes, "M0res"=>M0res, "Mres"=>Mres,"yres"=>yres, "ωres"=>ωres, "γ_e_dot_res"=>γedotres, "γ_p_dot_res"=>γpdotres, "γ_t_dot_res"=>γtdotres, "γ_p_accumulated_res"=>γpres, "γ_t_accumulated_res"=>γtotres, "κ_e_dot_res"=>κedotres, "κ_p_dot_res"=>κpdotres, "κ_t_dot_res"=>κtdotres, "κ_p_accumulated_res"=>κpres, "κ_t_accumulated_res"=>κtotres, "ρ_dot_res"=>ρdotres, "φ_dot_res"=>φdotres, "B_dot_res"=>Bdotres, "p_res"=>pres, "I_res"=>Ires, "ε_v_e_res"=>εveres, "ε_v_p_res"=>εvpres, "ε_v_t_res"=>εvtres, "Eep_res"=>Eepres, "Fep_res"=>Fepres, "Kep_res"=>Kepres, "Mep_res"=>Mepres, "permeability_ratio_res"=>permeability_ratio_res, "time_vec"=>time_vec)
    )

# Now plot them
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [τres[1, 1, :], τres[2, 2, :], τres[3, 3, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$")
p2 = plot(time_vec, pres, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, q_e_res, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(pres, q_e_res, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, Bres, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, yres, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, φres, xlabel=L"$t$", ylabel=L"$\phi$",label="")
p8 = plot(time_vec, χres, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p10 = plot(time_vec, Fres, xlabel=L"$t$", ylabel=L"$F$", label="")

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
