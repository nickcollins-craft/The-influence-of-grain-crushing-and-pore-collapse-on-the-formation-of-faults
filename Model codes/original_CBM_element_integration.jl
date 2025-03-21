#= This is a code to integrate the Cosserat Breakage Mechanics model under arbitrary boundary conditions i.e. with stress, strain or mixed controls. 
 The file contains two models, a classical hyperplastic model and an h²plasticity model, both described in the paper "A Cosserat Breakage Mechanics model for brittle granular media",
 by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020). 
 Publsihed version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
 Open access version: https://hal.science/hal-03120686v1 =#

 # Import the necessary packages
using FileIO
using ProgressBars
using Plots
using LaTeXStrings


# Import the necessary functions and parameters
include("original_CBM_material_parameters.jl")
include("original_CBM_model_functions.jl")

# Initialise the system
B, γ_e, κ_e, σ_dot, γ_t_dot, κ_t_dot, stress_control_vector = initialise_system(ε_crush, p_frac, uniformity, B_nought, load_type, γ_t_dot_applied)
# Set the initial value of λ
λ = 0.0
println("B = ", B)
println("γ_e = ", γ_e)
println("γ_t_dot = ", γ_t_dot)
readline()


# Specify the classical hyperplastic model loading protocol, using a predictor-corrector method
function loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, λ)
    # Declare storage vectors for the various quantities
    τ_vals = zeros(Float64, (9, n_timesteps + 1))
    μ_vals = zeros(Float64, (9, n_timesteps + 1))
    γ_e_vals = zeros(Float64, (9, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps + 1))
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

    # Create the residual vector we will use to hold the residual of the solves
    resi_vec = zeros(Float64, (20))
    # Create an additional control vector for the residual
    resi_control_vector = vcat([false], stress_control_vector, [false])
    # Construct the corrected state vector
    corrected_state = zeros(Float64, (20))
    for time_step in ProgressBar(1:n_timesteps + 1)
        # Use a predictor-corrector method, starting with the prediction
        elastic_trial_state = elastic_predictor(B, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
        B_trial = elastic_trial_state[1]
        γ_e_trial = elastic_trial_state[2:10]
        κ_e_trial = elastic_trial_state[11:19]
        # Then check if correction required, and do it if necessary
        if ymix(B_trial, γ_e_trial, κ_e_trial) <= 0.0
            B = B_trial
            γ_e_dot = (γ_e_trial - γ_e)/h_step
            γ_e = γ_e_trial
            γ_p_dot_val = zeros(Float64, (9))
            κ_e_dot = (κ_e_trial - κ_e)/h_step
            κ_e = κ_e_trial
            κ_p_dot_val = zeros(Float64, (9))
            B_dot_val = 0.0
            if sum(stress_control_vector) >= 1
                γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
                κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
            end
            γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
            γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
            κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
            κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
        else
            # Note the current state
            current_state = vcat([B], γ_e, κ_e)
            # Use a scalar predictor-corrector. This allows us to enforce bounds which stops the solver from trying illegal values and causing errors to be thrown
            guess_state = vcat(γ_e_trial[stress_control_vector[1:9]], κ_e_trial[stress_control_vector[10:18]], [λ])
            corrected_state = scalar_plastic_corrector(elastic_trial_state, guess_state, current_state, corrected_state, σ_dot, stress_control_vector, resi_vec, resi_control_vector)
            B_update = corrected_state[1]
            γ_e_update = corrected_state[2:10]
            κ_e_update = corrected_state[11:19]
            λ = corrected_state[20]
            γ_e_dot = (γ_e_update - γ_e)/h_step
            γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
            κ_e_dot = (κ_e_update - κ_e)/h_step
            κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
            B_dot_val = (B_update - B)/h_step
            B = B_update
            γ_e = γ_e_update
            κ_e = κ_e_update
            if sum(stress_control_vector) >= 1
                γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
                κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
            end
            γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
            γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
            κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
            κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
        end

        # Now calculate the secondary quantities that we will use in our LSA, namely the incremental elasto-plastic stiffnesses
        Eep_val = Eep(B, γ_e, κ_e, λ)
        Fep_val = Fep(B, γ_e, κ_e, λ)
        Kep_val = Kep(B, γ_e, κ_e, λ)
        Mep_val = Mep(B, γ_e, κ_e, λ)

        # Save everything
        τ_vals[:, time_step] = τ(B, γ_e)
        μ_vals[:, time_step] = μ(B, κ_e)
        γ_e_vals[:, time_step] = γ_e
        κ_e_vals[:, time_step] = κ_e
        y_vals[time_step] = ymix(B, γ_e, κ_e)
        γ_e_dot_vals[:, time_step] = γ_e_dot
        γ_p_dot_vals[:, time_step] = γ_p_dot_val
        γ_t_dot_vals[:, time_step] = γ_t_dot
        γ_p_acc_vals[:, time_step] = γ_p_accumulated
        γ_t_acc_vals[:, time_step] = γ_t_accumulated
        κ_e_dot_vals[:, time_step] = κ_e_dot
        κ_p_dot_vals[:, time_step] = κ_p_dot_val
        κ_t_dot_vals[:, time_step] = κ_t_dot
        κ_p_acc_vals[:, time_step] = κ_p_accumulated
        κ_t_acc_vals[:, time_step] = κ_t_accumulated
        p_vals[time_step] = p(B, γ_e)
        q_vals[time_step] = q(B, γ_e, κ_e)
        B_vals[time_step] = B
        B_dot_vals[time_step] = B_dot_val
        EB_vals[time_step] = EB(γ_e, κ_e)
        λ_vals[time_step] = λ
        I_vals[:, :, time_step] = (π/60)*(1 - θ_I*B)*ρ_s*(dmax^5)*I(3)
        # Save all the incremental tensors as well
        Eep_vals[:, :, time_step] = Eep_val
        Fep_vals[:, :, time_step] = Fep_val
        Kep_vals[:, :, time_step] = Kep_val
        Mep_vals[:, :, time_step] = Mep_val
    end
    return τ_vals, μ_vals, γ_e_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, EB_vals, λ_vals, I_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


# Get the results of the simulation
results = loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, λ)
τres = reshape(results[1], (3, 3, n_timesteps + 1))
μres = reshape(results[2], (3, 3, n_timesteps + 1))
γeres = reshape(results[3], (3, 3, n_timesteps + 1))
κeres = reshape(results[4], (3, 3, n_timesteps + 1))
yres = results[5]
γedotres = reshape(results[6], (3, 3, n_timesteps + 1))
γpdotres = reshape(results[7], (3, 3, n_timesteps + 1))
γtdotres = reshape(results[8], (3, 3, n_timesteps + 1))
γpres = reshape(results[9], (3, 3, n_timesteps + 1))
γtotres = reshape(results[10], (3, 3, n_timesteps + 1))
κedotres = reshape(results[11], (3, 3, n_timesteps + 1))
κpdotres = reshape(results[12], (3, 3, n_timesteps + 1))
κtdotres = reshape(results[13], (3, 3, n_timesteps + 1))
κpres = reshape(results[14], (3, 3, n_timesteps + 1))
κtotres = reshape(results[15], (3, 3, n_timesteps + 1))
pres = results[16]
qres = results[17]
Bres = results[18]
Bdotres = results[19]
EBres = results[20]
λres = results[21]
Ires = results[22]
Eepres = reshape(results[23], (3, 3, 3, 3, n_timesteps + 1))
Fepres = reshape(results[24], (3, 3, 3, 3, n_timesteps + 1))
Kepres = reshape(results[25], (3, 3, 3, 3, n_timesteps + 1))
Mepres = reshape(results[26], (3, 3, 3, 3, n_timesteps + 1))
# Create a vector of densities (which don't change in this model, but can in general)
ρres = ones(Float64, (n_timesteps + 1))*ρ_s
# Get the time vector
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
