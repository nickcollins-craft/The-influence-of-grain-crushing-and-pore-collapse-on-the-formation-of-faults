#=This file instantiates a particular loading protocol and solves the model equations for the given loading protocol, saves the results, then plots them=#
using Plots
using LaTeXStrings
using FileIO
include("dilation_material_parameters.jl")
include("nonlinear_model_functions.jl")


stress_control = falses(3, 3)
#stress_control[1, 1] = true
#stress_control[2, 2] = true
#stress_control[3, 3] = true
couple_control = falses(3, 3)
# Re-arrange to vector
stress_control_vector = vcat(reshape(stress_control, (9)), reshape(couple_control, (9)))

# Load rate
γ_t_dot_applied = 0.0025
γ_t_dot = transpose([γ_t_dot_applied 0. 0. 0. -γ_t_dot_applied/2 0. 0. 0. -γ_t_dot_applied/2])
κ_t_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
ε_t_dot = vcat(γ_t_dot, κ_t_dot)
τ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
μ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = vcat(τ_dot, μ_dot)

# Create dumy elastic and plastic loading rates
γ_e_dot = γ_t_dot
γ_p_dot_val = zeros(Float64, (9))
# Time and time-step
#=tmax = 300.0
h_step = 0.05
n_timesteps_simple = Int(ceil(tmax/h_step))=#
γ_e = transpose([0.025 0. 0. 0. 0.025 0. 0. 0. 0.025])
κ_e = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
B = 0.0
φ = 0.5
λ = 0.0
println("y = ", y(B, φ, γ_e, κ_e))
println("target strain = ", γ_t_dot_applied*tmax)


function loading_protocol(τ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
    # Declare storage vectors for the various quantities
    τ_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    μ_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_e_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_e_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_e_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    y_vals = zeros(Float64, (n_timesteps_simple + 1))
    γ_e_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_p_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_t_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_p_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    γ_t_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_e_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_p_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_t_dot_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_p_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    κ_t_acc_vals = zeros(Float64, (9, n_timesteps_simple + 1))
    p_vals = zeros(Float64, (n_timesteps_simple + 1))
    q_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_vals = zeros(Float64, (n_timesteps_simple + 1))
    χ_vals = zeros(Float64, (n_timesteps_simple + 1))
    F_vals = zeros(Float64, (n_timesteps_simple + 1))
    EB_vals = zeros(Float64, (n_timesteps_simple + 1))
    ω_vals = zeros(Float64, (n_timesteps_simple + 1))
    λ_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_e_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_p_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    λ_γ_vals = zeros(Float64, (3, 3, n_timesteps_simple + 1))
    λ_κ_vals = zeros(Float64, (3, 3, n_timesteps_simple + 1))
    I_vals = zeros(Float64, (n_timesteps_simple + 1))
    # Declare a holding value for the plastic and total strains and curvatures
    γ_p_accumulated = zeros(Float64, (9))
    γ_t_accumulated = zeros(Float64, (9))
    κ_p_accumulated = zeros(Float64, (9))
    κ_t_accumulated = zeros(Float64, (9))
    # Declare holding values for the incremental stiffness calculations
    dτdγ = zeros(Float64, (3, 3, 3, 3))
    # Declare storage matrices for the incremental stiffnesses
    Eep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Fep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Kep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))
    Mep_vals = zeros(Float64, (3, 3, 3, 3, n_timesteps_simple + 1))

    # Create the residual vector we will use to hold the residual of the solves
    resi_vec = zeros(Float64, (21))
    # Create an additional control vector for the residual
    resi_control_vector = vcat([false, false], stress_control_vector, [false])
    # Construct the augmented stress control vector for ease of replacement
    augmented_stress_control_vector = vcat([false, false], stress_control_vector)
    # Construct the corrected state vector
    corrected_state = zeros(Float64, (21))
    for time_step in 1:n_timesteps_simple + 1
        # Use a predictor-corrector method, starting with the prediction
        elastic_trial_state = elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
        B_trial = elastic_trial_state[1]
        φ_trial = elastic_trial_state[2]
        γ_e_trial = elastic_trial_state[3:11]
        κ_e_trial = elastic_trial_state[12:20]
        # Then check if correction required, and do it if necessary
        if y(B_trial, φ_trial, γ_e_trial, κ_e_trial) <= 0.0
            # Successful elastic prediction
            println("elastic trial success")
            B = B_trial
            φ_e_dot_val = (φ_trial - φ)/h_step
            φ_dot_val = φ_e_dot_val
            φ = φ_trial
            γ_e_dot = (γ_e_trial - γ_e)/h_step
            γ_e = γ_e_trial
            γ_p_dot_val = zeros(Float64, (9))
            κ_e_dot = (κ_e_trial - κ_e)/h_step
            κ_e = κ_e_trial
            κ_p_dot_val = zeros(Float64, (9))
            φ_p_dot_val = 0.0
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
            # Plastic correction required
            println("elastic trial fail, plastic corrector activated")
            # Construct guess state vector (that includes guess of λ)
            guess_state = vcat([B_trial], [φ_trial], γ_e_trial, κ_e_trial, [λ])
            # Note the current state
            current_state = vcat([B], [φ], γ_e, κ_e)
            # Use a scalar predictor-corrector. This allows us to enforce bounds which stops the solver from trying illegal values and causing errors to be thrown
            #corrected_state = scalar_plastic_corrector(elastic_trial_state, guess_state, current_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B_dot_vals[time_step - 1])
            minimal_guess_state = vcat(γ_e_trial[stress_control_vector[1:9]], κ_e_trial[stress_control_vector[10:18]], [λ])
            corrected_state = minimal_scalar_plastic_corrector(elastic_trial_state, minimal_guess_state, current_state, corrected_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, resi_vec, resi_control_vector, augmented_stress_control_vector)
            B_update = corrected_state[1]
            φ_update = corrected_state[2]
            γ_e_update = corrected_state[3:11]
            κ_e_update = corrected_state[12:20]
            λ = corrected_state[21]
            γ_e_dot = (γ_e_update - γ_e)/h_step
            γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
            κ_e_dot = (κ_e_update - κ_e)/h_step
            κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
            φ_e_dot_val = φ_e_dot_prefactor(B_update, φ_update)*ε_v_e(γ_e_dot)
            φ_dot_val = (φ_update - φ)/h_step
            φ_p_dot_val = φ_dot_val - φ_e_dot_val
            B_dot_val = (B_update - B)/h_step
            B = B_update
            φ = φ_update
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

        # Now calculate the secondary quantities that we will use in our LSA
        # We need to reshape and manually allocate because inv has trouble when the array is accessed as a view
        γ_t_dot_reshaped = zeros(Float64, (3, 3))
        κ_t_dot_reshaped = zeros(Float64, (3, 3))
        for i in 1:9
            row_index = ceil(Int64, i/3)
            col_index = (i - 1) % 3 + 1
            γ_t_dot_reshaped[row_index, col_index] = γ_t_dot[i]
            κ_t_dot_reshaped[row_index, col_index] = κ_t_dot[i]
        end
        γ_t_dot_inv = pinv(γ_t_dot_reshaped)
        # Stop a zero κ_dot from blowing it up
        if sum(κ_t_dot_reshaped) > 0.0
            κ_t_dot_inv = pinv(κ_t_dot_reshaped)
        else
            κ_t_dot_inv = zeros(Float64, (3, 3))
        end
        # Find λ_γ by right multiplication
        λ_γ = λ*γ_t_dot_inv
        # We assume λ_κ is zero, as in the circumstances in which we need the tensors there are no curvatures present
        λ_κ = zeros(Float64, (3, 3))
        # We calculate the partial derivative of the stress w.r.t. the elastic strain
        γ_reshape = reshape(γ_e, (3, 3))
        λ_sum = 0
        plastic_reshape = reshape(dyΦdτ(B, φ, γ_e, κ_e), (3, 3))
        dτdφ_val = dτdφ(B, φ, γ_e)
        dτdB_val = dτdB(φ, γ_e)
        for n_index in 1:3
            for m_index in 1:3
                λ_sum = λ_γ[m_index, n_index]*plastic_reshape[m_index, n_index]
            end
        end
        for l in 1:3
            for k in 1:3
                for j in 1:3
                    for i in 1:3
                        Eep_vals[i, j, k, l, time_step] = (dτdγ[i, j, k, l] + dτdφ_val[i, j]*φ_e_dot_prefactor(B, φ)*KroneckerDelta(k, l))*(1 - λ_sum) + λ_γ[k, l]*(dτdφ_val[i, j]*dyΦdEφ(B, φ, γ_e, κ_e) + dτdB_val[i, j]*dyΦdEB(B, φ, γ_e, κ_e))
                    end
                end
            end
        end

        # Save everything
        τ_vals[:, time_step] = τ(B, φ, γ_e)
        μ_vals[:, time_step] = μ(B, κ_e)
        γ_e_vals[:, time_step] = γ_e
        γ_e_v_vals[time_step] = ε_v_e(γ_e)
        κ_e_vals[:, time_step] = κ_e
        y_vals[time_step] = y(B, φ, γ_e, κ_e)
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
        p_vals[time_step] = p(B, φ, γ_e)
        q_vals[time_step] = q(B, φ, γ_e, κ_e)
        B_vals[time_step] = B
        B_dot_vals[time_step] = B_dot_val
        φ_vals[time_step] = φ
        χ_vals[time_step] = χ(B, φ)
        F_vals[time_step] = F(B, φ, γ_e, κ_e)
        EB_vals[time_step] = EB(φ, γ_e, κ_e)
        ω_vals[time_step] = ω(B, φ, γ_e, κ_e)
        λ_vals[time_step] = λ
        φ_dot_vals[time_step] = φ_dot_val
        φ_e_dot_vals[time_step] = φ_e_dot_val
        φ_p_dot_vals[time_step] = φ_p_dot_val
        I_vals[time_step] = (π/60)*(1 - θ_I*B)*ρ*(dmax^5)
        # We have saved Eep_vals above, Fep and Kep are zero when we don't have Cosserat effects active, so we save only Mep
        Mep_vals[:, :, :, :, time_step] = (1 - θ_κ*B)*(dmax^2)*Delastic_linear_part

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
        println("F = ", F_vals[time_step])
        println("λ = ",  λ)
    end
    return τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, φ_e_dot_vals, φ_p_dot_vals, λ_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals, I_vals
end


results = loading_protocol(τ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
τres = reshape(results[1], (3, 3, n_timesteps_simple + 1))
μres = reshape(results[2], (3, 3, n_timesteps_simple + 1))
γeres = reshape(results[3], (3, 3, n_timesteps_simple + 1))
εveres = results[4]
κeres = reshape(results[5], (3, 3, n_timesteps_simple + 1))
yres = results[6]
γedotres = reshape(results[7], (3, 3, n_timesteps_simple + 1))
γpdotres = reshape(results[8], (3, 3, n_timesteps_simple + 1))
γtdotres = reshape(results[9], (3, 3, n_timesteps_simple + 1))
γpres = reshape(results[10], (3, 3, n_timesteps_simple + 1))
γtotres = reshape(results[11], (3, 3, n_timesteps_simple + 1))
κedotres = reshape(results[12], (3, 3, n_timesteps_simple + 1))
κpdotres = reshape(results[13], (3, 3, n_timesteps_simple + 1))
κtdotres = reshape(results[14], (3, 3, n_timesteps_simple + 1))
κpres = reshape(results[15], (3, 3, n_timesteps_simple + 1))
κtotres = reshape(results[16], (3, 3, n_timesteps_simple + 1))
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
φedotres = results[27]
φpdotres = results[28]
λres = results[29]
Eepres = results[30]
Fepres = results[31]
Kepres = results[32]
Mepres = results[33]
Ires = results[34]
time_vec = 1:n_timesteps_simple + 1

# Now save them
#=save(integration_save_filename, Dict("Bres"=>Bres, "φres"=>φres, "γeres"=>γeres,
"εveres"=>εveres,"κeres"=>κeres, "τres"=>τres, "μres"=>μres, "pres"=>pres, "qres"=>qres,
"yres"=>yres, "Fres"=>Fres, "EBres"=>EBres, "ωres"=>ωres, "Eepres"=>Eepres, "Fepres"=>Fepres,
"Kepres"=>Kepres, "Mepres"=>Mepres, "γtotres"=>γtotres, "κtotres"=>κtotres, "χres"=>χres,
"γpres"=>γpres, "κpres"=>κpres, "γedotres"=>γedotres, "γpdotres"=>γpdotres, "γtdotres"=>γtdotres,
"κedotres"=>κedotres, "κpdotres"=>κpdotres, "κtdotres"=>κtdotres, "Bdotres"=>Bdotres,
"φdotres"=>φdotres, "φedotres"=>φedotres, "φpdotres"=>φpdotres, "λres"=>λres, "Ires"=>Ires))=#

println("B_max = ", last(Bres))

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
p10 = plot(time_vec, [γeres[1, 1, :], γeres[1, 2, :], γeres[1, 3, :], γeres[2, 1, :], γeres[2, 2, :], γeres[2, 3, :], γeres[3, 1, :], γeres[3, 2, :], γeres[3, 3, :]], xlabel=L"$t$", ylabel=L"$\varepsilon^{e}_{11}$", label="")

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
