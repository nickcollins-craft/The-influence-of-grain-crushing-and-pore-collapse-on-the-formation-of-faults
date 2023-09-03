#= This is a code to integrate the Cosserat Breakage Mechanics model under arbitrary boundary conditions i.e. with stress, strain or mixed controls=#
using Plots
using LaTeXStrings
using FileIO
include("CBM_new_material_parameters.jl")
include("CBM_new_model_functions.jl")

p_crit_zero = sqrt(2*K*Ec/θ_γ)

#= Work out the initial confining elastic strain taking into account the
possibility of non-zero breakage =#
elastic_strain_initial = p_frac*p_crit_zero/(K*(1 - θ_γ*B_nought))

# Stress control matrix. If 1, stress controlled entry, if 0 strain controlled
stress_control = falses(9)
couple_control = falses(9)
# INSERT STRESS CONTROLS HERE IF NECESSARY
stress_control[1] = true
#=couple_control[INDEX] = true=#

# Weld together into general control vector
stress_control_vector = vcat(stress_control, couple_control)
# (False) loading rates (we will recalculate ones subject to stress control)
strain_rate = 0.0025
γtotdot = [0 strain_rate 0 strain_rate 0 0 0 0 0]
κtotdot = [0. 0. 0. 0. 0. 0. 0. 0. 0.]
# Stress and couple *rates*
stressdot = [0. 0. 0. 0. 0. 0. 0. 0. 0.]
coupledot = [0. 0. 0. 0. 0. 0. 0. 0. 0.]


γ_e = transpose([elastic_strain_initial 0 0 0 0 0 0 0 0])
κ_e = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
B = B_nought

# Load rate
γ_t_dot_applied = 0.0025
γ_t_dot = transpose([0. γ_t_dot_applied 0.  γ_t_dot_applied 0. 0. 0. 0. 0.])
κ_t_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
ε_t_dot = vcat(γ_t_dot, κ_t_dot)
τ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
μ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = vcat(τ_dot, μ_dot)

# Create dumy elastic and plastic loading rates
γ_e_dot = γ_t_dot
γ_p_dot_val = zeros(Float64, (9))

# Initial conditions
γ_e = transpose([elastic_strain_initial 0. 0. 0. 0. 0. 0. 0. 0.])
κ_e = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
B = 0.0
λ = 0.0
println("y = ", ymix(B, γ_e, κ_e))
println("target strain = ", γ_t_dot_applied*tmax)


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
    I_vals = zeros(Float64, (n_timesteps + 1))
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
    # Construct the augmented stress control vector for ease of replacement
    augmented_stress_control_vector = vcat([false], stress_control_vector)
    # Construct the corrected state vector
    corrected_state = zeros(Float64, (20))
    for time_step in 1:n_timesteps + 1
        # Use a predictor-corrector method, starting with the prediction
        elastic_trial_state = elastic_predictor(B, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
        B_trial = elastic_trial_state[1]
        γ_e_trial = elastic_trial_state[2:10]
        κ_e_trial = elastic_trial_state[11:19]
        # Then check if correction required, and do it if necessary
        if ymix(B_trial, γ_e_trial, κ_e_trial) <= 0.0
            # Successful elastic prediction
            println("elastic trial success")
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
            # Plastic correction required
            println("elastic trial fail, plastic corrector activated")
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
        λ_γ = reshape(λ*γ_t_dot_inv, (9, 1))
        # We assume λ_κ is zero, as in the circumstances in which we need the tensors there are no curvatures present
        λ_κ = zeros(Float64, (9, 1))
        # Call the functions to calculate the incremental elasto-plastic stiffnesses
        Eep_val = Eep(B, γ_e, κ_e, λ_γ)
        Fep_val = Fep(B, γ_e, κ_e, λ_κ)
        Kep_val = Kep(B, γ_e, κ_e, λ_γ)
        Mep_val = Mep(B, γ_e, κ_e, λ_κ)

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
        I_vals[time_step] = (π/60)*(1 - θ_I*B)*ρ*(dmax^5)
        # Save all the incremental tensors as well
        Eep_vals[:, :, time_step] = Eep_val
        Fep_vals[:, :, time_step] = Fep_val
        Kep_vals[:, :, time_step] = Kep_val
        Mep_vals[:, :, time_step] = Mep_val

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
        println("λ = ",  λ)
    end
    return τ_vals, μ_vals, γ_e_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, EB_vals, λ_vals, I_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


function loading_protocol_h_squared_explicit(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B)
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
    I_vals = zeros(Float64, (n_timesteps + 1))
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

    # If there is stress control, pre-allocate the stiffness matrices we will use to estimate the total strain rates
    if sum(stress_control_vector) >= 1
        # First allocate a big stiffness matrix
        stiffness = zeros(Float64, (18, 18))
        # Create a generic vector combining the stress and strain rates
        ε_dot = vcat(γ_t_dot, κ_t_dot)
    end

    # Loop through time
    for time_step in 1:n_timesteps + 1
        # Do the required calculations if there is stress control to determine the strain and curvature rates to feed to the RK4 integrator
        if sum(stress_control_vector) >= 1
            stiffness[1:9, 1:9] = Eep_h_squared(B, γ_e, κ_e)
            stiffness[1:9, 10:18] = Fep_h_squared(B, γ_e, κ_e)
            stiffness[10:18, 1:9] = Kep_h_squared(B, γ_e, κ_e)
            stiffness[10:18, 10:18] = Mep_h_squared(B, γ_e, κ_e)
            # Then chop it up into the bits we need (we don't need all submatrices)
            stiffness_KK = stiffness[stress_control_vector, .!stress_control_vector]
            stiffness_KU = stiffness[stress_control_vector, stress_control_vector]
            stiffness_KU_inv = inv(stiffness_KU)
            # First calculate the unknown strain rates corresponding to known stress rates
            ε_dot_u = stiffness_KU_inv*((σ_dot[stress_control_vector] - stiffness_KK*ε_t_dot[.!stress_control_vector]))
            # Replace unknown strain rate with calculated result
            j = 1
            for i = 1:size(ε_dot)[1]
                if stress_control_vector[i] == 1
                    ε_dot[i] = ε_dot_u[j]
                    j = j + 1
                end
            end
            # Now get the strain and curvature rates back out
            γ_t_dot = ε_dot[1:9]
            κ_t_dot = ε_dot[10:18]
        end
        integration_results = RK4_explicit(B, γ_e, κ_e, γ_t_dot, κ_t_dot, h_step)
        B_update = integration_results[1]
        γ_e_update = integration_results[2]
        κ_e_update = integration_results[3]
        γ_e_dot = (γ_e_update - γ_e)/h_step
        γ_p_dot_val = γ_t_dot - γ_e_dot
        κ_e_dot = (κ_e_update - κ_e)/h_step
        κ_p_dot_val = κ_t_dot - κ_e_dot
        B_dot_val = (B_update - B)/h_step
        B = B_update
        γ_e = γ_e_update
        κ_e = κ_e_update
        
        γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
        γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
        κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
        κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
 
        # Call the functions to calculate the incremental elasto-plastic stiffnesses
        Eep_val = Eep_h_squared(B, γ_e, κ_e)
        Fep_val = Fep_h_squared(B, γ_e, κ_e)
        Kep_val = Kep_h_squared(B, γ_e, κ_e)
        Mep_val = Mep_h_squared(B, γ_e, κ_e)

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
        λ_vals[time_step] = λfunc(B, γ_e, κ_e, γtotdot, κtotdot)
        I_vals[time_step] = (π/60)*(1 - θ_I*B)*ρ*(dmax^5)
        # Save all the incremental tensors as well
        Eep_vals[:, :, time_step] = Eep_val
        Fep_vals[:, :, time_step] = Fep_val
        Kep_vals[:, :, time_step] = Kep_val
        Mep_vals[:, :, time_step] = Mep_val

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
    end
    return τ_vals, μ_vals, γ_e_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, EB_vals, λ_vals, I_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


function loading_protocol_h_squared_implicit(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B)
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
    I_vals = zeros(Float64, (n_timesteps + 1))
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

    # Create the residual control vector
    residual_control_vector = vcat([false], stress_control_vector)
    # Create the residual vector
    residual_vector = zeros(Float64, (19))

    # Loop through time
    for time_step in 1:n_timesteps + 1
        integration_results = RK4_implicit(B, γ_e, κ_e, γ_t_dot, κ_t_dot, h_step, σ_dot, stress_control_vector, residual_control_vector, residual_vector)
        B_update = integration_results[1]
        γ_e_update = integration_results[2]
        κ_e_update = integration_results[3]
        γ_e_dot = (γ_e_update - γ_e)/h_step
        γ_p_dot_val = γ_t_dot - γ_e_dot
        κ_e_dot = (κ_e_update - κ_e)/h_step
        κ_p_dot_val = κ_t_dot - κ_e_dot
        B_dot_val = (B_update - B)/h_step
        B = B_update
        γ_e = γ_e_update
        κ_e = κ_e_update
        
        γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
        γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
        κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
        κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot
 
        # Call the functions to calculate the incremental elasto-plastic stiffnesses
        Eep_val = Eep_h_squared(B, γ_e, κ_e)
        Fep_val = Fep_h_squared(B, γ_e, κ_e)
        Kep_val = Kep_h_squared(B, γ_e, κ_e)
        Mep_val = Mep_h_squared(B, γ_e, κ_e)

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
        λ_vals[time_step] = λfunc(B, γ_e, κ_e, γtotdot, κtotdot)
        I_vals[time_step] = (π/60)*(1 - θ_I*B)*ρ*(dmax^5)
        # Save all the incremental tensors as well
        Eep_vals[:, :, time_step] = Eep_val
        Fep_vals[:, :, time_step] = Fep_val
        Kep_vals[:, :, time_step] = Kep_val
        Mep_vals[:, :, time_step] = Mep_val

        # Print a tracking stress
        println("τ[1, 1] = ", τ_vals[1, time_step])
        println("τ[2, 2] = ", τ_vals[5, time_step])
        println("τ[3, 3] = ", τ_vals[9, time_step])
        println("y = ", y_vals[time_step])
    end
    return τ_vals, μ_vals, γ_e_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, EB_vals, λ_vals, I_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals
end


#results = loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, λ)
#results = loading_protocol_h_squared_explicit(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B)
results = loading_protocol_h_squared_implicit(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B)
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

time_vec = 1:n_timesteps + 1

# Now save them
#=save(save_filename, Dict("Bres"=>Bres, "γeres"=>γeres,"κeres"=>κeres, 
"τres"=>τres, "μres"=>μres, "pres"=>pres, "qres"=>qres,"yres"=>yres, "EBres"=>EBres,
"Eepres"=>Eepres, "Fepres"=>Fepres, "Kepres"=>Kepres, "Mepres"=>Mepres,
"γtotres"=>γtotres, "κtotres"=>κtotres, "γpres"=>γpres, "κpres"=>κpres,
"γedotres"=>γedotres, "γpdotres"=>γpdotres, "γtdotres"=>γtdotres,
"κedotres"=>κedotres, "κpdotres"=>κpdotres, "κtdotres"=>κtdotres,
"Bdotres"=>Bdotres, "λres"=>λres, "Ires"=>Ires))=#

println("B_max = ", last(Bres))

# Now plot them
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [τres[1, 1, :], τres[1, 2, :], τres[2, 2, :], τres[3, 3, :]], label="", xlabel=L"$t$", ylabel=L"$\tau$")
p2 = plot(time_vec, pres, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, qres, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(pres, qres, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, Bres, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, yres, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p8 = plot(time_vec, [γeres[1, 1, :], γeres[1, 2, :], γeres[1, 3, :], γeres[2, 1, :], γeres[2, 2, :], γeres[2, 3, :], γeres[3, 1, :], γeres[3, 2, :], γeres[3, 3, :]], xlabel=L"$t$", ylabel=L"$\varepsilon^{e}_{11}$", label="")

plot(p1, p2, p3, p4, p5, p6, p7, p8, layout = (4, 2))
