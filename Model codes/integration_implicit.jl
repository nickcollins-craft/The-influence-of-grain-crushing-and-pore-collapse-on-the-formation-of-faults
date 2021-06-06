#= This is a code to integrate the Cosserat Breakage Mechanics model under
arbitrary boundary conditions i.e. with stress, strain or mixed controls=#

using FileIO
using DifferentialEquations
using NLsolve
using TensorOperations
include("dilation_material_parameters.jl")
include("dilation_model_functions.jl")

p_crit_zero = p_crit(0.0, φ_nought)

#= Work out the initial confining elastic strain taking into account the
possibility of non-zero breakage. EQUATIONS ONLY VALID FOR INITIAL STRAIN IN 11
DIRECTION ONLY =#
if linear
    elastic_strain_initial = p_frac*p_crit_zero/(K*(1-θ_γ*B_nought))
else
    #elastic_strain_initial = ((p_frac*p_crit_zero*sqrt(ε_v_e_ref))/((1 - θ_γ*B_nought)*K))^(2/3)
    elastic_strain_initial = p_frac*γ11crit(B_nought, φ_nought)
end

# Stress control matrix. If 1, stress controlled entry, if 0 strain controlled
stress_control = falses(ndim, ndim)
couple_control = falses(ndim, ndim)
# INSERT STRESS CONTROLS HERE IF NECESSARY
stress_control[1, 1] = true
#=couple_control[INDEX] = 1=#

# Weld together into general control vector
control = [reshape(stress_control, ndim^2); reshape(couple_control, ndim^2)]
# (False) loading rates (we will recalculate ones subject to stress control)
γtotdot = [0 strain_rate 0; strain_rate 0 0; 0 0 0]
κtotdot = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
# Stress and couple *rates*
stressdot = [0. 0. 0; 0 0 0; 0 0 0]
coupledot = [0. 0. 0; 0 0 0; 0 0 0]

# Initial conditions
γ_e = [elastic_strain_initial/3 0 0; 0 elastic_strain_initial/3 0; 0 0 elastic_strain_initial/3]
κ_e = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
B = B_nought
φ = φ_nought

# Generalised strain vector
ε_dot = vcat(reshape(γtotdot, (ndim^2)), reshape(κtotdot, (ndim^2)))
# Generalised stress vector
σ_dot = vcat(reshape(stressdot, (ndim^2)), reshape(coupledot, (ndim^2)))

# Create the vector listing the points where we need to save the results
save_times = [i for i in 0:n_timesteps]


# Get the initial values of the generalised stress and strain rates
function integration_run(B, φ, γ_e, κ_e, ε_dot, σ_dot)
    # Declare some vectors to store the results
    Bvals = zeros(Float64, (n_timesteps + 1))
    φvals = zeros(Float64, (n_timesteps + 1))
    γ_e_vals = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    κ_e_vals = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    γdot_vals = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    κdot_vals = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    # Store the initial values
    Bvals[1] = B
    φvals[1] = φ
    γ_e_vals[:, :, 1] = γ_e
    κ_e_vals[:, :, 1] = κ_e
    γdot_vals[:, :, 1] = reshape(ε_dot[1:9], (3, 3))
    κdot_vals[:, :, 1] = reshape(ε_dot[10:18], (3, 3))
    # Make a loop to integrate through time with flexible time sub-stepping
    t = 1.0
    dt = dt_max
    save_counter = 1
    dt_success_counter = 0
    dt_fail = [dt_max]
    while t <= n_timesteps + 1
        #= If we have 10 successful integrations in a row, enlarge dt to the last
        value that it failed at, unless we're at dt_max, in which case stay there.
        Otherwise, move dt to halfway between just completed successful time step
        and the last failed time_step =#
        if dt_success_counter == 10 && dt != dt_max
            dt = dt_fail[end]
            dt_fail = dt_fail[1:(end - 1)]
            dt_success_counter = 0
        elseif dt_success_counter > 0
            dt = (dt + dt_fail[end])/2
        end

        # Construct a vector of the current state
        current_state = vcat(B, φ, reshape(γ_e, (ndim^2)), reshape(κ_e, (ndim^2)))

        #= Now we calculate an initial forward RK4 step so that we have an initial
        guess for the state at the next time step that can then be iterated in the
        implicit method =#

        # Calculate the incremental stiffness as a matrix
        incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]

        #= Get the stiffness relationship between the stress rates and the strain rates
        starting with unknown stress to known strain=#
        Euk = incremental_stiffness[.!control, .!control]
        # The unkown stress to unknown strain
        Euu = incremental_stiffness[.!control, control]
        # The known stress to known strain
        Ekk = incremental_stiffness[control, .!control]
        # The known stress to unknown strain
        Eku = incremental_stiffness[control, control]

        # Calculate the unknown strain rates, assuming we have a more or less
        # linear behaviour
        ε_u_guess = inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control])

        #= Now implement the non-linear solve to try and get behaviour that respects
        the stress rate loading conditions =#
        residual = zeros(Float64, size(ε_u_guess))
        nlsolution = nlsolve(ε_u -> stress_rate_residual!(residual, B, φ, γ_e, κ_e, ε_u, ε_dot[.!control], σ_dot, control, dt), ε_u_guess, iterations = 50)
        # Extract the zero vector
        ε_u = nlsolution.zero

        # Replace unknown strain rate with calculated result
        j = 1
        for i = 1:size(ε_dot)[1]
            if control[i] == 1
                ε_dot[i] = ε_u[j]
                j = j + 1
            end
        end
        γtotdot = reshape(ε_dot[1:ndim^2], (ndim, ndim))
        κtotdot = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

        # Update the trial state values
        runge_result = RK4(B, φ, γ_e, κ_e, γtotdot, κtotdot, dt)
        B_trial = B + runge_result[1]
        φ_trial = φ + runge_result[2]
        γ_e_trial = γ_e + runge_result[3]
        κ_e_trial = κ_e + runge_result[4]
        trial_state_vec = vcat(B_trial, φ_trial, reshape(γ_e_trial, (ndim^2)), reshape(κ_e_trial, (ndim^2)))
        #trial_rate_vec = vcat(ε_dot, σ_dot)

        # Check for NaNs, and if so halve the time-step and discard previous value
        trial = true
        if isnan(B_trial) || isinf(B_trial)
            println("Nan/Inf fail: trial failed at dt = ", dt)
            println("B_trial = ", B_trial)
            println("B_current = ", B)
            println("φ_current = ", φ)
            println("γ_e_current = ", γ_e)
            dt_fail = append!(dt_fail, dt)
            dt = dt/2
            dt_success_counter = 0
            trial = false
        elseif isnan(φ_trial) || isinf(φ_trial)
            println("Nan/Inf fail: trial failed at dt = ", dt)
            println("φ_trial = ", φ_trial)
            println("B_current = ", B)
            println("φ_current = ", φ)
            println("γ_e_current = ", γ_e)
            dt_fail = append!(dt_fail, dt)
            dt = dt/2
            dt_success_counter = 0
            trial = false
        end
        if trial
            for i in 1:ndim
                for j in 1:ndim
                    if isnan(γ_e_trial[i, j]) || isinf(γ_e_trial[i, j])
                        println("Nan/Inf fail: trial failed at dt = ", dt)
                        println("γ_e_trial = ", γ_e_trial[i, j])
                        println("B_current = ", B)
                        println("φ_current = ", φ)
                        println("γ_e_current = ", γ_e)
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                        break
                    elseif isnan(κ_e_trial[i, j]) || isinf(κ_e_trial[i, j])
                        println("Nan/Inf fail: trial failed at dt = ", dt)
                        println("κ_e_trial = ", κ_e_trial[i, j])
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                        break
                    #elseif i != j && γ_e_trial[i, j] < 0.0
                    #    println("Sign switch fail: trial failed at dt = ", dt)
                    #    println("γ_e_trial = ", γ_e_trial[i, j])
                    #    println("B_current = ", B)
                    #    println("φ_current = ", φ)
                    #    println("γ_e_current = ", γ_e)
                    #    dt_fail = append!(dt_fail, dt)
                    #    dt = dt/2
                    #    dt_success_counter = 0
                    #    trial = false
                    #    break
                    end
                end
            end
        end

        # Now implement the non-linear solve for the implicit step, assuming a good dt
        if trial
            # Create the residual vector for the *state* variables
            state_residual = zeros(Float64, (20))
            # Construct a vector that contains the *state* variables, and the *rate*
            # variables for the dofs under stress control
            new_state_and_controlled_rate_vector = vcat(trial_state_vec, ε_u)
            #println("n_s_a_c_r_v.shape = ", size(new_state_and_controlled_rate_vector))
            # Perform a non-linear solve to minimise the residual *only on the
            # state variables, but by allowing the unknown strain rates to also
            # be varied by the solver. Hence, the size of the residual vector
            # and the input vector are not the same
            nlresult = nlsolve(new_state_and_controlled_rate_vector -> residual_state_vector!(state_residual, new_state_and_controlled_rate_vector, current_state, ε_dot, control, dt), new_state_and_controlled_rate_vector, iterations = 50, method = :trust_region)
            new_state = nlresult.zero
            new_rate = new_state[21:end]
            ε_dot[control] = new_rate
            B_new = new_state[1]
            φ_new = new_state[2]
            γ_e_new = reshape(new_state[3:11], (ndim, ndim))
            κ_e_new = reshape(new_state[12:20], (ndim, ndim))
            # Calculate the new incremental stiffness matrix
            new_incremental_stiffness = [[reshape(Eep(B_new, φ_new, γ_e_new, κ_e_new), (ndim^2, ndim^2)) reshape(Fep(B_new, φ_new, γ_e_new, κ_e_new), (ndim^2, ndim^2))]; [reshape(Kep(B_new, φ_new, γ_e_new, κ_e_new), (ndim^2, ndim^2)) reshape(Mep(B_new, φ_new, γ_e_new, κ_e_new), (ndim^2, ndim^2))]]
            σ_dot_new = new_incremental_stiffness*ε_dot
            τ_dot = zeros(Float64, (ndim, ndim))
            γ_dot_new = reshape(ε_dot[1:9], (ndim, ndim))
            @tensor begin
                τ_dot[i, j] = Eep(B_new, φ_new, γ_e_new, κ_e_new)[i, j, k, l]*γ_dot_new[k, l]
            end
            println("σ_dot_new = ", σ_dot_new)
            println("τ_dot_new = ", τ_dot)
            println("τ_current = ", τ(B, φ, γ_e, κ_e)[1, 1])
            println("τ_new = ", τ(B_new, φ_new, γ_e_new, κ_e_new)[1, 1])

            #= Run a new check to make sure the implicit solver respected any
            stress rate conditions, and fail the step if not =#
            #provisional_stress = τ(new_state[1], new_state[2], reshape(new_state[3:11], (ndim, ndim)), reshape(new_state[12:20], (ndim, ndim)))
            #provisional_couple = μ(new_state[1], new_state[2], reshape(new_state[3:11], (ndim, ndim)), reshape(new_state[12:20], (ndim, ndim)))
            #provisional_σ = vcat(reshape(provisional_stress, (9)), reshape(provisional_couple, (9)))
            #current_σ = vcat(reshape(τ(B, φ, γ_e, κ_e), (9)), reshape(μ(B, φ, γ_e, κ_e), (9)))
            #provisional_residual_stress_rate = ((provisional_σ[control] - current_σ[control])/dt) - σ_dot[control]
            σ_control_residual = (σ_dot_new[control] - σ_dot[control])*dt
            println("σ_residual = ", σ_control_residual)
            for i in 1:size(σ_control_residual)[1]
                if abs(σ_control_residual[i]) > σ_res_tol
                    println("Residual fail: trial failed at dt = ", dt)
                    println("provisional_residual_stress_rate = ", σ_control_residual)
                    println("γ_e_trial = ", γ_e_trial[i, j])
                    println("B_current = ", B)
                    println("φ_current = ", φ)
                    println("γ_e_current = ", γ_e)
                    dt_fail = append!(dt_fail, dt)
                    dt = dt/2
                    dt_success_counter = 0
                    trial = false
                    break
                end
            end

            # Update the variables only if trial is passed
            if trial
                # Make explicit the values of the variables
                B_old = B
                φ_old = φ
                γ_e_old = γ_e
                κ_e_old = κ_e
                t_old = t
                B = B_new
                φ = φ_new
                γ_e = γ_e_new
                κ_e = κ_e_new
                t = t + dt
                dt_success_counter = dt_success_counter + 1

                # Store them provided they're within the save point bounds
                if t_old <= save_counter
                    if t >= save_counter
                        # Linear interpolation of values between them
                        save_inc = ((save_counter) - t_old)/(t - t_old)
                        Bvals[save_counter] = B_old + save_inc*(B - B_old)
                        φvals[save_counter] = φ_old + save_inc*(φ - φ_old)
                        γ_e_vals[:, :, save_counter] = γ_e_old + save_inc*(γ_e - γ_e_old)
                        κ_e_vals[:, :, save_counter] = κ_e_old + save_inc*(κ_e - κ_e_old)
                        γdot_vals[:, :, save_counter] = γtotdot
                        κdot_vals[:, :, save_counter] = κtotdot
                        save_counter = save_counter + 1
                    end
                end
                println("Completed up to t = ", t)
                #println("B = ", B)
                #println("φ = ", φ)
                #println("γ_e = ", γ_e)
                #println("κ_e = ", κ_e)
                stresses = τ(B, φ, γ_e, κ_e)
                yield = ymix(B, φ, γ_e, κ_e)
                F_val = F(B, φ, γ_e, κ_e)
                println("τ = ", stresses)
                #println("y = ", yield)
                #println("F = ", F_val)
            end
        end
    end
    return Bvals, φvals, γ_e_vals, κ_e_vals, γdot_vals, κdot_vals
end

state_results = integration_run(B, φ, γ_e, κ_e, ε_dot, σ_dot)
Bvals = state_results[1]
φvals = state_results[2]
γ_e_vals = state_results[3]
κ_e_vals = state_results[4]
γdot_vals = state_results[5]
κdot_vals = state_results[6]

# Calculate the resultant stresses etc
function associated_values(Bvals, φvals, γ_e_vals, κ_e_vals, γdot_vals, κdot_vals)
    stresses = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    couples = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    ps = zeros(Float64, (n_timesteps + 1))
    qs = zeros(Float64, (n_timesteps + 1))
    ymix_vals = zeros(Float64, (n_timesteps + 1))
    Eep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps + 1))
    Fep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps + 1))
    Kep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps + 1))
    Mep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps + 1))
    Ires = zeros(Float64, (n_timesteps + 1))
    total_strains = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    total_curvatures = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    for t in 1:n_timesteps + 1
        stresses[:, :, t] = τ(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        couples[:, :, t] = μ(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        ps[t] = p(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        qs[t] = q(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        ymix_vals[t] = ymix(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Eep_res[:, :, :, :, t] = Eep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Fep_res[:, :, :, :, t] = Fep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Kep_res[:, :, :, :, t] = Kep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Mep_res[:, :, :, :, t] = Mep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Ires[t] = I_rotational(Bvals[t], φvals[t])
        if t == 1
            total_strains[:, :, t] = γ_e_vals[:, :, t]
            total_curvatures[:, :, t] = κ_e_vals[:, :, t]
        else
            total_strains[:, :, t] = total_strains[:, :, t - 1] + γdot_vals[:, :, t]
            total_curvatures[:, :, t] = total_curvatures[:, :, t - 1] + κdot_vals[:, :, t]
        end
    end
    return stresses, couples, ps, qs, ymix_vals, Eep_res, Fep_res, Kep_res, Mep_res, Ires, total_strains, total_curvatures
end
results = associated_values(Bvals, φvals, γ_e_vals, κ_e_vals, γdot_vals, κdot_vals)
stresses = results[1]
couples = results[2]
ps = results[3]
qs = results[4]
ymix_vals = results[5]
Eep_res = results[6]
Fep_res = results[7]
Kep_res = results[8]
Mep_res = results[9]
Ires = results[10]
total_strains = results[11]
total_curvatures = results[12]
plastic_strains = total_strains - γ_e_vals
plastic_curvatures = total_curvatures - κ_e_vals

# Now save them
#=save(save_filename, Dict("Bres"=>Bvals, "γeres"=>γ_e_vals, "κeres"=>κ_e_vals,
"γdotres"=>γdot_vals, "κdotres"=>κdot_vals, "τdotes"=>τdot_vals,
"μdotres"=>μdot_vals, "τres"=>stresses, "μres"=>couples, "pres"=>ps, "qres"=>qs,
"yres"=>ymix_vals, "Eepres"=>Eep_res, "Fepres"=>Fep_res, "Kepres"=>Kep_res,
"Mepres"=>Mep_res, "γtotres"=>total_strains, "κtotres"=>total_curvatures,
"γpres"=>plastic_strains, "κpres"=>plastic_curvatures))=#
