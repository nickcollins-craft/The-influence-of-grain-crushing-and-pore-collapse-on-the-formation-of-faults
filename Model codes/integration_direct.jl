#= This is a code to integrate the Cosserat Breakage Mechanics model under
arbitrary boundary conditions i.e. with stress, strain or mixed controls=#

using FileIO
using DifferentialEquations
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
#stress_control[2, 2] = true
#stress_control[3, 3] = true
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
γ_e = [elastic_strain_initial/4 0 0; 0 elastic_strain_initial/4 0; 0 0 elastic_strain_initial/4]
κ_e = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
B = B_nought
φ = φ_nought
#=B = 2.0330491876059324e-28
φ = 0.49999999999946015
γ_e = [0.03833281650159251 0.024000000000000014 0.0; 0.024000000000000014 0.02555521099483611 0.0; 0.0 0.0 0.02555521099483611]
κ_e = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]=#

# Generalised strain vector
ε_dot = vcat(reshape(γtotdot, (ndim^2)), reshape(κtotdot, (ndim^2)))
# Generalised stress vector
σ_dot = vcat(reshape(stressdot, (ndim^2)), reshape(coupledot, (ndim^2)))

# Create the vector listing the points where we need to save the results
save_times = [i for i in 0:n_timesteps]

# Get the initial values of the generalised stress and strain rates
function integration_run(B, φ, γ_e, κ_e, ε_dot, σ_dot)
    # Declare some vectors to store the results
    Bvals = zeros(Float64, (n_timesteps+1))
    φvals = zeros(Float64, (n_timesteps+1))
    γ_e_vals = zeros(Float64, (ndim, ndim, n_timesteps+1))
    κ_e_vals = zeros(Float64, (ndim, ndim, n_timesteps+1))
    γdot_vals = zeros(Float64, (ndim, ndim, n_timesteps+1))
    κdot_vals = zeros(Float64, (ndim, ndim, n_timesteps+1))
    # Store the initial values
    Bvals[1] = B
    φvals[1] = φ
    γ_e_vals[:, :, 1] = γ_e
    κ_e_vals[:, :, 1] = κ_e
    γdot_vals[:, :, 1] = reshape(ε_dot[1:9], (3, 3))
    κdot_vals[:, :, 1] = reshape(ε_dot[10:18], (3, 3))
    println("B = ", B)
    println("φ = ", φ)
    println("γ_e = ", γ_e)
    println("κ_e = ", κ_e)
    # Make a loop to integrate through time with flexible time sub-stepping
    t = 1.0
    dt = dt_max
    save_counter = 1
    dt_success_counter = 0
    dt_fail = [dt_max]
    yield_trial = false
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

        # Initialise δ_A for drift correction
        δ_A = ymix(B, φ, γ_e, κ_e)

        # Construct a vector of the current state
        current_state = vcat(B, φ, reshape(γ_e, (ndim^2)), reshape(κ_e, (ndim^2)))

        #= Now we calculate an initial forward RK4 step so that we have an initial
        guess for the state at the next time step that can then be iterated in the
        implicit method =#

        # Calculate the incremental stiffness as a matrix
        incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]
        #incremental_stiffness = [[reshape(Eep_updated(B, φ, γ_e, κ_e, δ_A), (ndim^2, ndim^2)) reshape(Fep_updated(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep_updated(B, φ, γ_e, κ_e, δ_A), (ndim^2, ndim^2)) reshape(Mep_updated(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]

        #= Get the stiffness relationship between the stress rates and the strain rates
        starting with unknown stress to known strain=#
        Euk = incremental_stiffness[.!control, .!control]
        # The unkown stress to unknown strain
        Euu = incremental_stiffness[.!control, control]
        # The known stress to known strain
        Ekk = incremental_stiffness[control, .!control]
        # The known stress to unknown strain
        Eku = incremental_stiffness[control, control]

        # Calculate the unknown strain rates, modifying our guess if we failed
        # the previous step
        #if dt_success_counter == 0 && t > 1.0
        #    ε_u_guess = ε_u_guess/2
        #else
        ε_u_guess = inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control])
        #end
        println("ε_u_guess = ", ε_u_guess)

        #= Now, we implement a check on the first value of the increment, so
        that we don't pass NaNs to the nlsolve (which blows up, rather than
        returning NaN) =#
        ε_dot_guess = ε_dot
        j = 1
        for i = 1:size(ε_dot)[1]
            if control[i] == 1
                ε_dot_guess[i] = ε_u_guess[j]
                j = j + 1
            end
        end
        γtotdot_guess = reshape(ε_dot[1:ndim^2], (ndim, ndim))
        κtotdot_guess = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

        # Update the guess state values
        runge_guess = RK4(B, φ, γ_e, κ_e, γtotdot_guess, κtotdot_guess, dt)
        #runge_guess = RK4_updated(B, φ, γ_e, κ_e, γtotdot_guess, κtotdot_guess, δ_A, dt)
        B_guess = B + runge_guess[1]
        φ_guess = φ + runge_guess[2]
        γ_e_guess = γ_e + runge_guess[3]
        κ_e_guess = κ_e + runge_guess[4]

        # Test the guess values for good behaviour
        trial = true
        if isnan(B_guess) || isinf(B_guess)
            println("Nan/Inf fail: guess failed at dt = ", dt)
            println("B_guess = ", B_guess)
            println("B_current = ", B)
            println("φ_current = ", φ)
            println("γ_e_current = ", γ_e)
            dt_fail = append!(dt_fail, dt)
            dt = dt/2
            dt_success_counter = 0
            trial = false
        elseif isnan(φ_guess) || isinf(φ_guess)
            println("Nan/Inf fail: guess failed at dt = ", dt)
            println("φ_guess = ", φ_guess)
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
                    if isnan(γ_e_guess[i, j]) || isinf(γ_e_guess[i, j])
                        println("Nan/Inf fail: guess failed at dt = ", dt)
                        println("γ_e_guess = ", γ_e_guess[i, j])
                        println("B_current = ", B)
                        println("φ_current = ", φ)
                        println("γ_e_current = ", γ_e)
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                        break
                    elseif isnan(κ_e_guess[i, j]) || isinf(κ_e_guess[i, j])
                        println("Nan/Inf fail: guess failed at dt = ", dt)
                        println("κ_e_trial = ", κ_e_trial[i, j])
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                        break
                    elseif i != j && γ_e_guess[i, j] < 0.0
                        println("Sign switch fail: guess failed at dt = ", dt)
                        println("γ_e_trial = ", γ_e_guess[i, j])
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
            end
        end

        #= Put the trial values inside an if so that only non NaN guesses are
        tested =#
        if trial
            #= Now implement the non-linear solve to try and get behaviour that respects
            the stress rate loading conditions =#
            if sum(control) > 0
                #=if ymix(B_guess, φ_guess, γ_e_guess, κ_e_guess) > 0.0
                    residual = zeros(Float64, (size(ε_u_guess)[1] + 1))
                    ε_u_extended = ε_u_guess
                    ε_u_extended = vcat(ε_u_extended, [0.0])
                    nlsolution = nlsolve(ε_u_extended -> stress_rate_yield_residual!(residual, B, φ, γ_e, κ_e, ε_u_extended, ε_dot[.!control], σ_dot, control, dt), ε_u_guess, iterations = 100)
                else=#
                residual = zeros(Float64, size(ε_u_guess))
                nlsolution = nlsolve(ε_u -> stress_rate_residual!(residual, B, φ, γ_e, κ_e, ε_u, ε_dot[.!control], σ_dot, control, dt), ε_u_guess, method = :newton, ftol=1e-10)
                    #nlsolution = nlsolve(ε_u -> stress_rate_residual_updated!(residual, B, φ, γ_e, κ_e, δ_A, ε_u, ε_dot[.!control], σ_dot, control, dt), ε_u_guess, iterations = 100, method = :newton)
                #end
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
            end
            γtotdot = reshape(ε_dot[1:ndim^2], (ndim, ndim))
            κtotdot = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

            # Update the trial state values
            runge_result = RK4(B, φ, γ_e, κ_e, γtotdot, κtotdot, dt)
            #runge_result = RK4_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A, dt)
            B_trial = B + runge_result[1]
            φ_trial = φ + runge_result[2]
            γ_e_trial = γ_e + runge_result[3]
            κ_e_trial = κ_e + runge_result[4]
            trial_state_vec = vcat(B_trial, φ_trial, reshape(γ_e_trial, (ndim^2)), reshape(κ_e_trial, (ndim^2)))

            # Now check the trial values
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
                        elseif i != j && γ_e_trial[i, j] < 0.0
                            println("Sign switch fail: trial failed at dt = ", dt)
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
                end
            end
        end

        #= Run one last check on the stress rate condition in case the non-linear
        solve couldn't converge it properly, and check that the yield surface
        doesn't run outside acceptable limits =#
        if sum(control) > 0
            if trial
                stress_res = true
                provisional_stress = τ(B_trial, φ_trial, γ_e_trial, κ_e_trial)
                provisional_couple = μ(B_trial, φ_trial, γ_e_trial, κ_e_trial)
                provisional_σ = vcat(reshape(provisional_stress, (9)), reshape(provisional_couple, (9)))
                current_σ = vcat(reshape(τ(B, φ, γ_e, κ_e), (9)), reshape(μ(B, φ, γ_e, κ_e), (9)))
                provisional_residual_stress_rate = ((provisional_σ[control] - current_σ[control])/dt) - σ_dot[control]
                for i in 1:size(provisional_residual_stress_rate)[1]
                    if abs(provisional_residual_stress_rate[i]) > σ_res_tol
                        println("Stress residual fail: trial failed at dt = ", dt)
                        println("γ_e_trial = ", γ_e_trial[i, j])
                        println("B_current = ", B)
                        println("φ_current = ", φ)
                        println("γ_e_current = ", γ_e)
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                        stress_res = false
                        break
                    end
                end
                # If we pass the stress residual test, check the yield surface
                if stress_res
                    y_val = ymix(B, φ, γ_e, κ_e)
                    y_trial = ymix(B_trial, φ_trial, γ_e_trial, κ_e_trial)
                    # First try and stop it from going too far over
                    if y_val < 0.0 && y_trial > 0.025
                        println("Yield surface fail: trial failed at dt = ", dt)
                        println("γ_e_trial = ", γ_e_trial)
                        println("B_current = ", B)
                        println("φ_current = ", φ)
                        println("γ_e_current = ", γ_e)
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false
                    # Next, try and stop it from creeping excessively upwards
                    #=elseif y_trial > 0.05
                        println("Yield surface fail: trial failed at dt = ", dt)
                        println("γ_e_trial = ", γ_e_trial)
                        println("B_current = ", B)
                        println("φ_current = ", φ)
                        println("γ_e_current = ", γ_e)
                        dt_fail = append!(dt_fail, dt)
                        dt = dt/2
                        dt_success_counter = 0
                        trial = false=#
                    end
                end
            end
        end

        # Update state variables if trial passed
        if trial
            B_old = B
            φ_old = φ
            γ_e_old = γ_e
            κ_e_old = κ_e
            t_old = t
            B = B_trial
            φ = φ_trial
            γ_e = γ_e_trial
            κ_e = κ_e_trial
            t = t + dt
            dt_success_counter = dt_success_counter + 1

            # Check the dissipation
            B_dot = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
            φ_p_dot = φpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
            γ_p_dot = γpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
            κ_p_dot = κpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
            Φ_val = Φ_func(B, φ, γ_e, κ_e, B_dot, φ_p_dot, γ_p_dot, κ_p_dot)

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
                    # Do I need to add the below??
                    save_counter = save_counter + 1
                end
            end
            println("Completed up to t = ", t)
            println("B = ", B)
            println("φ = ", φ)
            println("γ_e = ", γ_e)
            println("κ_e = ", κ_e)
            stresses = τ(B, φ, γ_e, κ_e)
            yield = ymix(B, φ, γ_e, κ_e)
            F_val = F(B, φ, γ_e, κ_e)
            println("τ = ", stresses)
            println("y = ", yield)
            println("F = ", F_val)
            println("Φ = ", Φ_val)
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
