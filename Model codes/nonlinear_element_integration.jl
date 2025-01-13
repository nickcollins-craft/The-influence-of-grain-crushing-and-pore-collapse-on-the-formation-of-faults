#=This file instantiates a particular loading protocol and solves the model equations for the given loading protocol, saves the results, then plots them=#
using Plots
using LaTeXStrings
using FileIO
using LinearAlgebra
using ProgressBars
# Add BenchmarkTools for performance testing
using BenchmarkTools
include("nonlinear_material_parameters.jl")
include("nonlinear_model_functions.jl")

# Print what we're doing
println("loadtype = ", load_type, " χ = ", χ_nought, " ζ = ", ζ, " p_frac = ", p_frac)


# Initialise the model, setting ε_crush to be ε_ref
B, φ, γ_e, κ_e, σ_dot, γ_t_dot, κ_t_dot, stress_control_vector = initialise_system(0.0075, p_frac, 3, B_nought, φ_nought, load_type, γ_t_dot_applied)
λ = 0.0
#println("y = ", y(B, φ, γ_e, κ_e))
#println("F = ", F(B, φ, γ_e, κ_e))
state = vcat([B], [φ], γ_e, κ_e)
#println("y = ", y_from_state(state))
#println("F = ", F_from_state(state))
println("target strain = ", γ_t_dot_applied*tmax)


function loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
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
    #φ_e_dot_vals = zeros(Float64, (n_timesteps + 1))
    #φ_p_dot_vals = zeros(Float64, (n_timesteps + 1))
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
    # Define ε_t_dot
    ε_t_dot = vcat(γ_t_dot, κ_t_dot)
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

    # Create the residual vector we will use to hold the residual of the solves
    """ATTENTION: I HAVE GIVEN THIS THE TYPE OF ForwardDiff.DUAL WHILE EXPERIMENTING WITH REWRITING THE CODE. IT SEEMS TO WORK WHEN I CALL THE FUNCTION inplace_implicit_return_map_residual! WITH RESI_VEC AS DUAL, AND KINETIC VARIABLES AS DUAL."""
    dΨ_val = zeros(Float64, (21))#zeros(ForwardDiff.Dual{Nothing, Float64, 0}, (21))
    resi_vec = zeros(ForwardDiff.Dual, (21))
    # Create an additional control vector for the residual
    plastic_residual_stress_control_vector = vcat([false, false], stress_control_vector, [false])
    residual_weights = ones(Float64, (21))
    plastic_lower_bounds_vector = zeros(Float64, (21))
    plastic_upper_bounds_vector = zeros(Float64, (21))
    # Construct the corrected state vector
    corrected_state = zeros(Float64, (21))
    # Construct the kinetic variables vector
    """ATTENTION: I HAVE GIVEN THIS THE TYPE OF ForwardDiff.DUAL, WHILE EXPERIMENTING WITH REWRITING THE CODE. IT SEEMS TO WORK WHEN I CALL THE FUNCTION implicit_return_map WITH KINETIC VARIABLES AS DUAL. IN THIS CASE I DON'T THINK THE FUNCTION NEEDS TO KNOW ANYTHING ABOUT THE TYPE OF THE RESIDUAL VECTOR (I.E. IT ALLOCATES IT ITSELF). HOWEVER, IT IS POSSIBLE (PROBABLE?) THAT THE CORRECT THING TO DO IS NOT HAVE THE KINETIC VARIABLES AS DUAL, BUT INSTEAD TO USE GET_TMP FROM PreallocationTools.jl. THIS HAS NOT BEEN TESTED YET."""
    kinetic_variables = zeros(Float64, (67))#zeros(ForwardDiff.Dual{Nothing, Float64, 0}, (67))
    for time_step in ProgressBar(1:n_timesteps + 1)
        # Apply the predictor-corrector method
        #new_state_variables, ε_t_dot = implicit_return_map_stress_control_wrapper_function(new_state_variables, current_state_variables, ε_t_dot, #stress_control_vector, σ_dot)
        # Get the variables out of the state vector and update the system
        #B_new = new_state_variables[1]
        #φ_new = new_state_variables[2]
        #γ_e_new = new_state_variables[3:11]
        #κ_e_new = new_state_variables[12:20]
        #λ_new = new_state_variables[21]
        trial_state_dual = zeros(ForwardDiff.Dual, (21))
        new_state_variables = zeros(Float64, (21))#zeros(ForwardDiff.Dual{Nothing, Float64, 0}, (21))
        current_state_variables_dual = zeros(ForwardDiff.Dual{Nothing, Float64, 0}, (21))
        parameters = (dΨ_val, kinetic_variables, new_state_variables, current_state_variables_dual)
        @btime elastic_prediction_alt_version_2($new_state_variables, $dΨ_val, $kinetic_variables, $current_state_variables, $ε_t_dot)
        
        #println("new_state_variables = ", new_state_variables)
        #println("ε_t_dot = ", ε_t_dot)
        readline()
        current_state_variables = new_state_variables
        # Then check if correction required, and do it if necessary
        #if y_from_state(elastic_trial_state) < 0.0 #y(B_trial, φ_trial, γ_e_trial, κ_e_trial) < 0.0
            # Successful elastic prediction
        #    B = B_trial
            #φ_e_dot_val = (φ_trial - φ)/h_step
        #    φ_dot_val = (φ_trial - φ)/h_step#φ_e_dot_val
        #    φ = φ_trial
        #    γ_e_dot = (γ_e_trial - γ_e)/h_step
        #    γ_e = γ_e_trial
        #    γ_p_dot_val = zeros(Float64, (9))
        #    κ_e_dot = (κ_e_trial - κ_e)/h_step
        #    κ_e = κ_e_trial
        #    κ_p_dot_val = zeros(Float64, (9))
            #φ_p_dot_val = 0.0
        #    B_dot_val = 0.0
        #    if sum(stress_control_vector) >= 1
        #        γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
        #        κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
        #    end
        #    γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
        #    γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
        #    κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
        #    κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot

            # Update the current state
        #    current_state[1] = B
        #    current_state[2] = φ
        #    current_state[3:11] = γ_e
        #    current_state[12:20] = κ_e

            # The value of the the secondary quantities that we will use in our LSA depends on whether plasticity has occurred, so here we calculate the purely elastic values
            #Eep = Eel_func(B, φ, γ_e)
            #Fep = zeros(Float64, (9, 9))
            #Kep = Kel_func(B, φ, κ_e)
            #Mep = dμdκ(B, φ)
        #else
            #if SciMLBase.successful_retcode(solution)
            #    new_state = solution.u
            #else
            #    println("Implicit return map failed")
            #    break
            #end
        #    B_update = new_state[1]
        #    φ_update = new_state[2]
        #    γ_e_update = new_state[3:11]
        #    κ_e_update = new_state[12:20]
        #    λ = new_state[21]
        #    γ_e_dot = (γ_e_update - γ_e)/h_step
        #    γ_p_dot_val = (γ_e_trial - γ_e_update)/h_step
        #    κ_e_dot = (κ_e_update - κ_e)/h_step
        #    κ_p_dot_val = (κ_e_trial - κ_e_update)/h_step
            #φ_e_dot_val = φ_e_dot_prefactor(φ_update)*ε_v_e(γ_e_dot)
        #    φ_dot_val = (φ_update - φ)/h_step
            #φ_p_dot_val = φ_dot_val - φ_e_dot_val
        #    B_dot_val = (B_update - B)/h_step
        #    B = B_update
        #    φ = φ_update
        #    γ_e = γ_e_update
        #    κ_e = κ_e_update
        #    if sum(stress_control_vector) >= 1
        #        γ_t_dot[stress_control_vector[1:9]] = γ_e_dot[stress_control_vector[1:9]] + γ_p_dot_val[stress_control_vector[1:9]]
        #        κ_t_dot[stress_control_vector[10:18]] = κ_e_dot[stress_control_vector[10:18]] + κ_p_dot_val[stress_control_vector[10:18]]
        #    end
        #    γ_p_accumulated = γ_p_accumulated + h_step*γ_p_dot_val
        #    γ_t_accumulated = γ_t_accumulated + h_step*γ_t_dot
        #    κ_p_accumulated = κ_p_accumulated + h_step*κ_p_dot_val
        #    κ_t_accumulated = κ_t_accumulated + h_step*κ_t_dot

            # Update current state
        #    current_state[1:20] = new_state[1:20]


            # Now calculate the the incremental elasto-plastic stiffnesses when plasticity has occurred
            #Eep = Eep_func(B, φ, γ_e, κ_e)
            #Fep = Fep_func(B, φ, γ_e, κ_e)
            #Kep = Kep_func(B, φ, γ_e, κ_e)
            #Mep = Mep_func(B, φ, γ_e, κ_e)
        #end

        #println("B = ", B)
        #println("φ = ", φ)
        #println("γ_e = ", γ_e)
        #println("κ_e = ", κ_e)
        #println("λ = ", λ)
        #y_val = y(B, φ, γ_e, κ_e)
        #println("y = ", y_from_state(current_state))
        #println("y = ", y_val)


        # Save everything
        τ_vals[:, time_step] = τ_from_Ψ(current_state_variables)#τ(B, φ, γ_e, κ_e)
        μ_vals[:, time_step] = μ_from_Ψ(current_state_variables)#μ(B, φ, γ_e, κ_e)
        γ_e_vals[:, time_step] = current_state_variables[3:11]
        γ_e_v_vals[time_step] = ε_v_e(current_state_variables[3:11])
        κ_e_vals[:, time_step] = current_state_variables[12:20]
        y_vals[time_step] = y_from_state(current_state_variables)#y(B, φ, γ_e, κ_e)
        #γ_e_dot_vals[:, time_step] = γ_e_dot
        #γ_p_dot_vals[:, time_step] = γ_p_dot_val
        #γ_t_dot_vals[:, time_step] = γ_t_dot
        #γ_p_acc_vals[:, time_step] = γ_p_accumulated
        #γ_t_acc_vals[:, time_step] = γ_t_accumulated
        #κ_e_dot_vals[:, time_step] = κ_e_dot
        #κ_p_dot_vals[:, time_step] = κ_p_dot_val
        #κ_t_dot_vals[:, time_step] = κ_t_dot
        #κ_p_acc_vals[:, time_step] = κ_p_accumulated
        #κ_t_acc_vals[:, time_step] = κ_t_accumulated
        p_vals[time_step] = p_from_state(current_state_variables)#p(B, φ, γ_e, κ_e)
        q_vals[time_step] = q_from_state(current_state_variables)#q(B, φ, γ_e, κ_e)
        B_vals[time_step] = current_state_variables[1]
        #B_dot_vals[time_step] = B_dot_val
        φ_vals[time_step] = current_state_variables[2]
        χ_vals[time_step] = χ_from_state(current_state_variables)#χ(B, φ)
        F_vals[time_step] = F_from_state(current_state_variables)#F(B, φ, γ_e, κ_e)
        EB_vals[time_step] = EB_from_Ψ(current_state_variables)#EB(φ, γ_e, κ_e)
        ω_vals[time_step] = ω_from_state(current_state_variables)#ω(B, φ, γ_e, κ_e)
        λ_vals[time_step] = current_state_variables[21]
        #φ_dot_vals[time_step] = φ_dot_val
        #φ_e_dot_vals[time_step] = φ_e_dot_val
        #φ_p_dot_vals[time_step] = φ_p_dot_val
        I_vals[:, :, time_step] = (π/60)*current_state_variables[2]*(1 - θ_I*current_state_variables[1])*ρ_s*(dmax^5)*I(3)
        ρ_vals[time_step] = current_state_variables[2]*ρ_s
        #Eep_vals[:, :, time_step] = Eep
        #Fep_vals[:, :, time_step] = Fep
        #Kep_vals[:, :, time_step] = Kep
        #Mep_vals[:, :, time_step] = Mep
    end
    return τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, λ_vals, I_vals, ρ_vals
    #τ_vals, μ_vals, γ_e_vals, γ_e_v_vals, κ_e_vals, y_vals, γ_e_dot_vals, γ_p_dot_vals, γ_t_dot_vals, γ_p_acc_vals, γ_t_acc_vals, κ_e_dot_vals, κ_p_dot_vals, κ_t_dot_vals, κ_p_acc_vals, κ_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals, φ_dot_vals, φ_e_dot_vals, φ_p_dot_vals, λ_vals, Eep_vals, Fep_vals, Kep_vals, Mep_vals, I_vals, ρ_vals
end


results = loading_protocol(γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B, φ, λ)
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
#φedotres = results[27]
#φpdotres = results[28]
λres = results[27]
#Eepres = reshape(results[30], (3, 3, 3, 3, n_timesteps + 1))
#Fepres = reshape(results[31], (3, 3, 3, 3, n_timesteps + 1))
#Kepres = reshape(results[32], (3, 3, 3, 3, n_timesteps + 1))
#Mepres = reshape(results[33], (3, 3, 3, 3, n_timesteps + 1))
Ires = results[28]
ρres = results[29]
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
