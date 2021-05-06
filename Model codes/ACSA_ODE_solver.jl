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
    elastic_strain_initial = (-K + sqrt(K^2 - 4*(((K^2)/4) + K*G/3)*(1 - (p_frac*p_crit_zero/((1 - θ_γ*B_nought)*p_ref)))))/(2*(((K^2)/4) + K*G/3))
end

# Stress control matrix. If 1, stress controlled entry, if 0 strain controlled
stress_control = falses(ndim, ndim)
couple_control = falses(ndim, ndim)
# INSERT STRESS CONTROLS HERE IF NECESSARY
#=stress_control[1, 1] = true
couple_control[INDEX] = 1=#
control = [reshape(stress_control, ndim^2); reshape(couple_control, ndim^2)]


# Write a function that describes the coupled ODE problem that we encounter
function ACSA_ODE_function!(ddu, du, u, state, r)
    # Get the strain and curvature rates at the boundary
    #=γdot = [0 du[1]/100 - u[2] 0; u[1]/100 + u[2] 0 0; 0 0 0]
    κdot = [0 0 du[2]; 0 0 0; 0 0 0]=#
    # Get the state
    B = state[1]
    φ = state[2]
    γ_e = state[3]
    κ_e = state[4]
    # Get the constant parameters
    Eep_store = Eep(B, φ, γ_e, κ_e)
    Fep_store = Fep(B, φ, γ_e, κ_e)
    Kep_store = Kep(B, φ, γ_e, κ_e)
    Mep_store = Mep(B, φ, γ_e, κ_e)
    A_1 = Eep_store[1, 2, 1, 2]
    A_2 = Eep_store[1, 2, 2, 1] + Eep_store[1, 2, 1, 2] + Eep_store[2, 1, 1, 2]
    A_3 = -Eep_store[1, 2, 2, 1] + Eep_store[1, 2, 2, 1] + Eep_store[2, 1, 2, 1]
    A_4 = Fep_store[1, 2, 1, 3]
    A_5 = -Eep_store[1, 2, 1, 2] + Eep_store[1, 2, 2, 1]
    A_6 = Fep_store[1, 2, 1, 3] + Fep_store[2, 1, 1, 3]
    A_7 = -Eep_store[1, 2, 1, 2] + Eep_store[1, 2, 2, 1] - Eep_store[2, 1, 1, 2] + Eep_store[2, 1, 2, 1]
    A_8 = Mep_store[1, 3, 1, 3]
    A_9 = -Kep_store[1, 3, 1, 2] + Kep_store[1, 3, 2, 1] + Fep_store[1, 2, 1, 3] - Fep_store[2, 1, 1, 3]
    A_10 = Mep_store[1, 2, 1, 3]
    A_11 = -Eep_store[1, 2, 1, 2] + Eep_store[1, 2, 2, 1] + Eep_store[2, 1, 1, 2] - Eep_store[2, 1, 2, 1]
    A_12 = -Kep_store[1, 3, 1, 2] + Kep_store[1, 3, 2, 1]
    A_13 = Kep_store[1, 3, 1, 2]
    A_14 = Eep_store[1, 2, 1, 2] - Eep_store[1, 3, 1, 2]
    A_15 = Kep_store[1, 3, 2, 1] + Kep_store[1, 3, 1, 2]
    A_16 = -Kep_store[1, 3, 2, 1] + Kep_store[1, 3, 2, 1]
    A_17 = Eep_store[1, 2, 2, 1] + Eep_store[2, 1, 2, 1]

    #= Write the equations in terms of second radial derivatives of the rates,
    first entry is u, second entry is ω^c=#
    ddu[1] = (-1/A_1)*(A_2*(1/r)*du[1]+A_3*(1/r^2)*u[1]+A_4*ddu[2]+A_5*du[2]+A_6*(1/r)du[2]+A_7*(1/r)*u[2])
    ddu[2] = (-1/A_8)*(A_9*du[2]+A_10*(1/r)*du[2]+A_11*u[2]+A_12*(1/r)*u[2]+A_13*ddu[1]+A_14*du[1]+A_15*(1/r)*du[1]+A_16*(1/r^2)*u[1]+A_17*(1/r)*u[1])
end


#= Now write a function that solves the radial ODE, and will in turn be used to
solve the time ODE =#
function ACSA_time_step_function!(du, u, control, t)
    #= Get the state variables for the model, and the values of the displacement
    and rotation rates at the previous time-step =#
    B = u[1]
    φ = u[2]
    γ_e = reshape(u[3:11], (ndim, ndim))
    κ_e = reshape(u[12:20], (ndim, ndim))
    initial_gradient = u[21:22]
    initial_value = u[23:24]

    #= Create a vector that acts as the parameters that are passed to the radial
    ODE =#
    state = [B, φ, γ_e, κ_e]
    radius_span = (100.0, 150.0)

    # Pass the state variables into the radial ODE
    problem = SecondOrderODEProblem(ACSA_ODE_function!, initial_gradient, initial_value, radius_span, state)
    sol = solve(problem)

    # Reconstruct the strain and curvature rates at the inner wall
    γtotdot = [0 sol[1, 1]-sol[4, 1] 0; (sol[3, 1]/100)+sol[4, 1] 0 0; 0 0 0]
    κtotdot = [0 0 sol[2, 1]; 0 0 0; 0 0 0]

    # Update the state vectors
    du[1] = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[2] = φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[3:11] = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[12:20] = κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    # Update the derivatives of the displacement and rotation rates
    du[21:22] = sol[1:2, 1] - u[21:22]
    # Update the displacement and rotation rates
    du[23:24] = sol[3:4, 1] - u[23:24]
end


# Declare the rotation and curvature rate derivatives and values at time t=0
initial_time_du = [(3/60)/100, 0.0]
initial_time_u = [3/60, 0.0]
# State variable values
γ_e = [elastic_strain_initial 0 0; 0 0 0; 0 0 0]
κ_e = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
B = B_nought
φ = φ_nought

# Create the vector listing the points where we need to save the results
save_times = [i for i in 0:n_timesteps]

# Tell the algorithm how long to integrate for
time_span = (convert(Float64, 0), convert(Float64, n_timesteps))
#= Make the initial vector of state variables (interpreting strain and stress
rates as state variables so that we have their value over time)=#
u0 = vcat(B, φ, reshape(γ_e, (ndim^2)), reshape(κ_e, (ndim^2)), initial_time_du, initial_time_u)
# Create the problem
time_prob = ODEProblem(ACSA_time_step_function!, u0, time_span, control)
#= Specify the algorithm and tell it not to use autodiff, which throws a
type error for all the implicit methods=#
#alg = Rodas5(autodiff=false)
# Solve that bad boy, giving a dtmax so that it doesn't overshoot and run into problems
time_sol = solve(time_prob, saveat=save_times, dtmax=dt_max)
# Get the state variables out and reshape them to their proper tensor form
Bvals = time_sol[1, :]
φvals = time_sol[2, :]
γ_e_vals = reshape(time_sol[3:11, :], (ndim, ndim, n_timesteps+1))
κ_e_vals = reshape(time_sol[12:20, :], (ndim, ndim, n_timesteps+1))
dudotdr_vals = reshape(time_sol[21, :], (n_timesteps+1))
dωdotdr_vals = reshape(time_sol[22, :], (n_timesteps+1))
udot_vals = reshape(time_sol[23, :], (n_timesteps+1))
ωdot_vals = reshape(time_sol[24, :], (n_timesteps+1))

#=
# Calculate the resultant stresses etc
function associated_values()
    stresses = zeros(Float64, (ndim, ndim, n_timesteps+1))
    couples = zeros(Float64, (ndim, ndim, n_timesteps+1))
    ps = zeros(Float64, (n_timesteps+1))
    qs = zeros(Float64, (n_timesteps+1))
    ymix_vals = zeros(Float64, (n_timesteps+1))
    Eep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps+1))
    Fep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps+1))
    Kep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps+1))
    Mep_res = zeros(Float64, (ndim, ndim, ndim, ndim, n_timesteps+1))
    Ires = zeros(Float64, (n_timesteps+1))
    total_strains = zeros(Float64, (ndim, ndim, n_timesteps+1))
    total_curvatures = zeros(Float64, (ndim, ndim, n_timesteps+1))
    F_res = zeros(Float64, (n_timesteps+1))
    χ_res = zeros(Float64, (n_timesteps+1))
    for t in 1:n_timesteps+1
        stresses[:, :, t] = τ(Bvals[t], γ_e_vals[:, :, t])
        couples[:, :, t] = μ(Bvals[t], κ_e_vals[:, :, t])
        ps[t] = p(Bvals[t], γ_e_vals[:, :, t])
        qs[t] = q(Bvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        ymix_vals[t] = ymix(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Eep_res[:, :, :, :, t] = Eep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Fep_res[:, :, :, :, t] = Fep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Kep_res[:, :, :, :, t] = Kep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Mep_res[:, :, :, :, t] = Mep(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        Ires[t] = I_rotational(Bvals[t], φvals[t])
        F_res[t] = F(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        χ_res[t] = χ(Bvals[t], φvals[t])
        if t == 1
            total_strains[:, :, t] = γ_e_vals[:, :, t]
            total_curvatures[:, :, t] = κ_e_vals[:, :, t]
        else
            total_strains[:, :, t] = total_strains[:, :, t-1] + γdot_vals[:, :, t]
            total_curvatures[:, :, t] = total_curvatures[:, :, t-1] + κdot_vals[:, :, t]
        end
    end
    return stresses, couples, ps, qs, ymix_vals, Eep_res, Fep_res, Kep_res, Mep_res, Ires, total_strains, total_curvatures, F_res, χ_res
end
results = associated_values()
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
F_res = results[13]
χ_res = results[14]
plastic_strains = total_strains - γ_e_vals
plastic_curvatures = total_curvatures - κ_e_vals

# Now save them
save(save_filename, Dict("Bres"=>Bvals, "φres"=>φvals, "γeres"=>γ_e_vals,
"κeres"=>κ_e_vals, "γdotres"=>γdot_vals, "κdotres"=>κdot_vals, "τdotes"=>τdot_vals,
"μdotres"=>μdot_vals, "τres"=>stresses, "μres"=>couples, "pres"=>ps, "qres"=>qs,
"yres"=>ymix_vals, "Eepres"=>Eep_res, "Fepres"=>Fep_res, "Kepres"=>Kep_res,
"Mepres"=>Mep_res, "γtotres"=>total_strains, "κtotres"=>total_curvatures,
"Fres"=>F_res, "χres"=>χ_res, "γpres"=>plastic_strains, "κpres"=>plastic_curvatures))
=#
