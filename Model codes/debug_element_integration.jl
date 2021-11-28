#= This is a code to integrate the Cosserat Breakage Mechanics model under
arbitrary boundary conditions i.e. with stress, strain or mixed controls=#

using FileIO
using DifferentialEquations
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")
include("debug_model_codes.jl")

p_crit_zero = p_crit(0.0, φ_nought)

#= Work out the initial confining elastic strain taking into account the
possibility of non-zero breakage. EQUATIONS ONLY VALID FOR INITIAL STRAIN IN 11
DIRECTION ONLY =#
if linear
    elastic_strain_initial = p_frac*p_crit_zero/(K*(1 - θ_γ*B_nought))
else
    # Just trying by using the elastic value first
    elastic_strain_initial = p_frac*γ11crit(B_nought, φ_nought)#((p_frac*p_crit_zero*sqrt(ε_v_e_ref))/((1 - θ_γ*B_nought)*K))^(2/3)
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
γtotdot = [0. strain_rate 0.; strain_rate 0. 0.; 0. 0. 0.]
κtotdot = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
# Stress and couple *rates*
stressdot = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
coupledot = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]

# Initial conditions
γ_e = [elastic_strain_initial/3 0 0; 0 elastic_strain_initial/3 0; 0 0 elastic_strain_initial/3]
κ_e = [0. 0. 0.; 0. 0. 0.; 0. 0. 0.]
B = B_nought
φ = φ_nought

# Value of γ_e to use in debugging (as about 0.01 strain)
γ_e =  [0.00576421 0.00495 0.0; 0.00495 0.00682322 0.0; 0.0 0.0 0.00682322]


# Generalised strain vector
generalised_strain_rate = vcat(reshape(γtotdot, (ndim^2)), reshape(κtotdot, (ndim^2)))
# Generalised stress vector
generalised_stress_rate = vcat(reshape(stressdot, (ndim^2)), reshape(coupledot, (ndim^2)))

# Create the vector listing the points where we need to save the results
save_times = [i*t_max/n_timesteps for i in 0:n_timesteps]

# Create the incremental_stiffness tensor
incremental_stiffness = incremental_stiffness_function(B, φ, γ_e, κ_e)

# Tell the algorithm how long to integrate for
time_span = (convert(Float64, 0), convert(Float64, t_max))
#= Make the initial vector of state variables (interpreting strain and stress
rates as state variables so that we have their value over time)=#
u0 = vcat(B, φ, reshape(γ_e, (ndim^2)), reshape(κ_e, (ndim^2)), generalised_strain_rate, generalised_stress_rate)
# Create the problem
prob = ODEProblem(evolution_laws_alt!, u0, time_span, control)
#= Specify the algorithm and tell it not to use autodiff, which throws a
type error for all the implicit methods=#
alg = Rodas5(autodiff=false)
# Solve that bad boy, giving a dtmax so that it doesn't overshoot and run into problems
sol = solve(prob, alg, saveat=save_times, dtmax=dt_max, abstol=1e-10, reltol=1e-10)
# Get the state variables out and reshape them to their proper tensor form
Bvals = sol[1, :]
φvals = sol[2, :]
γ_e_vals = reshape(sol[3:11, :], (ndim, ndim, n_timesteps + 1))
κ_e_vals = reshape(sol[12:20, :], (ndim, ndim, n_timesteps + 1))
γdot_vals = reshape(sol[21:29, :], (ndim, ndim, n_timesteps + 1))
κdot_vals = reshape(sol[30:38, :], (ndim, ndim, n_timesteps + 1))
τdot_vals = reshape(sol[39:47, :], (ndim, ndim, n_timesteps + 1))
μdot_vals = reshape(sol[48:56, :], (ndim, ndim, n_timesteps + 1))

# Calculate the resultant stresses etc
function associated_values()
    stresses = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    couples = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    ps = zeros(Float64, (n_timesteps + 1))
    qs = zeros(Float64, (n_timesteps + 1))
    ymix_vals = zeros(Float64, (n_timesteps + 1))
    total_strains = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    total_curvatures = zeros(Float64, (ndim, ndim, n_timesteps + 1))
    F_res = zeros(Float64, (n_timesteps + 1))
    χ_res = zeros(Float64, (n_timesteps + 1))
    residual_res = zeros(Float64, (sum(control), n_timesteps + 1))
    ε_v = zeros(Float64, (n_timesteps + 1))
    γ_s = zeros(Float64, (n_timesteps + 1))
    for t in 1:n_timesteps + 1
        stresses[:, :, t] = τ(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        couples[:, :, t] = μ(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        ps[t] = p(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        qs[t] = q(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        ymix_vals[t] = ymix(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        F_res[t] = F(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
        χ_res[t] = χ(Bvals[t], φvals[t])
        if t == 1
            total_strains[:, :, t] = γ_e_vals[:, :, t]
            total_curvatures[:, :, t] = κ_e_vals[:, :, t]
        else
            total_strains[:, :, t] = total_strains[:, :, t - 1] + γdot_vals[:, :, t]
            total_curvatures[:, :, t] = total_curvatures[:, :, t - 1] + κdot_vals[:, :, t]
        end
        residual_res[:, t] = stress_rate_not_in_place(Bvals[t], φvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t], γdot_vals[:, :, t], κdot_vals[:, :, t], generalised_stress_rate, control)
        ε_v[t] = ε_v_e(γ_e_vals[:, :, t])
        γ_s[t] = γ_inv(Bvals[t], γ_e_vals[:, :, t], κ_e_vals[:, :, t])
    end
    return stresses, couples, ps, qs, ymix_vals, total_strains, total_curvatures, F_res, χ_res, residual_res, ε_v, γ_s
end
results = associated_values()
stresses = results[1]
couples = results[2]
ps = results[3]
qs = results[4]
ymix_vals = results[5]
total_strains = results[6]
total_curvatures = results[7]
F_res = results[8]
χ_res = results[9]
plastic_strains = total_strains - γ_e_vals
plastic_curvatures = total_curvatures - κ_e_vals
residual_res = results[10]
ε_v = results[11]
γ_s = results[12]

# Now plot them
gr()
default(size=(850, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(total_strains[2, 1, :],  Bvals, label="", xlabel=L"$\gamma_{21}$", ylabel=L"$B$", annotations=(0.01, 0.92, L"(a)"))
p2 = plot(total_strains[2, 1, :], [stresses[1, 1, :], stresses[2, 1, :]], xlabel=L"$\gamma_{21}$", ylabel=L"$\tau \quad (MPa)$", label=[L"$\tau_{11}$" L"$\tau_{21}$"], annotations=(0.01, 275, L"(b)"))
#p3 = plot(total_strains[2, 1, :], ymix_vals, label=L"$y_{mix}$", xlabel=L"$\gamma_{21}$", ylabel=L"$y_{mix}$", annotations=(0.01, 0.55, L"(c)"))
#p4 = plot(total_strains[2, 1, :], χ_res, label="", xlabel=L"$\gamma_{21}$",  ylabel=L"$\chi$",annotations=(0.01, 0.92, L"(d)"))
p3 = plot(total_strains[2, 1, :], residual_res[1, :], label=L"residual", xlabel=L"$\gamma_{21}$", ylabel=L"$y_{mix}$", annotations=(0.01, 0.55, L"(c)"))
p4 = plot(total_strains[2, 1, :], [K_bar*ε_v, 3*G_bar*γ_s], label="", xlabel=L"$\gamma_{21}$",  ylabel=L"$\chi$",annotations=(0.01, 0.92, L"(d)"))
p5 = plot(total_strains[2, 1, :], qs, label="", xlabel=L"$\gamma_{21}$", ylabel=L"q \quad(MPa)", annotations=(0.01, 255, L"(e)"))
p6 = plot(ps, qs, xlabel=L"p \quad (MPa)", label="", ylabel=L"q \quad (MPa)", annotations=(80, 240, L"(f)"))

plot(p1, p2, p3, p4, p5, p6, layout = (3, 2))
