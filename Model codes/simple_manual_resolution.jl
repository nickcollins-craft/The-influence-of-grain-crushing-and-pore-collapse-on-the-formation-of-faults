using Plots
using LaTeXStrings
using NLsolve
include("dilation_material_parameters.jl")


# Kronecker delta function
function KroneckerDelta(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Volumetric strain function
function ε_v_e(ε)::Float64
    ε_v = ε[1] + ε[5] + ε[9]
    return ε_v
end


# Write the unmodified stiffness tensor
Celastic_linear_part = zeros(Float64, (ndim, ndim, ndim, ndim))
for l in 1:ndim
    for k in 1:ndim
        for j in 1:ndim
            for i in 1:ndim
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G_bar + Gc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G_bar - Gc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end
# Re-arrange to a matrix form
C_matrix = reshape(Celastic_linear_part, (ndim^2, ndim^2))


σ = zeros(Float64, (ndim^2))
stress_control = falses(ndim, ndim)
#stress_control[1, 1] = true
stress_control[2, 2] = true
stress_control[3, 3] = true
# Re-arrange to vector
stress_control_vector = reshape(stress_control, (ndim^2))

# Load rate
ε_dot_applied = 0.01
ε_dot = transpose([ε_dot_applied 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
# Time and time-step
tmax = 5
h_step = 0.01
n_timesteps_simple = Int(ceil(tmax/h_step))
ε = transpose([0.05 0. 0. 0. 0.05 0. 0. 0. 0.05])
σ = ε_v_e(ε)*C_matrix*ε


function implicit_step_function!(residual, ε_new, ε_new_u, ε_current, ε_dot, σ_dot, stress_control_vector)
    ε_new[stress_control_vector] = ε_new_u
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*inv(C_matrix[stress_control_vector, stress_control_vector])*(σ_dot[stress_control_vector] - ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]*ε_dot[.!stress_control_vector])
    σ_dot_h_calc = ε_v_e(ε_new)*C_matrix*ε_dot*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step #ε_new - ε_current - h_step*ε_dot
    residual = residual_full[stress_control_vector]
    return residual
end


function loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector)
    #t = 0.0
    σ_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    σ_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    for time_step in 1:n_timesteps_simple + 1
        # Get the stiffness submatrices
        #Euk = ε_v_e(ε)*C_matrix[.!stress_control_vector, .!stress_control_vector]
        #Euu = ε_v_e(ε)*C_matrix[.!stress_control_vector, stress_control_vector]
        Ekk = ε_v_e(ε)*C_matrix[stress_control_vector, .!stress_control_vector]
        Eku = ε_v_e(ε)*C_matrix[stress_control_vector, stress_control_vector]

        println("Ekk = ", Ekk)
        println("Eku = ", Eku)
        readline()

        # Calculate the unknown strain rates (forward)
        ε_dot_u = inv(Eku)*(σ_dot[stress_control_vector] - Ekk*ε_dot[.!stress_control_vector])

        # Replace them
        ε_dot[stress_control_vector] = ε_dot_u

        # Update the strains guess (forward)
        ε_new = ε + h_step*ε_dot

        # Declare the residuals
        if sum(stress_control_vector) >= 1
            residual = ones(Float64, (sum(stress_control_vector)))
            ε_guess = rand(Float64, (sum(stress_control_vector)))#ε_new[stress_control_vector]
            nlsolution = nlsolve(ε_new_u_sol -> implicit_step_function!(residual, ε_new, ε_new_u_sol, ε, ε_dot, σ_dot, stress_control_vector), ε_guess, ftol=1e-14)
            ε_nl = nlsolution.zero
            #print(nlsolution)
            ε_dot[stress_control_vector] = (ε_nl - ε[stress_control_vector])/h_step
            ε[stress_control_vector] = ε_nl
            ε[.!stress_control_vector] = ε_new[.!stress_control_vector]
        else
            ε = ε_new
        end
        σ = ε_v_e(ε)*C_matrix*ε
        σ_dot = ε_v_e(ε)*C_matrix*ε_dot

        # Save them
        σ_vals[:, time_step] = σ
        ε_vals[:, time_step] = ε
        ε_v_vals[time_step] = ε_v_e(ε)
        σ_dot_vals[:, time_step] = σ_dot
    end
    return σ_vals, ε_vals, ε_v_vals, σ_dot_vals
end


results = loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector)
stresses = results[1]
strains = results[2]
vol_strains = results[3]
stress_dots = results[4]
time_vec = 1:n_timesteps_simple + 1

# Now plot them
gr()
default(size=(850, 500), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [stresses[1, :], stresses[5, :], stresses[9, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$")
p2 = plot(time_vec, stresses[2, :], xlabel=L"$t$", ylabel=L"$\sigma_{21}$")
p3 = plot(strains[1, :], stresses[1, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\sigma_{21}$")
p4 = plot(strains[1, :], stresses[2, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\sigma_{21}$")
p5 = plot(time_vec, stress_dots[1, :], xlabel=L"$t$", ylabel=L"$\dot{\sigma}_{11}$")
p6 = plot(strains[1, :], stress_dots[2, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\dot{\sigma}_{21}$")

plot(p1, p2, p3, p4, p5, p6, layout = (3, 2))
