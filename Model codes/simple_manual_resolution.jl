using Plots
using LaTeXStrings
using NLsolve
using PyCall
include("dilation_material_parameters.jl")
opt = pyimport("scipy.optimize")


# Kronecker delta function
function KroneckerDelta(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Macaulay bracket function
function Mac(x)
    if x < 0
        return 0.0
    else
        return x
    end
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


# Volumetric strain function
function ε_v_e(ε)::Float64
    ε_v = ε[1] + ε[5] + ε[9]
    return ε_v
end


# Stress function
function σ(ε)#::Array{Float64, 1}
    σ_val = ε_v_e(ε)*C_matrix*ε
    return σ_val
end


# Mean stress function
function p(ε)::Float64
    σ_val = σ(ε)
    p_val = (1/3)*(σ_val[1] + σ_val[5] + σ_val[9])
    return p_val
end


# Deviatoric stress function
function s(ε)#::Array{Float64, 1}
    s_val = σ(ε)
    s_val[1] = s_val[1] - p(ε)
    s_val[5] = s_val[5] - p(ε)
    s_val[9] = s_val[9] - p(ε)
    return s_val
end


# Deviatoric stress invariant
function q(ε)::Float64
    s_val = s(ε)
    q_sum = 0
    for i in 1:9
        q_sum = q_sum + s_val[i]^2
    end
    q_val = sqrt((3/2)*q_sum)
    return q_val
end


# Mohr-Coulomb yield surface
function y(ε)::Float64
    y_val = (q(ε)/(M*p(ε)))^2 - 1
    return y_val
end


# Plastic flow rule
function dyΦdσ(ε)
    ε_p_dot = (Mac(y(ε))/η)*(3/((M*p(ε))^2))*s(ε)
    return ε_p_dot
end


#σ = zeros(Float64, (ndim^2))
stress_control = falses(ndim, ndim)
#stress_control[1, 1] = true
stress_control[2, 2] = true
stress_control[3, 3] = true
# Re-arrange to vector
stress_control_vector = reshape(stress_control, (ndim^2))

# Load rate
ε_dot_applied = 0.005
ε_dot = transpose([ε_dot_applied 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
# Time and time-step
tmax = 75.0
h_step = 0.05
n_timesteps_simple = Int(ceil(tmax/h_step))
ε = transpose([0.05 0. 0. 0. 0.05 0. 0. 0. 0.05])
σ_value = ε_v_e(ε)*C_matrix*ε


function implicit_step_function!(residual, ε_new, ε_new_u, ε_current, ε_dot, σ_dot, stress_control_vector)
    ε_new[stress_control_vector] = ε_new_u
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*inv(C_matrix[stress_control_vector, stress_control_vector])*(σ_dot[stress_control_vector] - ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]*ε_dot[.!stress_control_vector])
    σ_dot_h_calc = ε_v_e(ε_new)*C_matrix*ε_dot*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual = residual_full[stress_control_vector]
    return residual
end


function implicit_step_python_version(ε_new_u, args)
    ε_new = args[1]
    ε_current = args[2]
    ε_dot = args[3]
    σ_dot = args[4]
    stress_control_vector = args[5]
    ε_new[stress_control_vector] = ε_new_u
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*inv(C_matrix[stress_control_vector, stress_control_vector])*(σ_dot[stress_control_vector] - ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]*ε_dot[.!stress_control_vector])
    σ_dot_h_calc = ε_v_e(ε_new)*C_matrix*ε_dot*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual = residual_full[stress_control_vector]
    return residual
end


function implicit_plastic_step(ε_new_u, args)
    ε_new = args[1]
    ε_current = args[2]
    ε_dot = args[3]
    σ_dot = args[4]
    stress_control_vector = args[5]
    ε_new[stress_control_vector] = ε_new_u
    #Eku = ε_v_e(ε_new)*C_matrix[stress_control_vector, stress_control_vector]
    #Eku_inv = inv(Eku)
    #Ekk = ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]
    Ep = ε_v_e(ε_new)*C_matrix*dyΦdσ(ε_new)
    Epk = Ep[stress_control_vector]
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*inv(C_matrix[stress_control_vector, stress_control_vector])*(σ_dot[stress_control_vector] + Epk - ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]*ε_dot[.!stress_control_vector])
    σ_dot_h_calc = h_step*(ε_v_e(ε_new)*C_matrix*ε_dot - ε_v_e(ε_new)*C_matrix*dyΦdσ(ε_new))
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual = residual_full[stress_control_vector]
    return residual
end


function scalar_residual_function(ε_new_u, args)
    ε_new = args[1]
    ε_current = args[2]
    ε_dot = args[3]
    σ_dot = args[4]
    stress_control_vector = args[5]
    ε_new[stress_control_vector] = ε_new_u
    #Eku = ε_v_e(ε_new)*C_matrix[stress_control_vector, stress_control_vector]
    #Eku_inv = inv(Eku)
    #Ekk = ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]
    Ep = ε_v_e(ε_new)*C_matrix*dyΦdσ(ε_new)
    Epk = Ep[stress_control_vector]
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*inv(C_matrix[stress_control_vector, stress_control_vector])*(σ_dot[stress_control_vector] + Epk - ε_v_e(ε_new)*C_matrix[stress_control_vector, .!stress_control_vector]*ε_dot[.!stress_control_vector])
    σ_dot_h_calc = h_step*(ε_v_e(ε_new)*C_matrix*ε_dot - ε_v_e(ε_new)*C_matrix*dyΦdσ(ε_new))
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual_vec = residual_full[stress_control_vector]
    residual_squared = 0
    for i in 1:length(residual_vec)
        residual_squared = residual_squared + residual_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function strain_only_function(ε_new_u, args)
    ε_new = args[1]
    ε_current = args[2]
    ε_dot = args[3]
    σ_dot = args[4]
    stress_control_vector = args[5]
    ε_new[stress_control_vector] = ε_new_u
    residual_full = ((σ(ε_new) - σ(ε_current))/h_step) - σ_dot
    residual_strains = residual_full[stress_control_vector]
    residual_squared = 0
    for i in 1:length(residual_strains)
        residual_squared = residual_squared + residual_strains[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector)
    σ_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    σ_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    y_vals = zeros(Float64, (n_timesteps_simple + 1))
    for time_step in 1:n_timesteps_simple + 1
        # Get the stiffness submatrices
        Ekk = ε_v_e(ε)*C_matrix[stress_control_vector, .!stress_control_vector]
        Eku = ε_v_e(ε)*C_matrix[stress_control_vector, stress_control_vector]
        # Get the plastic part
        Ep = ε_v_e(ε)*C_matrix*dyΦdσ(ε)

        # Calculate the unknown strain rates (forward)
        #ε_dot_u = inv(Eku)*(σ_dot[stress_control_vector] + Ep[stress_control_vector] - Ekk*ε_dot[.!stress_control_vector])

        # Replace them
        #ε_dot[stress_control_vector] = ε_dot_u

        # Update the strains guess (forward)
        ε_new = ε + h_step*ε_dot

        # Declare the residuals
        if sum(stress_control_vector) >= 1
            #residual = ones(Float64, (sum(stress_control_vector)))
            #ε_guess = rand(Float64, (sum(stress_control_vector)))#ε_new[stress_control_vector]
            #nlsolution = nlsolve(ε_new_u_sol -> implicit_step_function!(residual, ε_new, ε_new_u_sol, ε, ε_dot, σ_dot, stress_control_vector), ε_guess, ftol=1e-14)
            #ε_nl = nlsolution.zero
            ε_guess = ε_new[stress_control_vector]
            args_vec = [ε_new, ε, ε_dot, σ_dot, stress_control_vector]
            #solution = opt.root(implicit_plastic_step, ε_guess, args=args_vec, method="df-sane", tol=1e-12)#, options={"M"=15})#, options="ftol: 1e-10")
            solution = opt.minimize(strain_only_function, ε_guess, args=args_vec, method="Nelder-Mead")#, tol=1e-16)
            #print(solution)
            #print(solution["x"])
            ε_nl = solution["x"]
            #print(nlsolution)
            ε_dot[stress_control_vector] = (ε_nl - ε[stress_control_vector])/h_step
            ε[stress_control_vector] = ε_nl
            ε[.!stress_control_vector] = ε_new[.!stress_control_vector]
        else
            ε = ε_new
        end
        σ_instant = ε_v_e(ε)*C_matrix*ε
        σ_dot_instant = ε_v_e(ε)*C_matrix*ε_dot# - ε_v_e(ε)*C_matrix*dyΦdσ(ε)

        # Save them
        σ_vals[:, time_step] = σ(ε)
        ε_vals[:, time_step] = ε
        ε_v_vals[time_step] = ε_v_e(ε)
        σ_dot_vals[:, time_step] = σ_dot_instant
        y_vals[time_step] = y(ε)
        println("σ[2, 2] = ", σ_instant[5])
    end
    return σ_vals, ε_vals, ε_v_vals, σ_dot_vals, y_vals
end


results = loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector)
stresses = results[1]
strains = results[2]
vol_strains = results[3]
stress_dots = results[4]
y_vals = results[5]
time_vec = 1:n_timesteps_simple + 1
p_vals = zeros(Float64, n_timesteps_simple + 1)
q_vals = zeros(Float64, n_timesteps_simple + 1)
for i in time_vec
    p_vals[i] = p(strains[:, i])
    q_vals[i] = q(strains[:, i])
end

# Now plot them
gr()
default(size=(850, 500), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [stresses[1, :], stresses[5, :], stresses[9, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$", ylims=(0, 600))
p2 = plot(time_vec, p_vals, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, q_vals, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(p_vals, q_vals, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, stress_dots[1, :], xlabel=L"$t$", ylabel=L"$\dot{\sigma}_{11}$")
p6 = plot(time_vec,y_vals, xlabel=L"$t$", ylabel=L"$y$", label="")

plot(p1, p2, p3, p4, p5, p6, layout = (3, 2))
