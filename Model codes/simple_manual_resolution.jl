using Plots
using LaTeXStrings
using NLsolve
using PyCall
include("dilation_material_parameters.jl")
opt = pyimport("scipy.optimize")
np = pyimport("numpy")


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


# Heaviside step function
function Heaviside(x)::Float64
    if x < 0.0
        return 0.0
    else
        return 1.0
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
function ε_v_e(ε_e)::Float64
    ε_v = ε_e[1] + ε_e[5] + ε_e[9]
    return ε_v
end


# Stress function
function σ(B, ε_e)
    σ_val = (1 - θ_γ*B)*ε_v_e(ε_e)*C_matrix*ε_e
    return σ_val
end


# Mean stress function
function p(B, ε_e)::Float64
    σ_val = σ(B, ε_e)
    p_val = (1/3)*(σ_val[1] + σ_val[5] + σ_val[9])
    return p_val
end


# Deviatoric stress function
function s(B, ε_e)
    s_val = σ(B, ε_e)
    s_val[1] = s_val[1] - p(B, ε_e)
    s_val[5] = s_val[5] - p(B, ε_e)
    s_val[9] = s_val[9] - p(B, ε_e)
    return s_val
end


# Deviatoric stress invariant
function q(B, ε_e)::Float64
    s_val = s(B, ε_e)
    q_sum = 0
    for i in 1:9
        q_sum = q_sum + s_val[i]^2
    end
    q_val = sqrt((3/2)*q_sum)
    return q_val
end


# Breakage energy
function EB(ε_e)::Float64
    first_product = θ_γ*ε_v_e(ε_e)*C_matrix*ε_e
    EB_val = transpose(first_product)*ε_e
    return EB_val[1]
end


# Porosity energy
function Eφ(B, φ, ε_e)::Float64
    Eφ_val = -p(B, ε_e)/(1 - φ)
    return Eφ_val
end


# Minimum porosity
function φmin(B)::Float64
    φ_min = α_l*((1 - B)^l_index)*exp(-l_index*B)
    return φ_min
end


# Maximum porosity
function φmax(B)::Float64
    φ_max = α_u*((1 - B)^u_index)*exp(-u_index*B)
    return φ_max
end


# Relative porosity
function χ(B, φ)::Float64
    χ_val = (φmax(B) - φ)/(φmax(B) - φmin(B))
    return χ_val
end


# "F" function
function F(B, φ, ε_e)::Float64
    if EB(ε_e) < 0.0
        EB_use = Inf
    elseif EB(ε_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(ε_e)
    end
    F_val = sqrt(EB_use/Ec)*(1 - B) - ζ*χ(B, φ)
    return F_val
end


# Coupling angle function
function ω(B, φ, ε_e)::Float64
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, ε_e)))
    return ω_val
end


# Yield surface
function y(B, φ, ε_e)::Float64
    y_val = (F(B, φ, ε_e))^2 + (q(B, ε_e)/(M*p(B, ε_e)))^2 - 1
    return y_val
end


# Plastic flow rule for strain (deviatoric part)
function e_p_dot(B, φ, ε_e)
    e_p_dot_val = (Mac(y(B, φ, ε_e))/η)*(3/((M*p(B, ε_e))^2))*s(B, ε_e)
    return e_p_dot_val
end


function ε_p_dot(B, φ, ε_e)
    vol_part = -φ_p_dot(B, φ, ε_e)/(1 - φ)
    ε_p_dot_val = e_p_dot(B, φ, ε_e)
    ε_p_dot_val[1] = ε_p_dot_val[1] + vol_part
    ε_p_dot_val[5] = ε_p_dot_val[5] + vol_part
    ε_p_dot_val[9] = ε_p_dot_val[9] + vol_part
    return ε_p_dot_val
end


# Plastic flow rule for B
function B_dot(B, φ, ε_e)
    if EB(ε_e) < 0.0
        EB_use = Inf
    elseif EB(ε_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(ε_e)
    end
    B_dot_val = (Mac(y(B, φ, ε_e))/η)*Mac(F(B, φ, ε_e))*(2*((1 - B))*cos(ω(B, φ, ε_e))^2)/sqrt(EB_use*Ec)
    return B_dot_val
end


# Plastic flow rule for φ
function φ_p_dot(B, φ, ε_e)
    if EB(ε_e) < 0.0
        EB_use = Inf
    elseif EB(ε_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(ε_e)
    end
    φ_p_dot_val = (Mac(y(B, φ, ε_e))/η)*F(B, φ, ε_e)*(EB(ε_e)/Eφ(B, φ, ε_e))*(2*((1 - B))*sin(ω(B, φ, ε_e))^2)/sqrt(EB_use*Ec)
    return φ_p_dot_val
end


# Joint flow rules
function flow_rules(B, φ, ε_e)
    flow_set = append!([B_dot(B, φ, ε_e)], φ_p_dot(B, φ, ε_e), ε_p_dot(B, φ, ε_e))
    return flow_set
end


stress_control = falses(ndim, ndim)
#stress_control[1, 1] = true
stress_control[2, 2] = true
stress_control[3, 3] = true
# Re-arrange to vector
stress_control_vector = reshape(stress_control, (ndim^2))

# Load rate
ε_t_dot_applied = 0.0005#25
ε_t_dot = transpose([ε_t_dot_applied 0. 0. 0. 0. 0. 0. 0. 0.])
σ_dot = transpose([0. 0. 0. 0. 0. 0. 0. 0. 0.])
# Create dumy elastic and plastic loading rates
ε_e_dot = ε_t_dot
ε_p_dot_val = zeros(Float64, (ndim^2))
# Time and time-step
tmax = 75.0
h_step = 0.05 #0.05
n_timesteps_simple = Int(ceil(tmax/h_step))
ε_e = transpose([0.01 0. 0. 0. 0.01 0. 0. 0. 0.01])
B = 0.0
φ = 0.5
σ_value = ε_v_e(ε_e)*C_matrix*ε_e
println("y = ", y(B, φ, ε_e))
println("target strain = ", ε_t_dot_applied*tmax)


function implicit_state_step(state_guess, args)
    state_current = args[1]
    ext_state_dot = args[2]
    B_guess = state_guess[1]
    φ_guess = state_guess[2]
    ε_e_guess = state_guess[3:11]
    residual_vec = state_guess - state_current - h_step*(ext_state_dot - flow_rules(B_guess, φ_guess, ε_e_guess))
    residual_val = 0
    for i in 1:length(residual_vec)
        residual_val = residual_val + residual_vec[i]^2
    end
    residual = sqrt(residual_val)
    return residual
end


function stress_rate_function(ε_new_u, args)
    ε_new = args[1]
    ε_current = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    B_new = args[5]
    B_old = args[6]
    ε_new[stress_control_vector] = ε_new_u
    residual_full = ((σ(B_new, ε_new) - σ(B_old, ε_current))/h_step) - σ_dot
    residual_strains = residual_full[stress_control_vector]
    residual_squared = 0
    for i in 1:length(residual_strains)
        residual_squared = residual_squared + residual_strains[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function loading_protocol(σ, ε_e, ε_t_dot, σ_dot, stress_control_vector, B, φ)
    # Declare a holding value for the plastic and total strains
    ε_p_accumulated = zeros(Float64, (ndim^2))
    ε_t_accumulated = zeros(Float64, (ndim^2))
    # Declare holding vectors for the various quantities
    σ_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_e_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_e_v_vals = zeros(Float64, (n_timesteps_simple + 1))
    σ_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    y_vals = zeros(Float64, (n_timesteps_simple + 1))
    ε_e_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_p_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_t_dot_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_p_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    ε_t_acc_vals = zeros(Float64, (ndim^2, n_timesteps_simple + 1))
    p_vals = zeros(Float64, (n_timesteps_simple + 1))
    q_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_vals = zeros(Float64, (n_timesteps_simple + 1))
    B_dot_vals = zeros(Float64, (n_timesteps_simple + 1))
    φ_vals = zeros(Float64, (n_timesteps_simple + 1))
    χ_vals = zeros(Float64, (n_timesteps_simple + 1))
    F_vals = zeros(Float64, (n_timesteps_simple + 1))
    EB_vals = zeros(Float64, (n_timesteps_simple + 1))
    ω_vals = zeros(Float64, (n_timesteps_simple + 1))
    for time_step in 1:n_timesteps_simple + 1
        # Update the state guess by reverse Euler, after initial forward estimate
        #state_vec = append!([B], ε_e)
        #state_new = state_RK4_forward(state_vec, ε_t_dot)
        #B_new = state_new[1]
        #ε_e_new = state_new[2:10]
        B_new_initial = B + h_step*B_dot(B, φ, ε_e)
        φ_new_initial = φ + h_step*φ_p_dot(B, φ, ε_e)
        ε_e_new_initial = ε_e + h_step*ε_t_dot
        state_new_initial = append!([B_new_initial], [φ_new_initial], ε_e_new_initial)
        args_guess = [append!([B], [φ], ε_e), append!([0.0], [0.0], ε_t_dot)]
        # Create bounds vectors, giving 1.05x h_step size as the limit (seems to behave a bit funny with only 1.0x)
        """NEED AN IF STATEMENT TO DEAL WITH WHEN LEFT BOUND BECOMES BIGGER THAN RIGHT BOUND, WHICH CAN ARISE DURING E.G. UNDRAINED TRIAXIAL"""
        left_bound = [B, 0.0, -1*(ε_e[1] + 1.0*h_step*ε_t_dot[1]), -1*(ε_e[2] + 1.0*h_step*ε_t_dot[2]), -1*(ε_e[3] + 1.0*h_step*ε_t_dot[3]), -1*(ε_e[4] + 1.0*h_step*ε_t_dot[4]), -1*(ε_e[5] + 1.0*h_step*ε_t_dot[5]), -1*(ε_e[6] + 1.0*h_step*ε_t_dot[6]), -1*(ε_e[7] + 1.0*h_step*ε_t_dot[7]), -1*(ε_e[8] + 1.0*h_step*ε_t_dot[8]), -1*(ε_e[9] + 1.0*h_step*ε_t_dot[9])]#-np.inf, -np.inf, -np.inf, -np.inf, -np.inf, -np.inf, -np.inf, -np.inf, -np.inf]
        right_bound = [1.0, 1.0, ε_e[1] + 1.0*h_step*ε_t_dot[1], ε_e[2] + 1.0*h_step*ε_t_dot[2], ε_e[3] + 1.0*h_step*ε_t_dot[3], ε_e[4] + 1.0*h_step*ε_t_dot[4], ε_e[5] + 1.0*h_step*ε_t_dot[5], ε_e[6] + 1.0*h_step*ε_t_dot[6], ε_e[7] + 1.0*h_step*ε_t_dot[7], ε_e[8] + 1.0*h_step*ε_t_dot[8], ε_e[9] + 1.0*h_step*ε_t_dot[9]]#np.inf, np.inf, np.inf, np.inf, np.inf, np.inf, np.inf, np.inf, np.inf]
        if maximum(left_bound) > minimum(right_bound)
            println("B = ", B)
            println("φ = ", φ)
            println("ε_e + h*ε_t_dot = ", ε_e + h_step*ε_t_dot)
        end
        strain_solution = opt.minimize(implicit_state_step, state_new_initial, args=args_guess, method="Nelder-Mead", bounds=opt.Bounds(left_bound, right_bound), tol=1e-10)
        state_new = strain_solution["x"]
        println("success = ", strain_solution["success"])
        B_new = state_new[1]
        if B_new < B
            B_new = B
        end
        φ_new = state_new[2]
        ε_e_new = state_new[3:11]
        B_dot_val = (B_new - B)/h_step
        if B_dot_val < 0.0
            B_dot_val = 0.0
        end
        ε_e_dot = (ε_e_new - ε_e)/h_step

        # Declare the residuals
        if sum(stress_control_vector) >= 1
            ε_e_guess = ε_e_new[stress_control_vector]
            args_vec = [ε_e_new, ε_e, σ_dot, stress_control_vector, B_new, B]
            solution = opt.minimize(stress_rate_function, ε_e_guess, args=args_vec, method="Nelder-Mead")
            ε_e_nl = solution["x"]
            ε_e_dot[stress_control_vector] = (ε_e_nl - ε_e[stress_control_vector])/h_step
            ε_e[stress_control_vector] = ε_e_nl
            ε_e[.!stress_control_vector] = ε_e_new[.!stress_control_vector]
            ε_p_dot_val = ε_p_dot(B, φ, ε_e)
            φ_p_dot_val = φ_p_dot(B, φ, ε_e)
            ε_t_dot[stress_control_vector] = ε_e_dot[stress_control_vector] + ε_p_dot_val[stress_control_vector]
            ε_p_accumulated = ε_p_accumulated + h_step*ε_p_dot_val
            ε_t_accumulated = ε_t_accumulated + h_step*ε_p_dot_val
            B = B_new
            φ = φ_new
        else
            ε_e = ε_e_new
            ε_p_dot_val = ε_p_dot(B, φ, ε_e)
            φ_p_dot_val = φ_p_dot(B, φ, ε_e)
            ε_p_accumulated = ε_p_accumulated + h_step*ε_p_dot_val
            ε_t_accumulated = ε_t_accumulated + h_step*ε_t_dot
            B = B_new
            φ = φ_new
        end
        σ_instant = ε_v_e(ε_e)*C_matrix*ε_e
        σ_dot_instant = ε_v_e(ε_e)*C_matrix*ε_e_dot

        # Save them
        σ_vals[:, time_step] = σ(B, ε_e)
        ε_e_vals[:, time_step] = ε_e
        ε_e_v_vals[time_step] = ε_v_e(ε_e)
        σ_dot_vals[:, time_step] = σ_dot_instant
        y_vals[time_step] = y(B, φ, ε_e)
        ε_e_dot_vals[:, time_step] = ε_e_dot
        ε_p_dot_vals[:, time_step] = ε_p_dot_val
        ε_t_dot_vals[:, time_step] = ε_t_dot
        ε_p_acc_vals[:, time_step] = ε_p_accumulated
        ε_t_acc_vals[:, time_step] = ε_t_accumulated
        p_vals[time_step] = p(B, ε_e)
        q_vals[time_step] = q(B, ε_e)
        B_vals[time_step] = B
        B_dot_vals[time_step] = B_dot_val
        φ_vals[time_step] = φ
        χ_vals[time_step] = χ(B, φ)
        F_vals[time_step] = F(B, φ, ε_e)
        EB_vals[time_step] = EB(ε_e)
        ω_vals[time_step] = ω(B, φ, ε_e)

        # Print a tracking stress
        println("σ[1, 1] = ", σ_instant[1])
    end
    return σ_vals, ε_e_vals, ε_e_v_vals, σ_dot_vals, y_vals, ε_e_dot_vals, ε_p_dot_vals, ε_t_dot_vals, ε_p_acc_vals, ε_t_acc_vals, p_vals, q_vals, B_vals, B_dot_vals, φ_vals, χ_vals, F_vals, EB_vals, ω_vals
end


results = loading_protocol(σ, ε_e, ε_t_dot, σ_dot, stress_control_vector, B, φ)
stresses = results[1]
strains_e = results[2]
vol_strains_e = results[3]
stress_dots = results[4]
y_vals = results[5]
ε_e_dots = results[6]
ε_p_dots = results[7]
ε_t_dots = results[8]
ε_p_acc = results[9]
ε_t_acc = results[10]
p_vals = results[11]
q_vals = results[12]
B_vals = results[13]
B_dot_vals = results[14]
φ_vals = results[15]
χ_vals = results[16]
F_vals = results[17]
EB_vals = results[18]
ω_vals = results[19]
time_vec = 1:n_timesteps_simple + 1

# Now plot them
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(time_vec,  [stresses[1, :], stresses[5, :], stresses[9, :]], label="", xlabel=L"$t$", ylabel=L"$\sigma$")
p2 = plot(time_vec, p_vals, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, q_vals, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(p_vals, q_vals, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, B_vals, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, y_vals, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, φ_vals, xlabel=L"$t$", ylabel=L"$\phi$",label="")
p8 = plot(time_vec, χ_vals, xlabel=L"$t$", ylabel=L"$\chi$", label="")
p9 = plot(time_vec, EB_vals, xlabel=L"$t$", ylabel=L"$E_{B}$",label="")
p10 = plot(time_vec, B_dot_vals, xlabel=L"$t$", ylabel=L"$\omega$", label="")
#p11 = plot(time_vec, [strains_e[1, :], strains_e[2, :], strains_e[3, :], strains_e[4, :], strains_e[5, :], strains_e[6, :], strains_e[7, :], strains_e[8, :], strains_e[9, :]], xlabel=L"$t$", ylabel=L"$\varepsilon_{e}$")
#p12 = plot(time_vec, [stress_dots[1, :], [stress_dots[2, :], [stress_dots[3, :], [stress_dots[4, :], [stress_dots[5, :], [stress_dots[6, :], [stress_dots[7, :], [stress_dots[8, :], [stress_dots[9, :]], xlabel=L"$t$", ylabel=L"$\dot{\sigma}$")

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, layout = (5, 2))
