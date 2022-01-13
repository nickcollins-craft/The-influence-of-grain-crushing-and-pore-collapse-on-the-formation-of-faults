# coding=utf-8
import numpy as np
import scipy.optimize as opt# import root
import math

# Set the dimensionality
ndim = 3

# Set the material values
K_bar = 13833.0#121596.0#300000.0
G_bar = 7588.0#150000.0#187500.0#21250.0
h1 = 6/5.
h2 = 3/10.
Gc_bar = 3*G_bar/(2*(h1 - h2))

# Kronecker delta function
def KroneckerDelta(i, j):
    if i == j:
        kron = 1
    else:
        kron = 0
    return kron


# Volumetric strain function
def ε_v_e(ε):
    ε_v = ε[0] + ε[4] + ε[8]
    return ε_v


# Write the unmodified stiffness tensor
Celastic_linear_part = np.zeros((ndim, ndim, ndim, ndim))
for l in range(ndim):
    for k in range(ndim):
        for j in range(ndim):
            for i in range(ndim):
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G_bar + Gc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G_bar - Gc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
# Re-arrange to a matrix form
C_matrix = np.reshape(Celastic_linear_part, (ndim**2, ndim**2))


σ = np.zeros((ndim^2, 1))
stress_control = np.zeros((ndim, ndim), dtype=bool)
#stress_control[0, 0] = True
stress_control[1, 1] = True
stress_control[2, 2] = True
# Re-arrange to vector
stress_control_vector = np.reshape(stress_control, (ndim**2))

# Load rate
ε_dot_applied = 0.001
ε_dot = np.array([ε_dot_applied, 0., 0., 0., 0., 0., 0., 0., 0.])
σ_dot = np.array([0., 0., 0., 0., 0., 0., 0., 0., 0.])
# Time and time-step
tmax = 0.5
h_step = 0.01
n_timesteps_simple = math.ceil(tmax/h_step)
ε = np.array([0.05, 0., 0., 0., 0.05, 0., 0., 0., 0.05])
σ = ε_v_e(ε)*np.matmul(C_matrix, ε)


def implicit_step_function(ε_new_u, args):
    ε_new = args[0]
    ε_current = args[1]
    ε_dot = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    ε_new[stress_control_vector] = ε_new_u
    Eku_inv = np.linalg.inv(np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(stress_control_vector))], (sum(stress_control_vector), sum(stress_control_vector))))
    Ekk = np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(np.invert(stress_control_vector)))], (sum(stress_control_vector), sum(np.invert(stress_control_vector))))
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*np.matmul(Eku_inv, (σ_dot[stress_control_vector] - ε_v_e(ε_new)*np.matmul(Ekk, ε_dot[np.invert(stress_control_vector)])))
    σ_dot_h_calc = ε_v_e(ε_new)*np.matmul(C_matrix, ε_dot)*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step #ε_new - ε_current - h_step*ε_dot
    residual = residual_full[stress_control_vector]
    return residual


def implicit_midpoint_function(ε_new_u, args):
    ε_new = args[0]
    ε_current = args[1]
    ε_dot = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    ε_new[stress_control_vector] = ε_new_u
    Eku_inv = np.linalg.inv(np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(stress_control_vector))], (sum(stress_control_vector), sum(stress_control_vector))))
    Ekk = np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(np.invert(stress_control_vector)))], (sum(stress_control_vector), sum(np.invert(stress_control_vector))))
    ε_eff = 0.5*(ε_new + ε_current)
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_eff))*np.matmul(Eku_inv, (σ_dot[stress_control_vector] - ε_v_e(ε_eff)*np.matmul(Ekk, ε_dot[np.invert(stress_control_vector)])))
    σ_dot_h_calc = ε_v_e(ε_eff)*np.matmul(C_matrix, ε_dot)*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual = residual_full[stress_control_vector]
    return residual


def scalar_residual_function(ε_new_u, args):
    ε_new = args[0]
    ε_current = args[1]
    ε_dot = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    ε_new[stress_control_vector] = ε_new_u
    Eku_inv = np.linalg.inv(np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(stress_control_vector))], (sum(stress_control_vector), sum(stress_control_vector))))
    Ekk = np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(np.invert(stress_control_vector)))], (sum(stress_control_vector), sum(np.invert(stress_control_vector))))
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*np.matmul(Eku_inv, (σ_dot[stress_control_vector] - ε_v_e(ε_new)*np.matmul(Ekk, ε_dot[np.invert(stress_control_vector)])))
    σ_dot_h_calc = ε_v_e(ε_new)*np.matmul(C_matrix, ε_dot)*h_step
    residual_full = σ_dot_h_calc - σ_dot*h_step
    residual_stresses = residual_full[stress_control_vector]
    residual = 1e5*np.sqrt(np.matmul(residual_stresses, np.transpose(residual_stresses)))
    return residual


def strain_only_function(ε_new_u, args):
    ε_new = args[0]
    ε_current = args[1]
    ε_dot = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    ε_new[stress_control_vector] = ε_new_u
    Eku_inv = np.linalg.inv(np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(stress_control_vector))], (sum(stress_control_vector), sum(stress_control_vector))))
    Ekk = np.reshape(C_matrix[np.outer(stress_control_vector, np.transpose(np.invert(stress_control_vector)))], (sum(stress_control_vector), sum(np.invert(stress_control_vector))))
    ε_dot[stress_control_vector] = 1/(ε_v_e(ε_new))*np.matmul(Eku_inv, (σ_dot[stress_control_vector] - ε_v_e(ε_new)*np.matmul(Ekk, ε_dot[np.invert(stress_control_vector)])))
    residual_full = ε_new - ε_current - h_step*ε_dot
    residual_strains = residual_full[stress_control_vector]
    residual = np.sqrt(np.matmul(residual_strains, np.transpose(residual_strains)))
    return residual


def loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector):
    σ_vals = np.zeros((ndim**2, n_timesteps_simple + 1))
    ε_vals = np.zeros((ndim**2, n_timesteps_simple + 1))
    ε_v_vals = np.zeros((n_timesteps_simple + 1))
    σ_dot_vals = np.zeros((ndim**2, n_timesteps_simple + 1))
    Ekk_mask = np.outer(stress_control_vector, np.transpose(np.invert(stress_control_vector)))
    Eku_mask = np.outer(stress_control_vector, np.transpose(stress_control_vector))
    for time_step in range(n_timesteps_simple + 1):
        # Get the stiffness submatrices
        Ekk = ε_v_e(ε)*np.reshape(C_matrix[Ekk_mask], (sum(stress_control_vector), sum(np.invert(stress_control_vector))))
        Eku = ε_v_e(ε)*np.reshape(C_matrix[Eku_mask], (sum(stress_control_vector), sum(stress_control_vector)))

        # Calculate the unknown strain rates (forward)
        #ε_dot_u = np.matmul(np.linalg.inv(Eku), (σ_dot[stress_control_vector] - np.matmul(Ekk, ε_dot[np.invert(stress_control_vector)])))

        # Replace them
        #ε_dot[stress_control_vector] = ε_dot_u

        # Update the strains guess (forward)
        ε_new = ε + h_step*ε_dot

        # Declare the residuals
        if sum(stress_control_vector) >= 1:
            residual = np.ones((sum(stress_control_vector)))
            ε_guess = ε_new[stress_control_vector]
            args_vec = [ε_new, ε, ε_dot, σ_dot, stress_control_vector]
            #solution = opt.root(strain_only_function, ε_guess, args=args_vec, method='df-sane', options={'ftol': 1e-10, 'M': 10000, 'maxfev': 1000, 'disp': True})
            solution = opt.minimize(strain_only_function, ε_guess, args=args_vec, method='Nelder-Mead', tol=1e-16, options={'xatol': 0.0000001, 'fatol': 0.0000001})
            ε_nl = solution.x
            successful = solution.success
            message = solution.message
            print("success = ", successful)
            print(message)
            print("resdidual = ", scalar_residual_function(ε_guess, args_vec))
            #print(nlsolution)
            ε_dot[stress_control_vector] = (ε_nl - ε[stress_control_vector])/h_step
            #ε[stress_control_vector] = ε_nl
            #ε_dot_old = ε_dot[stress_control_vector]
            #ε_dot[stress_control_vector] = (2/h_step)*(ε_nl - ε[stress_control_vector] - (h_step/2)*ε_dot[stress_control_vector])
            ε[stress_control_vector] = ε_nl
            #ε[stress_control_vector] = ε[stress_control_vectorcd] + (h_step/2)*(ε_dot_old + ε_dot[stress_control_vector])
            ε[np.invert(stress_control_vector)] = ε_new[np.invert(stress_control_vector)]
        else:
            ε = ε_new
        σ = ε_v_e(ε)*np.matmul(C_matrix, ε)
        σ_dot = ε_v_e(ε)*np.matmul(C_matrix, ε_dot)

        print("σ[2, 2] = ", σ[4])

        # Save them
        σ_vals[:, time_step] = σ
        ε_vals[:, time_step] = ε
        ε_v_vals[time_step] = ε_v_e(ε)
        σ_dot_vals[:, time_step] = σ_dot
    return σ_vals, ε_vals, ε_v_vals, σ_dot_vals


results = loading_protocol(σ, ε, ε_dot, σ_dot, stress_control_vector)
stresses = results[0]
strains = results[1]
vol_strains = results[2]
stress_dots = results[3]
time_vec = np.array(range(n_timesteps_simple + 1))

# Now plot them
#gr()
#default(size=(850, 500), tickfont=10, guidefont=10, legendfontsize=10)
#Plots.font("serif")
#p1 = plot(time_vec,  [stresses[1, :], stresses[5, :], stresses[9, :]], label="", xlabel=L"$t$", ylabel=L"$\σ$")
#p2 = plot(time_vec, stresses[2, :], xlabel=L"$t$", ylabel=L"$\σ_{21}$")
#p3 = plot(strains[1, :], stresses[1, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\σ_{21}$")
#p4 = plot(strains[1, :], stresses[2, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\σ_{21}$")
#p5 = plot(time_vec, stress_dots[1, :], xlabel=L"$t$", ylabel=L"$\dot{\σ}_{11}$")
#p6 = plot(strains[1, :], stress_dots[2, :], xlabel=L"$\gamma_{21}$", ylabel=L"$\dot{\σ}_{21}$")

#plot(p1, p2, p3, p4, p5, p6, layout = (3, 2))
