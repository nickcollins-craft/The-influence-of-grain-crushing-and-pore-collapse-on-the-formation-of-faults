#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to calibrate the model for given values of critical grain crushing pressure and p-q pairs that lie on the yield surface. It returns first Ec and then varφ and c =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt
using CSV
using DataFrames

# Set the density per the reported value in Noël et al. (2021), the initial solid fraction per the reported value in Klein et al. (2001) and Baud et al. (2006) and B to zero
ρ_s_star = 2.01*(10^(-3))/0.76
φ_nought_Baud = 1 - 0.228
B_nought = 0.0
ρ_nought = ρ_s_star*φ_nought_Baud#2.01*(10^(-3))

# Set the known material parameters that we will need
α_upper = 0.2
α_lower = 0.25
u_index = 0.12
l_index = 0.16
n_index = 3.0
dmin = 0.001
α = 2.6
dmax = 0.5
K_bar = 8.5E3/(0.76^n_index)
G_bar = 6.9E3/(0.76^n_index)
h1 = 6/5.
h2 = 3/10.
h3 = 6/5.
h4 = 3/10.
L_bar = 0.00001
Gc_bar = 3*G_bar/(2*(h1 - h2))
H_bar = 3*G_bar/(2*(h3 + h4))
Hc_bar = 3*G_bar/(2*(h3 - h4))
θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))
θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))
ζ = 0.5

# Create the transposition vector
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]


# Kronecker δ function
function Kronecker_δ(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Create the vectorised Kronecker δ function for multiplication purposes
function vectorised_I()
    return [1; 0; 0; 0; 1; 0; 0; 0; 1]
end


# Macaulay bracket function
function Mac(x)
    if x < 0.0
        return 0.0
    else
        return x
    end
end


# Heaviside step function
function Heaviside(x)
    if x < 0.0
        return 0.0
    else
        return 1.0
    end
end


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Now the constant part of the stiffnesses ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write the unmodified stiffness tensors
Celastic_linear_part = zeros(Float64, (3, 3, 3, 3))
Delastic_linear_part = zeros(Float64, (3, 3, 3, 3))
for l in 1:3
    for k in 1:3
        for j in 1:3
            for i in 1:3
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_bar + Gc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_bar - Gc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic_linear_part[i, j, k, l] = (L_bar - 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
            end
        end
    end
end
# Re-arrange to a matrix form
C_matrix = reshape(Celastic_linear_part, (9, 9))
D_matrix = reshape(Delastic_linear_part, (9, 9))


# ----------------------------------------------------------------------------------------------- #
# ------------------- Now the very basic functions that act on the state ------------------------ #
# ----------------------------------------------------------------------------------------------- #


# Potential energy function
function Ψ(state_variables)
    Ψ_val = ((state_variables[19]/ρ_s_star)^n_index)*(0.5*(1 - θ_γ*state_variables[21])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[21])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Stress from the energy potential
function τ_e!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Couple-stress from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Chemical potential from the energy potential
function η!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = dΨ_val[19]
end

# Thermodynamic pressure from the energy potential
function p_t!(kinetic_variables, state_variables)
    kinetic_variables[20] = state_variables[19]*kinetic_variables[19] - Ψ(state_variables)
end


# Breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[21] = -1*dΨ_val[21]
    # Put protection against nonsensical values
    if kinetic_variables[21] < 0.0
        kinetic_variables[21] = 0.0
    elseif kinetic_variables[21] == NaN
        kinetic_variables[21] = 0.0
    end
end


# Total stress
function τ!(kinetic_variables)
    kinetic_variables[22:30] = kinetic_variables[1:9] + kinetic_variables[20]*vectorised_I()
end


# Elastic mean stress
function p_e!(kinetic_variables)
    kinetic_variables[31] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Elastic deviatoric stress
function s_e!(kinetic_variables)
    kinetic_variables[32:40] = kinetic_variables[1:9] - kinetic_variables[31]*vectorised_I()
end


# Mean couple stress
function μ_p!(kinetic_variables)
    kinetic_variables[41] = (1/3)*(kinetic_variables[10] + kinetic_variables[14] + kinetic_variables[18])
end


# Deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[42:50] = kinetic_variables[10:18] - kinetic_variables[41]*vectorised_I()
end


# Internal length scale
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[51] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[21])
end


# Second deviatoric stress invariant
function q_e!(kinetic_variables)
    kinetic_variables[52] = NaNMath.sqrt(h1*dot(kinetic_variables[32:40], kinetic_variables[32:40]) + h2*dot(kinetic_variables[32:40], kinetic_variables[32:40][transpose_9x1]) + (1/kinetic_variables[51]^2)*(h3*dot(kinetic_variables[42:50], kinetic_variables[42:50]) + h4*dot(kinetic_variables[42:50], kinetic_variables[42:50][transpose_9x1])))
end


# Minimum solid fraction
function φmin!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[53] = 1 - α_lower*((1 - state_variables[21])^l_index)*exp(-l_index*state_variables[21])
end


# Maximum solid fraction
function φMax!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[54] = 1 - α_upper*((1 - state_variables[21])^u_index)*exp(-u_index*state_variables[21])
end


# Relative solid fraction
function χ!(kinetic_variables, state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[21] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        kinetic_variables[55] = 1
    else
        kinetic_variables[55] = (state_variables[20] - kinetic_variables[53])/(kinetic_variables[54] - kinetic_variables[53])
    end
    # Also protect against nonsensical values that may arise from accumulation of numerical errors
    if kinetic_variables[55] < 0.0
        kinetic_variables[55] = 0.0
    elseif kinetic_variables[55] > 1.0
        kinetic_variables[55] = 1.0
    end
end


# State locator function
function F!(kinetic_variables, state_variables)
    # Protect from nonsenical B values
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[56] = NaNMath.sqrt(kinetic_variables[21]/Ec)*(1 - state_variables[21]) - ζ*kinetic_variables[55]
end


# Lode angle
function β_Lode!(kinetic_variables)
    # We need to protect against the case where q is (very close to) zero, in which case we set the Lode angle to zero
    if kinetic_variables[52] <= 1E-10
        kinetic_variables[57] = 0.0
    # We also protect against the ratio being <-1 or >1
    elseif (27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3)) < -1
        kinetic_variables[57] = (1/3)*asin(-1)
    elseif ((27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3))) > 1
        kinetic_variables[57] = (1/3)*asin(1)
    else
        # We can then calculate the Lode angle
        kinetic_variables[57] = (1/3)*asin((27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3)))
    end
end


# Now we get the stress ratio that depends on the Lode angle
function M_0!(kinetic_variables, varφ)
    kinetic_variables[58] = 3*sin(varφ)/(sqrt(3)*cos(kinetic_variables[57]) - sin(kinetic_variables[57])*sin(varφ))
end


# Now the stress ratio that depends on position relative to the critical state
function M!(kinetic_variables)
    kinetic_variables[59] = kinetic_variables[58]*(1 + ζ*Heaviside(-1*kinetic_variables[56])*kinetic_variables[56])
end


# Yield surface
function y!(kinetic_variables, state_variables, c)
    kinetic_variables[60] = kinetic_variables[56]^2 + (kinetic_variables[52]/(kinetic_variables[59]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
end


# Write the function that is optimised in order to find the isotropic strains associated with a given mean stress
function p_val_optimisation_function(γ_e, gradient, (p_target, ρ_nought, φ_nought, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We only pass in γ_11 because we are assuming isotropic strains
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[1]
    state_variables[9] = γ_e[1]
    # Update the density, making a Δε_v measured from zero elastic strain
    state_variables[19] = ρ_nought*exp(3*γ_e[1])
    # Read in the breakage value
    state_variables[21] = B_nought
    # Force an update of φmin and φmax
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    # Update the solid fraction, making a Δε_v measured from zero elastic strain and using the φ_nought value to increment the solid fraction
    A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
    B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[53]
        state_variables[20] = kinetic_variables[53]
    elseif state_variables[20] > kinetic_variables[54]
        state_variables[20] = kinetic_variables[54]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    # Force updates of the stress state
    dΨ!(dΨ_val, state_variables)
    τ_e!(kinetic_variables, dΨ_val)
    η!(kinetic_variables, dΨ_val)
    p_t!(kinetic_variables, state_variables)
    τ!(kinetic_variables)
    # Get the value of the pressure difference, making sure each entry is counted individually
    opt_val = norm(kinetic_variables[22:30] - p_target*vectorised_I())
    return opt_val
end


# Write the function that calls the function to be optimised and returns the state variables associated with the point on the yield surface
function p_val_strain_finder(p_val, ρ_nought, φ_nought, B_nought, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 21)
    state_variables[1] = 0.001
    state_variables[5] = 0.001
    state_variables[9] = 0.001
    state_variables[19] = ρ_nought
    state_variables[20] = φ_nought
    state_variables[21] = B_nought
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative, nor unreasonably large
    opt.lower_bounds = [0.0]
    opt.upper_bounds = [0.2]
    # Make an initial guess
    γ_e = 0.001*ones(Float64, 1)
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> p_val_optimisation_function(γ_e, grad, (p_val, ρ_nought, φ_nought, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = minx[1]
    state_variables[9] = minx[1]
    state_variables[19] = ρ_nought*exp(3*state_variables[1])
    A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
    B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[53]
        state_variables[20] = kinetic_variables[53]
    elseif state_variables[20] > kinetic_variables[54]
        state_variables[20] = kinetic_variables[54]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    return state_variables
end


# Write the function that is optimised in order to find the strains associated with a given p-q pair
function pq_val_optimisation_function(γ_e, gradient, (p_target, q_target, ρ_nought, φ_nought, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We pass in γ_11 and γ_22 because we are in triaxial compression
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[2]
    state_variables[9] = γ_e[2]
    # Update the density, making a Δε_v measured from zero elastic strain
    state_variables[19] = ρ_nought*exp(γ_e[1] + 2*γ_e[2])
    # Read in the breakage value
    state_variables[21] = B_nought
    # Force an update of φmin and φmax
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    # Update the solid fraction, making a Δε_v measured from zero elastic strain and using the φ_nought value to increment the solid fraction
    A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
    B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[53]
        state_variables[20] = kinetic_variables[53]
    elseif state_variables[20] > kinetic_variables[54]
        state_variables[20] = kinetic_variables[54]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    # Force updates of the stress state
    dΨ!(dΨ_val, state_variables)
    τ_e!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    η!(kinetic_variables, dΨ_val)
    p_t!(kinetic_variables, state_variables)
    τ!(kinetic_variables)
    p_e!(kinetic_variables)
    s_e!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q_e!(kinetic_variables)
    # Get the value of the stress differences, making sure each entry is counted individually and adding a term that will force τ_22 and τ_33 to be equal
    opt_val = sqrt(((1/3)*(kinetic_variables[22] + kinetic_variables[26] + kinetic_variables[30]) - p_target)^2 + (kinetic_variables[52] - q_target)^2 + (kinetic_variables[5] - kinetic_variables[9])^2)
    return opt_val
end


# Write the function that calls the function to be optimised and returns the state variables associated with the point on the yield surface
function pq_val_strain_finder(p_val, q_val, ρ_nought, φ_nought, B_nought, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 21)
    state_variables[1] = 0.001
    state_variables[5] = 0.001
    state_variables[9] = 0.001
    state_variables[19] = ρ_nought
    state_variables[20] = φ_nought
    state_variables[21] = B_nought
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 2)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative nor unreasonably large
    opt.lower_bounds = [0.0, -0.05]
    opt.upper_bounds = [0.2, 0.2]
    # Make an initial guess
    γ_e = [0.01, 0.00]
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> pq_val_optimisation_function(γ_e, grad, (p_val, q_val, ρ_nought, φ_nought, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = minx[2]
    state_variables[9] = minx[2]
    state_variables[19] = ρ_nought*exp(state_variables[1] + 2*state_variables[5])
    A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
    B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[53]
        state_variables[20] = kinetic_variables[53]
    elseif state_variables[20] > kinetic_variables[54]
        state_variables[20] = kinetic_variables[54]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    return state_variables
end


# Now write the function that is optimised in order to find the values of varφ and c
function varφ_c_optimisation_function(parameter_vec, gradient, (state_variables_vec, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Zero the norm value
    norm_val = 0.0
    # Loop through each of the p-q pairs
    for i in eachindex(state_variables_vec[:, 1])
        # Force updates of the kinetic_variables that are independent of the parameters we are optimising
        dΨ!(dΨ_val, state_variables_vec[i, :])
        τ_e!(kinetic_variables, dΨ_val)
        μ!(kinetic_variables, dΨ_val)
        EB!(kinetic_variables, dΨ_val)
        p_e!(kinetic_variables)
        s_e!(kinetic_variables)
        m!(kinetic_variables)
        l_e!(kinetic_variables, state_variables_vec[i, :])
        q_e!(kinetic_variables)
        φmin!(kinetic_variables, state_variables_vec[i, :])
        φMax!(kinetic_variables, state_variables_vec[i, :])
        χ!(kinetic_variables, state_variables_vec[i, :])
        F!(kinetic_variables, state_variables_vec[i, :])
        β_Lode!(kinetic_variables)
        # Get the value of M_0 that depends on varφ. This will then be passed through to M
        M_0!(kinetic_variables, parameter_vec[1])
        M!(kinetic_variables)
        # Get the value of the yield surface that depends on c
        y!(kinetic_variables, state_variables_vec[i, :], parameter_vec[2])
        # Get the norm of the yield surface at this point and add it to the total
        norm_val += kinetic_variables[60]^2
    end
    return norm_val
end


# Write the function that finds the values of varφ and c
function varφ_c_finder(state_variables_vec, dΨ_val, kinetic_variables)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 2)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go to zero for varφ or negative for c, nor unreasonably large for either
    opt.lower_bounds = [0.001, 0.0]
    opt.upper_bounds = [π/2, 75.0]
    # Make an initial guess
    parameter_vec = [π/6; 20.0]
    # Set the function to optimise
    opt.min_objective = (parameter_vec, grad) -> varφ_c_optimisation_function(parameter_vec, grad, (state_variables_vec, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, parameter_vec)
    return minx
end


# Load the data from Klein et al. (2001) and process it
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels from model_codes/nonlinear
data_path = joinpath(project_root, "data", "experimental", "Klein_et_al_Fig_5_C_dash_and_C_star_and_P_star.csv")
data = CSV.read(data_path, DataFrame)
p_data_Klein_et_al = collect(data[:, 1])
q_data_Klein_et_al = collect(data[:, 2])

# Specify all the p-q pairs given in Baud et al. (2006) for Bentheim sandstone
p_vec_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394; 420]
q_vec_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129; 0]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_vec_Klein_Reuschlé = (σ_1_vec .+ 2*σ_3_vec)/3
q_vec_Klein_Reuschlé = σ_1_vec .- σ_3_vec

# Take the crushing pressure given in Klein et al. (2001)
p_crushing = (p_data_Klein_et_al[end])

# Now we trim the data to exclude these last points because they will interfere with the optimisation if left in
p_data_Klein_et_al = p_data_Klein_et_al[1:end - 1]
q_data_Klein_et_al = q_data_Klein_et_al[1:end - 1]
p_vec_Baud = p_vec_Baud[1:end - 1]
q_vec_Baud = q_vec_Baud[1:end - 1]

# Now get the strains associated with the crushing pressure that is reported in Klein et al. (2001)
dΨ_val = zeros(Float64, 21)
kinetic_variables = zeros(Float64, 60)
state_variables_crushing = p_val_strain_finder(p_crushing, ρ_nought, φ_nought_Baud, B_nought, dΨ_val, kinetic_variables)
dΨ!(dΨ_val, state_variables_crushing)
EB!(kinetic_variables, dΨ_val)
χ!(kinetic_variables, state_variables_crushing)
Ec = kinetic_variables[21]/(((1 + ζ*kinetic_variables[55])/(1 - B_nought))^2)
println("Ec = ", Ec)

# Now merge all the data into one set and sort it
p_vec = [p_data_Klein_et_al; p_vec_Baud; p_vec_Klein_Reuschlé]
q_vec = [q_data_Klein_et_al; q_vec_Baud; q_vec_Klein_Reuschlé]
# Sort the data
p_sort_key = sortperm(p_vec)
p_vec = p_vec[p_sort_key]
q_vec = q_vec[p_sort_key]

# Get the isotropic strains associated with each p value
state_variables_vec = zeros(Float64, length(p_vec), 21)
state_variables = zeros(Float64, 21)
for i in eachindex(p_vec)
    # First get the isotropic strains associated with the p value
    state_variables_vec[i, :] = pq_val_strain_finder(p_vec[i], q_vec[i], ρ_nought, φ_nought_Baud, B_nought, dΨ_val, kinetic_variables)
    # Update the relevant kinetic variables
    dΨ!(dΨ_val, state_variables_vec[i, :])
    τ_e!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    η!(kinetic_variables, dΨ_val)
    p_t!(kinetic_variables, state_variables)
    τ!(kinetic_variables)
    p_e!(kinetic_variables)
    s_e!(kinetic_variables)
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q_e!(kinetic_variables)
end


# Run the optimisation
parameter_vec = varφ_c_finder(state_variables_vec, dΨ_val, kinetic_variables)
varφ = parameter_vec[1]
c = parameter_vec[2]
println("varφ = ", varφ)
println("varφ in degrees = ", varφ*180/π)
println("c = ", c)
