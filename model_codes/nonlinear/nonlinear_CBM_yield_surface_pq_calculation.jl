#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to calculate the points that belong to the yield surface, given the material parameters and a value of χ =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using ProgressMeter
using JLD2
using NLopt


# Set where the data will be saved
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels
data_dir = joinpath(project_root, "data")
save_directory = joinpath(data_dir, "yield_surface")
if !isdir(save_directory)
    mkpath(save_directory)
end
# Set the vectors we want to investigate
ρ_s_star = 2.01*(10^(-3))/0.76
χ_vec = [0.0; 0.25; 0.5; 0.75; 1.0]
B_nought_vec = [0.0; 0.1; 0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8; 0.9]
ζ_vec = [0.0; 0.2; 0.4; 0.6; 0.8; 1.0]
# Set the number of points we want to investigate
n_points = 1200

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
Ec = 4.38#3.32
varφ = 0.597#0.583
c = 18.8#21.5

# Create the transposition vector
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]

# Initialise the dΨ and kinetic variables vectors
dΨ_val = zeros(Float64, 21)
kinetic_variables = zeros(Float64, 60)


# ----------------------------------------------------------------------------------------------- #
# ---------------------- First some very simple utility functions ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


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
                Delastic_linear_part[i, j, k, l] = (L_bar- 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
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


# Volumetric strain function
function ε_v_e(state_variables)
    ε_v = state_variables[1] + state_variables[5] + state_variables[9]
    return ε_v
end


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


# Elastic deviatoric stress invariant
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
function F!(kinetic_variables, state_variables, ζ)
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
function M_0!(kinetic_variables)
    kinetic_variables[58] = 3*sin(varφ)/(sqrt(3)*cos(kinetic_variables[57]) - sin(kinetic_variables[57])*sin(varφ))
end


# Now the stress ratio that depends on position relative to the critical state
function M!(kinetic_variables, ζ)
    kinetic_variables[59] = kinetic_variables[58]*(1 + ζ*Heaviside(-1*kinetic_variables[56])*kinetic_variables[56])
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[60] = kinetic_variables[56]^2 + (kinetic_variables[52]/(kinetic_variables[59]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
end


# Write a function that compactly updates the kinetic variables
function update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
    # Get the stress state
    τ_e!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    η!(kinetic_variables, dΨ_val)
    p_t!(kinetic_variables, state_variables)
    EB!(kinetic_variables, dΨ_val)
    τ!(kinetic_variables)
    p_e!(kinetic_variables)
    s_e!(kinetic_variables)
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q_e!(kinetic_variables)
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    χ!(kinetic_variables, state_variables)
    F!(kinetic_variables, state_variables, ζ)
    β_Lode!(kinetic_variables)
    M_0!(kinetic_variables)
    M!(kinetic_variables, ζ)
    y!(kinetic_variables, state_variables)
end


# Write the function that is optimised in order to find the isotropic strains associated with the crushing pressure
function p_val_optimisation_function(γ_e, gradient, (ρ_nought, φ_nought, B_nought, ζ, state_variables, dΨ_val, kinetic_variables))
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
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
    # Get the norm of the yield surface
    opt_val = norm(kinetic_variables[60])
    return opt_val
end


# Write the function that finds the isotropic crushing strain given ρ_nought, φ_nought, B_nought and ζ
function p_crushing_strain_finder(ρ_nought, φ_nought, B_nought, ζ, dΨ_val, kinetic_variables)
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
    opt.lower_bounds = [0.001]
    opt.upper_bounds = [0.2]
    # Make an initial guess
    if B_nought < 0.6
        γ_e = 0.01*ones(Float64, 1)
    elseif B_nought == 0.6
        γ_e = 0.04*ones(Float64, 1)
    elseif B_nought == 0.7
        γ_e = 0.05*ones(Float64, 1)
    elseif B_nought == 0.8
        γ_e = 0.07*ones(Float64, 1)
    elseif B_nought == 0.9
        γ_e = 0.15*ones(Float64, 1)
    end
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> p_val_optimisation_function(γ_e, grad, (ρ_nought, φ_nought, B_nought, ζ, state_variables, dΨ_val, kinetic_variables))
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


# Write the function that is optimised in order to find the axial strain that produces a q on the yield surface, given the volumetric strain
function pq_val_optimisation_function(γ_e, gradient, (ε_v_e, ρ_nought, φ_nought, B_nought, ζ, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We pass in γ_11 because we are in triaxial compression
    state_variables[1] = γ_e[1]
    state_variables[5] = (ε_v_e - γ_e[1])/2
    state_variables[9] = (ε_v_e - γ_e[1])/2
    # Update the density, making a Δε_v measured from zero elastic strain
    state_variables[19] = ρ_nought*exp(ε_v_e)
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
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
    # Get the norm of the yield surface
    opt_val = norm(kinetic_variables[60])
    return opt_val
end


# Write the function that finds the axial strain that lies on the yield surface given a volumetric strain, ρ_nought, φ_nought, B_nought and ζ
function pq_val_strain_finder(ε_v_e, ρ_nought, φ_nought, B_nought, ζ, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 21)
    state_variables[1] = ε_v_e/3
    state_variables[5] = ε_v_e/3
    state_variables[9] = ε_v_e/3
    state_variables[19] = ρ_nought
    state_variables[20] = φ_nought
    state_variables[21] = B_nought
    # Set up the optimisation problem
    if ζ == 1 && φ_nought == 0.8
        # For this case only, we use the COBYLA algorithm
        opt = Opt(:LN_COBYLA, 1)
    else
        # For all other cases, we use the Nelder-Mead algorithm
        opt = Opt(:LN_NELDERMEAD, 1)
    end
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative nor unreasonably large
    opt.lower_bounds = [ε_v_e/3]
    opt.upper_bounds = [0.4]
    # Make an initial guess
    γ_e = [ε_v_e/3 + 0.002]
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> pq_val_optimisation_function(γ_e, grad, (ε_v_e, ρ_nought, φ_nought, B_nought, ζ, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = (ε_v_e - minx[1])/2
    state_variables[9] = (ε_v_e - minx[1])/2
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


# Now run the loops to get the yield surface points, starting with the ζ variation
yield_surface_points_zeta_variation = zeros(Float64, (length(ζ_vec), 1, 1, n_points, 2))
progress = Progress(length(ζ_vec), color = :white)
for (i, ζ) in enumerate(ζ_vec)
    χ_nought_local = 0.5
    B_nought_local = 0.0
    # Get the initial solid fraction given by B and χ
    φmin_nought = 1 - α_lower*((1 - B_nought_local)^l_index)*exp(-l_index*B_nought_local)
    φmax_nought = 1 - α_upper*((1 - B_nought_local)^u_index)*exp(-u_index*B_nought_local)
    φ_nought = χ_nought_local*(φmax_nought - φmin_nought) + φmin_nought
    # Unlike in the calibration yield surface, the solid fraction varies and we have to adjust the initial density accordingly
    ρ_nought = ρ_s_star*φ_nought
    # Get the maximal value of the volumetric strain
    state_variables_crushing = p_crushing_strain_finder(ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
    ε_v_e_max = ε_v_e(state_variables_crushing)
    # Create a vector ranging from slightly negative (so we can ideally hit the yield surface points close to zero) to the maximal value of the volumetric strain
    ε_v_e_vec = LinRange(0.0, ε_v_e_max, n_points)
    # Get the state variables
    state_variables = zeros(Float64, 21)
    # Now loop through all the volumetric strains to get the yield surface points
    for (l, ε_v_e) in enumerate(ε_v_e_vec)
        # Insert the γ_e values into the 11, 22 and 33 entries
        state_variables = pq_val_strain_finder(ε_v_e, ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
        # Update the kinetic variables
        dΨ!(dΨ_val, state_variables)
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
        # Insert the values into the yield surface points
        yield_surface_points_zeta_variation[i, 1, 1, l, 1] = kinetic_variables[31]
        yield_surface_points_zeta_variation[i, 1, 1, l, 2] = kinetic_variables[52]
    end
    next!(progress)
end

println("Finished ζ variation")
# Save the data and make the directory if it doesn't exist
if !isdir(joinpath(save_directory, "zeta_sensitivity"))
    mkpath(joinpath(save_directory, "zeta_sensitivity"))
end
save(joinpath(save_directory, "zeta_sensitivity", "zeta_varying_yield_surface_points.jld2"), "yield_surface_points", yield_surface_points_zeta_variation)


# Now get the χ variation
yield_surface_points_chi_variation = zeros(Float64, (1, length(χ_vec), 1, n_points, 2))
progress = Progress(length(χ_vec), color = :white)
for (i, χ_nought_local) in enumerate(χ_vec)
    ζ = 0.5
    B_nought_local = 0.0
    # Get the initial solid fraction given by B and χ
    φmin_nought = 1 - α_lower*((1 - B_nought_local)^l_index)*exp(-l_index*B_nought_local)
    φmax_nought = 1 - α_upper*((1 - B_nought_local)^u_index)*exp(-u_index*B_nought_local)
    φ_nought = χ_nought_local*(φmax_nought - φmin_nought) + φmin_nought
    # Unlike in the calibration yield surface, the solid fraction varies and we have to adjust the initial density accordingly
    ρ_nought = ρ_s_star*φ_nought
    # Get the maximal value of the volumetric strain
    state_variables_crushing = p_crushing_strain_finder(ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
    ε_v_e_max = ε_v_e(state_variables_crushing)
    # Create a vector ranging from slightly negative (so we can ideally hit the yield surface points close to zero) to the maximal value of the volumetric strain
    ε_v_e_vec = LinRange(0.0, ε_v_e_max, n_points)
    # Get the state variables
    state_variables = zeros(Float64, 21)
    # Now loop through all the volumetric strains to get the yield surface points
    for (l, ε_v_e) in enumerate(ε_v_e_vec)
        # Insert the γ_e values into the 11, 22 and 33 entries
        state_variables = pq_val_strain_finder(ε_v_e, ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
        # Update the kinetic variables
        dΨ!(dΨ_val, state_variables)
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
        # Insert the values into the yield surface points
        yield_surface_points_chi_variation[1, i, 1, l, 1] = kinetic_variables[31]
        yield_surface_points_chi_variation[1, i, 1, l, 2] = kinetic_variables[52]
    end
    next!(progress)
end

println("Finished χ variation")
# Save the data and make the directory if it doesn't exist
if !isdir(joinpath(save_directory, "calibrated_values"))
    mkpath(joinpath(save_directory, "calibrated_values"))
end
save(joinpath(save_directory, "calibrated_values", "chi_varying_yield_surface_points.jld2"), "yield_surface_points", yield_surface_points_chi_variation)

# Then the B variation
yield_surface_points_B_variation = zeros(Float64, (1, 1, length(B_nought_vec), n_points, 2))
progress = Progress(length(B_nought_vec), color = :white)
for (i, B_nought_local) in enumerate(B_nought_vec)
    ζ = 0.5
    χ_nought_local = 0.5
    # Get the initial solid fraction given by B and χ
    φmin_nought = 1 - α_lower*((1 - B_nought_local)^l_index)*exp(-l_index*B_nought_local)
    φmax_nought = 1 - α_upper*((1 - B_nought_local)^u_index)*exp(-u_index*B_nought_local)
    φ_nought = χ_nought_local*(φmax_nought - φmin_nought) + φmin_nought
    # Unlike in the calibration yield surface, the solid fraction varies and we have to adjust the initial density accordingly
    ρ_nought = ρ_s_star*φ_nought
    # Get the maximal value of the volumetric strain
    state_variables_crushing = p_crushing_strain_finder(ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
    ε_v_e_max = ε_v_e(state_variables_crushing)
    # Create a vector ranging from slightly negative (so we can ideally hit the yield surface points close to zero) to the maximal value of the volumetric strain
    ε_v_e_vec = LinRange(0.0, ε_v_e_max, n_points)
    # Get the state variables
    state_variables = zeros(Float64, 21)
    # Now loop through all the volumetric strains to get the yield surface points
    for (l, ε_v_e) in enumerate(ε_v_e_vec)
        # Insert the γ_e values into the 11, 22 and 33 entries
        state_variables = pq_val_strain_finder(ε_v_e, ρ_nought, φ_nought, B_nought_local, ζ, dΨ_val, kinetic_variables)
        # Update the kinetic variables
        dΨ!(dΨ_val, state_variables)
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, ζ)
        # Insert the values into the yield surface points
        yield_surface_points_B_variation[1, 1, i, l, 1] = kinetic_variables[31]
        yield_surface_points_B_variation[1, 1, i, l, 2] = kinetic_variables[52]
    end
    next!(progress)
end

println("Finished B variation")
# Save the data
save(joinpath(save_directory, "calibrated_values", "B_varying_yield_surface_points.jld2"), "yield_surface_points", yield_surface_points_B_variation)