#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to calculate the points that belong to the yield surface in the original CBM model, given the material parameters =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using ProgressMeter
using JLD2
using NLopt


# Get the directory where this script file is located and build the absolute path
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels
data_dir = joinpath(project_root, "data")
# Set where the data will be saved
save_directory = joinpath(data_dir, "concepts", "original_calibration_yield_surface")

# Set the values we want to investigate
B_nought_vec = [0.0]
# Set the number of points we want to investigate
n_points = 1200

# Set the known material parameters that we will need
dmin = 0.001
α = 2.6
dmax = 0.5 
K = 19.9E3
G = 16.2E3
h1 = 6/5.
h2 = 3/10.
h3 = 6/5.
h4 = 3/10.
L = 0.00001
Gc = 3*G/(2*(h1 - h2))
H = 3*G/(2*(h3 + h4))
Hc = 3*G/(2*(h3 - h4))
θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))
θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))
Ec = 2.12  # Using the 350 MPa cut-off value
M = 2.08  # Using the 350 MPa cut-off value

# Create the transposition vector
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]

# Initialise the dΨ and kinetic variable vectors
dΨ_val = zeros(Float64, 19)
kinetic_variables = zeros(Float64, 42)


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
                Celastic_linear_part[i, j, k, l] = (K - 2*G/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G + Gc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G - Gc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic_linear_part[i, j, k, l] = (L- 2*H/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H + Hc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H - Hc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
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
    Ψ_val = 0.5*(1 - θ_γ*state_variables[19])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[19])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18]
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Get stress from the energy potential
function τ!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Couple-stress from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = -1*dΨ_val[19]
    # Put protection against nonsensical values
    if kinetic_variables[19] < 0.0
        kinetic_variables[19] = 0.0
    elseif kinetic_variables[19] == NaN
        kinetic_variables[19] = 0.0
    end
end


# Elastic mean stress
function p!(kinetic_variables)
    kinetic_variables[20] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Elastic deviatoric stress
function s!(kinetic_variables)
    kinetic_variables[21:29] = kinetic_variables[1:9] - kinetic_variables[20]*vectorised_I()
end


# Mean couple stress
function μ_p!(kinetic_variables)
    kinetic_variables[30] = (1/3)*(kinetic_variables[10] + kinetic_variables[14] + kinetic_variables[18])
end


# Deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[31:39] = kinetic_variables[10:18] - kinetic_variables[30]*vectorised_I()
end


# Internal length scale
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[40] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[19])
end


# Second deviatoric stress invariant
function q!(kinetic_variables)
    kinetic_variables[41] = NaNMath.sqrt(h1*dot(kinetic_variables[21:29], kinetic_variables[21:29]) + h2*dot(kinetic_variables[21:29], kinetic_variables[21:29][transpose_9x1]) + (1/kinetic_variables[40]^2)*(h3*dot(kinetic_variables[31:39], kinetic_variables[31:39]) + h4*dot(kinetic_variables[31:39], kinetic_variables[31:39][transpose_9x1])))
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[42] = (kinetic_variables[19]*(1 - state_variables[19])^2)/Ec + (kinetic_variables[41]/(M*kinetic_variables[20]))^2 - 1
end


# Write a function that compactly updates the kinetic variables
function update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Get the stress state
    τ!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    EB!(kinetic_variables, dΨ_val)
    p!(kinetic_variables)
    s!(kinetic_variables)
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q!(kinetic_variables)
    y!(kinetic_variables, state_variables)
end


# Write the function that is optimised in order to find the isotropic strains associated with the crushing pressure
function p_val_optimisation_function(γ_e, gradient, (B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We only pass in γ_11 because we are assuming isotropic strains
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[1]
    state_variables[9] = γ_e[1]
    # Read in the breakage value
    state_variables[19] = B_nought
    # Force updates of the stress state
    dΨ!(dΨ_val, state_variables)
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Get the norm of the yield surface
    opt_val = norm(kinetic_variables[42])
    return opt_val
end


# Write a function that finds the isotropic crushing strain for a given initial breakage value
function p_crushing_strain_finder(B_nought, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 21)
    state_variables[1] = 0.001
    state_variables[5] = 0.001
    state_variables[9] = 0.001
    state_variables[19] = B_nought
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative, nor unreasonably large
    opt.lower_bounds = [0.001]
    opt.upper_bounds = [0.2]
    # Make an initial guess
    γ_e = 0.01*ones(Float64, 1)
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> p_val_optimisation_function(γ_e, grad, (B_nought, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = minx[1]
    state_variables[9] = minx[1]
    state_variables[19] = B_nought
    return state_variables
end


# Write the function that is optimised in order to find the axial strain that produces a q on the yield surface, given the volumetric strain
function pq_val_optimisation_function(γ_e, gradient, (ε_v_e, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We pass in γ_11 because we are in triaxial compression
    state_variables[1] = γ_e[1]
    state_variables[5] = (ε_v_e - γ_e[1])/2
    state_variables[9] = (ε_v_e - γ_e[1])/2
    # Read in the breakage value
    state_variables[19] = B_nought
    # Force updates of the stress state
    dΨ!(dΨ_val, state_variables)
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Get the norm of the yield surface
    opt_val = norm(kinetic_variables[42])
    return opt_val
end


# Write a function that finds the state variables for the material point that lies on the yield surface with a given volumetric strain and initial breakage value
function pq_val_strain_finder(ε_v_e, B_nought, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 19)
    state_variables[1] = ε_v_e/3
    state_variables[5] = ε_v_e/3
    state_variables[9] = ε_v_e/3
    state_variables[19] = B_nought
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative nor unreasonably large
    opt.lower_bounds = [ε_v_e/3]
    opt.upper_bounds = [0.4]
    # Make an initial guess
    γ_e = [ε_v_e/3 + 0.0001]
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> pq_val_optimisation_function(γ_e, grad, (ε_v_e, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = (ε_v_e - minx[1])/2
    state_variables[9] = (ε_v_e - minx[1])/2
    return state_variables
end


# Now run the loops to get the yield surface points
yield_surface_points = zeros(Float64, (length(B_nought_vec), n_points, 2))
progress = Progress(length(B_nought_vec))
for (i, B_nought) in enumerate(B_nought_vec)
    # Get the maximal value of the volumetric strain
    state_variables_crushing = p_crushing_strain_finder(B_nought, dΨ_val, kinetic_variables)
    ε_v_e_max = state_variables_crushing[1] + state_variables_crushing[5] + state_variables_crushing[9]
    # Create a vector ranging from slightly negative (so we can ideally hit the yield surface points close to zero) to the maximal value of the volumetric strain
    ε_v_e_vec = LinRange(0.0, ε_v_e_max, n_points)
    # Get the state variables
    state_variables = zeros(Float64, 19)
    # Now loop through all the volumetric strains to get the yield surface points
    for (j, ε_v_e) in enumerate(ε_v_e_vec)
        # Insert the γ_e values into the 11, 22 and 33 entries
        state_variables = pq_val_strain_finder(ε_v_e, B_nought, dΨ_val, kinetic_variables)
        # Update the kinetic variables
        dΨ!(dΨ_val, state_variables)
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
        # Insert the values into the yield surface points
        yield_surface_points[i, j, 1] = kinetic_variables[20]
        yield_surface_points[i, j, 2] = kinetic_variables[41]
    end
    next!(progress)
end

# Save the data and make the directory if it doesn't exist
if !isdir(save_directory)
    mkpath(save_directory)
end
save(joinpath(save_directory, "yield_surface_points.jld2"), "yield_surface_points", yield_surface_points)
