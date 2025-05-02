#= This is a code to calibrate the model for given values of critical grain crushing pressure and p-q pairs that lie on the yield surface. It returns first Ec and then M =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt

# Set the the density per the reported value in Noël et al. (2021), the initial solid fraction per the reported value in Klein et al. (2001) and Baud et al. (2006) and B to zero
ρ_nought = 2.01*(10^(-3))
φ_nought_Baud = 1 - 0.228
B_nought = 0.0

# Set the known material parameters that we will need
α_upper = 0.2
α_lower = 0.25
u_index = 0.12
l_index = 0.16
ρ_s_star = 2.01*(10^(-3))/0.76
n_ε = 0.0
n_ρ = 1.0
dmin = 0.001
α = 2.6
dmax = 0.5 
K_bar = 8.5E3/0.76
G_bar = (6.9E3)/0.76
h1 = 6/5.
h2 = 3/10.
h3 = 6/5.
h4 = 3/10.
L_bar = 0.00001
Gc_bar = G_bar/2
H_bar = G_bar/h3
Hc_bar = G_bar/h3
θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))
θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))
ζ = 0.5

# Create the transposition vector
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]


# Kronecker delta function
function Kronecker_δ(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Create the vectorised Kronecker delta function for multiplication purposes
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
                Celastic_linear_part[i, j, k, l] = ((2*K_bar/((n_ε + 1)*(n_ε + 2))) - 2*G_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_bar + Gc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_bar - Gc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic_linear_part[i, j, k, l] = ((2*L_bar/((n_ε + 1)*(n_ε + 2))) - 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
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
    Ψ_val = ((state_variables[19]/ρ_s_star)^n_ρ)*(ε_v_e(state_variables)^n_ε)*(0.5*(1 - θ_γ*state_variables[21])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[21])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Get τ from the energy potential
function τ_e!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Get η from the energy potential
function η!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = dΨ_val[19]
end

# Get the thermodynamic pressure from the energy potential
function p_t!(kinetic_variables, state_variables)
    kinetic_variables[20] = state_variables[19]*kinetic_variables[19] - Ψ(state_variables)
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[21] = -1*dΨ_val[21]
    # Put protection against nonsensical values
    if kinetic_variables[21] < 0.0
        kinetic_variables[21] = 0.0
    elseif kinetic_variables[21] == NaN
        kinetic_variables[21] = 0.0
    end
end


# Get the total stress
function τ!(kinetic_variables)
    kinetic_variables[22:30] = kinetic_variables[1:9] + kinetic_variables[20]*vectorised_I()
end


# Get the elastic mean stress
function p_e!(kinetic_variables)
    kinetic_variables[31] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Get the elastic deviatoric stress
function s_e!(kinetic_variables)
    kinetic_variables[32:40] = kinetic_variables[1:9] - kinetic_variables[31]*vectorised_I()
end


# Get the mean couple stress
function μ_p!(kinetic_variables)
    kinetic_variables[41] = (1/3)*(kinetic_variables[10] + kinetic_variables[14] + kinetic_variables[18])
end


# Get the deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[42:50] = kinetic_variables[10:18] - kinetic_variables[41]*vectorised_I()
end


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[51] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[21])
end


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


# Critical state χ function
function χ_cs!(kinetic_variables, state_variables)
    # If ζ = 0, we can never actually achieve the critical state and we just take χ_cs to be equal to 1 to avoid numerical blow υ
    if ζ == 0.0
        kinetic_variables[57] = 1.0
    else
        kinetic_variables[57] = (1/ζ)*NaNMath.sqrt(kinetic_variables[21]/Ec)*(1 - state_variables[21])
    end
end


# Lode angle function
function β_Lode!(kinetic_variables)
    # We need to protect against the case where q is (very close to) zero, in which case we set the Lode angle to zero
    if kinetic_variables[52] <= 1E-10
        kinetic_variables[58] = 0.0
    # We also protect against the ratio being <-1 or >1
    elseif (27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3)) < -1
        kinetic_variables[58] = (1/3)*asin(-1)
    elseif ((27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3))) > 1
        kinetic_variables[58] = (1/3)*asin(1)
    else
        # We can then calculate the Lode angle
        kinetic_variables[58] = (1/3)*asin((27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3)))
    end
end


# Now we get the stress ratio that depends on the Lode angle
function M_0!(kinetic_variables)
    kinetic_variables[59] = 3*sin(varφ)/(sqrt(3)*cos(varφ) - sin(kinetic_variables[58]*sin(varφ)))
end


# Now the stress ratio that depends on position relative to the critical state
function M!(kinetic_variables)
    kinetic_variables[60] = kinetic_variables[59]*(1 + ζ*(kinetic_variables[55] - kinetic_variables[57]))
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[61] = kinetic_variables[56]^2 + (kinetic_variables[52]/(kinetic_variables[60]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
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


# Now get the strains associated with the crushing pressure reported in Baud et al. (2006)
dΨ_val = zeros(Float64, 21)
kinetic_variables = zeros(Float64, 61)
state_variables_crushing = p_val_strain_finder(420.0, ρ_nought, φ_nought_Baud, B_nought, dΨ_val, kinetic_variables)
dΨ!(dΨ_val, state_variables_crushing)
EB!(kinetic_variables, dΨ_val)
χ!(kinetic_variables, state_variables_crushing)
Ec = kinetic_variables[21]/(((1 + ζ*kinetic_variables[55])/(1 - B_nought))^2)
println("Ec = ", Ec)


# Write the function that is optimised in order to find the isotropic strains associated with a given mean stress
function pq_val_optimisation_function(γ_e, gradient, (p_target, q_target, ρ_nought, φ_nought, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
   if length(gradient) > 0
       gradient[:] .= 0.0
   end
   # Decompose our p and q into σ_a and σ_r
   σ_r = p_target - q_target/3
   σ_a = p_target + 2*q_target/3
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
   η!(kinetic_variables, dΨ_val)
   p_t!(kinetic_variables, state_variables)
   τ!(kinetic_variables)
   # Get the value of the stress differences, making sure each entry is counted individually and adding a term that will force τ_22 and τ_33 to be equal, as well as one that will force τ_11 to be greater than τ_22
   opt_val = norm((kinetic_variables[22] - σ_a) + (kinetic_variables[26] - σ_r) + (kinetic_variables[30] - σ_r) + (kinetic_variables[26] - kinetic_variables[30]) + Mac(kinetic_variables[26] - kinetic_variables[22]))
   return opt_val
end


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
    opt.lower_bounds = [0.0, -0.0005]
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

# Write a function that finds the strains associated with the crushing pressure, using a crude (but robust!) bifurcation method
#=function y_vol_positive_strain_finder(parameter_vec, state_variables)
    # Zero the state variables
    state_variables = zeros(Float64, 20)
    # Insert B and φ into the state variables
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # Set a tolerance on the value of y
    y_tol = 1e-11
    # Choose zero volumetric strain to be the initial left bound (on the positive side)
    left_bound = 0.0
    # Choose an arbitrary large strain to act as the initial right bound
    right_bound = 0.5
    # Initialise the tolerance to some large value
    norm_val = 1
    # Now, start marching the volumetric strains rightwards using a bifurcation method
    γ_e = 0.0
    while norm_val > y_tol
        # Bifurcate the left and right bounds to get a guess
        γ_e = (left_bound + right_bound)/2
        # Read the guess into the state variables
        state_variables[3] = γ_e
        state_variables[7] = γ_e
        state_variables[11] = γ_e
        # Evaluate the yield function at the guess value
        y_val = y(parameter_vec, state_variables)
        # If the value is negative, move the left bound up, if it's positive, move the right bound down, if we're exactly on zero (by a miracle), choose that
        if y_val < 0.0
            left_bound = γ_e
        elseif y_val > 0.0
            right_bound = γ_e
        else
            break
        end
        # Update the norm
        norm_val = norm(y_val)
    end
    return γ_e
end


# Write a function that returns the elastic strains in the 12/21 entries that lie on the yield surface, given isotropic strains and B and φ
function y_shear_strain_finder(parameter_vec, state_variables)
    # Set a tolerance on the value of y
    y_tol = 1e-11
    # Choose zero volumetric strain to be the initial left bound (on the positive side)
    left_bound = 0.0
    # Choose an arbitrary large strain to act as the initial right bound
    right_bound = 0.5
    # Initialise the tolerance to some large value
    norm_val = 1
    # Now, start marching the volumetric strains rightwards using a bifurcation method
    γ_e = 0.0
    while norm_val > y_tol
        # Bifurcate the left and right bounds to get a guess
        γ_e = (left_bound + right_bound)/2
        # Read the guess into the state variables
        state_variables[4] = γ_e
        state_variables[6] = γ_e
        # Evaluate the yield function at the guess value
        y_val = y(parameter_vec, state_variables)
        # If the value is negative, move the left bound up, if it's positive, move the right bound down, if we're exactly on zero (by a miracle), choose that
        if y_val < 0.0
            left_bound = γ_e
        elseif y_val > 0.0
            right_bound = γ_e
        else
            break
        end
        # Update the norm
        norm_val = norm(y_val)
    end
    return γ_e
end


# Write a function that finds the γ12/γ21 values that lie on the yield surface for a given p value
function q_strains_on_yield_surface_given_volumetric_strains_finder(parameter_vec, state_variables)
    # Get the shear strains that lie on the yield surface
    γ_12 = y_shear_strain_finder(parameter_vec, state_variables)
    # Read them into the state_variables
    state_variables[4] = γ_12
    state_variables[6] = γ_12
    return state_variables
end=#


# Specify all the p-q pairs given in Baud et al. (2006) for Bentheim sandstone
p_vec_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394; 420]
q_vec_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129; 0]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_vec_Klein = (σ_1_vec .+ 2*σ_3_vec)/3
q_vec_Klein = σ_1_vec .- σ_3_vec
# Now take the (large) sets of data from Reviron et al. (2009) for the same sandstone at "onset of dilatancy"
p_vec_Reviron = [2; 2; 2; 2; 2; 2; 10; 10; 10; 10; 10; 10; 20; 20; 20; 20; 20; 20; 30; 30; 30; 30; 30; 30; 40; 40; 40; 40; 40; 40; 50; 50; 50; 50; 50; 50]
q_vec_Reviron = [26; 24; 28; 26; 29; 27; 42; 43; 44; 40; 49; 45; 69; 66; 68; 66; 79; 64; 100; 105; 97; 100; 93; 90; 141; 132; 124; 133; 125; 126; 157; 150; 153; 152; 155; 146]
# Merge all the data into one set
p_vec = [p_vec_Baud; p_vec_Klein]#; p_vec_Reviron]
q_vec = [q_vec_Baud; q_vec_Klein]#; q_vec_Reviron]
# Sort the data
p_sort_key = sortperm(p_vec)
p_vec = p_vec[p_sort_key]
q_vec = q_vec[p_sort_key]
# Get the isotropic strains associated with each p value, except for the last because we will treat that separately
state_variables_vec = zeros(Float64, length(p_vec), 21)
for i in eachindex(p_vec)
    state_variables_vec[i, :] = pq_val_strain_finder(p_vec[i], q_vec[i], ρ_nought, φ_nought_Baud, B_nought, dΨ_val, kinetic_variables)
    println("p_vec[", i, "] = ", p_vec[i])
    println("q_vec[", i, "] = ", q_vec[i])
    println("state_variables_vec[", i, ", :] = ", state_variables_vec[i, :])
    println("τ = ", kinetic_variables[22:30])
    readline()
end


# Now write the function that is optimised in order to find the Values of Ec, M and c
function Ec_M_c_optimisation_function(parameter_vec, gradient, (B_nought, φ_nought, γ_vec, p_vec, q_vec))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    opt_val = 0.0
    state_variables = zeros(Float64, 20)
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # Start with the last point first, we find the isotropic strains associated with the crushing pressure
    state_variables[3] = y_vol_positive_strain_finder(parameter_vec, state_variables)
    state_variables[7] = state_variables[3]
    state_variables[11] = state_variables[3]
    # Zero the shear strains
    state_variables[4] = 0.0
    state_variables[6] = 0.0
    # Calculate the p value associated with the crushing pressure
    p_val = p(state_variables)
    # Now get the difference between the calculated p value and the experimentally measured p value
    opt_val += norm(p_val - p_vec[11])
    # Now, check if the any of the other experimental data points are *greater* than the crushing pressure
    if any(p_vec[1:end - 1] .>= p_val)
        opt_val = 1e10
    # Otherwise, continue onwards
    else
        for i in 1:length(p_vec) - 1
            # Get the isotropic strains associated with each p
            state_variables[3] = γ_vec[i, 1]
            state_variables[7] = γ_vec[i, 2]
            state_variables[11] = γ_vec[i, 3]
            # Get the elastic strains in γ_12 and γ_21 that lie on the yield surface
            state_variables = q_strains_on_yield_surface_given_volumetric_strains_finder(parameter_vec, state_variables)
            # Get the value of q that corresponds to the p value
            q_val = q(state_variables)
            # Now get the norm of the difference between the q value and the q value from the data
            opt_val += norm(q_val - q_vec[i])
        end
    end
    return opt_val
end


# Write the function that finds the values of M and c
function Ec_M_c_finder(B_nought, φ_nought, γ_vec)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 3)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go to zero for Ec or M or negative for c, nor unreasonably large for any
    opt.lower_bounds = [0.001, 0.001, 0.0]
    opt.upper_bounds = [15.0, 5.0, 200.0]
    # Make an initial guess
    parameter_vec = [7.5; 2.5; 10.0]
    # Set the function to optimise
    opt.min_objective = (parameter_vec, grad) -> Ec_M_c_optimisation_function(parameter_vec, grad, (B_nought, φ_nought, γ_vec, p_vec, q_vec))
    # Optimise
    (minf, minx, ret) = optimize(opt, parameter_vec)
    println("minf = ", minf)
    return minx
end


# Run the optimisation
parameter_vec = Ec_M_c_finder(B_nought, φ_nought, γ_vec)
Ec = parameter_vec[1]
M = parameter_vec[2]
c = parameter_vec[3]
println("Ec = ", Ec)
println("M = ", M)
println("c = ", c)

# Get the strains associated with a confining pressure of 200 MPa
γ_vec_200 = p_val_strain_finder(200, B_nought, φ_nought)
println("γ_vec_200 = ", γ_vec_200)