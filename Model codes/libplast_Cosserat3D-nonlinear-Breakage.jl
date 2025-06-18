include("libplast_Cosserat3D-nonlinear-Breakage_material-parameters.jl")
#= This file holds the nonlinear model functions for the material model that will be implemented in Numerical Geolab, with the parameters loaded from the file above =#


# Include the packages we will need to resolve the system
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath


# ----------------------------------------------------------------------------------------------- #
# ---------------------- We start with some generic mathematical functions ---------------------- #
# ----------------------------------------------------------------------------------------------- #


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


# Set the vector that does transposition of a 9x1 vector as if we had transposed a 3x3 matrix
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]
# Set the vector that returns the stress and couple stress in the right order
indices_stress_couple_stress = [22; 23; 24; 25; 26; 27; 28; 29; 30; 10; 11; 12; 13; 14; 15; 16; 17; 18]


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
    Ψ_val = ((state_variables[19]/ρ_s_star)^n_ρ)*(0.5*(1 - θ_γ*state_variables[21])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[21])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18])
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


# Lode angle function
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
    kinetic_variables[58] = 3*sin(varφ)/(sqrt(3)*cos(kinetic_variables[57]) - sin(kinetic_variables[57]*sin(varφ)))
end


# Now the stress ratio that depends on position relative to the critical state
function M!(kinetic_variables)
    kinetic_variables[59] = kinetic_variables[58]*(1 + ζ*Heaviside(-1*kinetic_variables[56])*kinetic_variables[56])
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[60] = kinetic_variables[56]^2 + (kinetic_variables[52]/(kinetic_variables[59]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
end


# Coupling angle
function ω!(kinetic_variables)
    kinetic_variables[61] = (π/2)*(1 - kinetic_variables[55]*Heaviside(kinetic_variables[56]))
end


# Deviatoric plastic strain rate flow rule
function e_p_bar!(kinetic_variables, state_variables)
    kinetic_variables[62:70] = (2/((kinetic_variables[59]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c)^2))*(h1*kinetic_variables[32:40] + h2*kinetic_variables[32:40][transpose_9x1])
end


# Plastic curvature rate flow rule
function κ_p_bar!(kinetic_variables, state_variables)
    kinetic_variables[71:79] = (2/((kinetic_variables[51]*(kinetic_variables[59]*kinetic_variables[31] + state_variables[20]*(1 - state_variables[21])*c))^2))*(h3*kinetic_variables[42:50] + h4*kinetic_variables[42:50][transpose_9x1])
end


# Plastic solid fraction flow rule
function φ_p_bar!(kinetic_variables, state_variables)
    kinetic_variables[80] = kinetic_variables[56]*(2*state_variables[20]*(1 - state_variables[21])/kinetic_variables[31])*NaNMath.sqrt(kinetic_variables[21]/Ec)*(sin(kinetic_variables[61])^2)
end


# Breakage flow rule
function B_bar!(kinetic_variables, state_variables)
    kinetic_variables[81] = Mac(kinetic_variables[56])*(2*(1 - state_variables[21])/NaNMath.sqrt(kinetic_variables[21]*Ec))*(cos(kinetic_variables[61])^2)
end


# Full plastic flow rule
function γ_p_bar!(kinetic_variables, state_variables)
    # The shear part is identically the same as the deviatoric plastic strain rate flow rule, the volumetric part is the solid fraction flow rule divided by (3*φ) and acting on the 11, 22 and 33 components
    kinetic_variables[82:90] = kinetic_variables[62:70] + (1/(3*state_variables[20]))*kinetic_variables[80]*vectorised_I()
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Entries 1:9 are the elastic stress, 10:18 the couple stress
    τ_e!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    # Chemical potential is entry 19
    η!(kinetic_variables, dΨ_val)
    # The thermodynamic pressure is entry 20
    p_t!(kinetic_variables, state_variables)
    # The breakage energy is entry 21
    EB!(kinetic_variables, dΨ_val)
    # The total stress is entries 22:30
    τ!(kinetic_variables)
    # Elastic mean stress is entry 31, and the elastic deviatoric stress is entries 32:40
    p_e!(kinetic_variables)
    s_e!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 41, and the deviatoric couple-stress is entries 42:50
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The internal length scale is entry 51
    l_e!(kinetic_variables, state_variables)
    # The second deviatoric stress invariant is entry 52
    q_e!(kinetic_variables)
    # The minimum and maximum solid fractions and the relative solid fraction are entries 53, 54 and 55, respectively
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    χ!(kinetic_variables, state_variables)
    # Then, F is entry 56
    F!(kinetic_variables, state_variables)
    # Then we get the Lode angle and the stress ratio part that depends on it, as well as the stress ratio that depends on F (entries 57, 58 and 59 respectively)
    β_Lode!(kinetic_variables)
    M_0!(kinetic_variables)
    M!(kinetic_variables)
    # Then we get y and ω in entries 60 and 61, respectively 
    y!(kinetic_variables, state_variables)
    ω!(kinetic_variables)
    # Finally, the plastic flow rules are updated, with e_p_dot in entries 62:70, κ_p_dot in entries 71:79, φ_p_dot in entry 80 and B_dot in entry 81. We then get the full plastic flow rule in entries 82:90 by combining the shear and volumetric parts
    e_p_bar!(kinetic_variables, state_variables)
    κ_p_bar!(kinetic_variables, state_variables)
    φ_p_bar!(kinetic_variables, state_variables)
    B_bar!(kinetic_variables, state_variables)
    γ_p_bar!(kinetic_variables, state_variables)
end


# ------------------------------------------------------------------------------------------------- #
# -Now some functions that we don't need for the integration, but produce useful information for us-#
# ------------------------------------------------------------------------------------------------- #


# Volumetric strain function
function ε_v(state_variables)
    ε_v_val = state_variables[1] + state_variables[5] + state_variables[9]
    return ε_v_val
end


# Deviatoric strain function
function e(state_variables)
    e_val = state_variables[1:9] - (1/3)*(state_variables[1] + state_variables[5] + state_variables[9])*vectorised_I()
    return e_val
end


# Deviatoric curvature function
function z(state_variables)
    z_val = state_variables[10:18] - (1/3)*(state_variables[10] + state_variables[14] + state_variables[18])*vectorised_I()
    return z_val
end


# Shear strain invariant function
function γ_s(kinetic_variables, state_variables)
    γ_s_val = sqrt(g1*dot(e(state_variables), e(state_variables)) + g2*dot(e(state_variables), e(state_variables)[transpose_9x1]) + (kinetic_variables[51]^2)*(g3*dot(z(state_variables), z(state_variables)) + g4*dot(z(state_variables), z(state_variables)[transpose_9x1])))
    return γ_s_val
end


# Write the function that calculates the tortuosity as a function of the solid fraction
function tortuosity(state_variables)
    # In principal this should have a coefficient in front of it, but this will be absorbed when we calculate the relative permeability
    tortuosity_val = (1 - state_variables[20])^(-5)
    return tortuosity_val
end


# Get the harmonic mean of the current grain size distribution
function d_H(state_variables)
    d_H_val = ((1 - state_variables[21])*(1/dmax) + state_variables[21]*(1/d_Hu))^(-1)
    return d_H_val
end


# Now get the permeability ratio as a function of the tortuosity and the harmonic mean grain size
function permeability_ratio(state_variables)
    permeability_ratio_val = ((((1 - state_variables[20])^3)*(T_nought^2))/(((1 - φ_nought)^3)*(tortuosity(state_variables)^2)))*(d_H(state_variables)/dmax)^2
    return permeability_ratio_val
end


# ----------------------------------------------------------------------------------------------- #
# ----------------- Now the functions that implement the return mapping ------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction!(trial_state_variables, kinetic_variables, current_state_variables, Δε_t)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:21] = current_state_variables[1:21]
    trial_state_variables[22] = 0.0
    # Increment the strains and curvatures by the generalised strain rates
    trial_state_variables[1:18] = current_state_variables[1:18] + Δε_t
    # The density update follows straightforwardly from the volumetric strain rate (regardless of elasticity or plasticity or the sign of the volumetric strain rate)
    trial_state_variables[19] = current_state_variables[19]*exp(Δε_t[1] + Δε_t[5] + Δε_t[9])
    # If the increment of volumetric strain is (numerically very close to) zero, then the solid fraction is constant
    if abs(Δε_t[1] + Δε_t[5] + Δε_t[9]) <= ABSTOL
        trial_state_variables[20] = current_state_variables[20]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution of the Bernoulli differntial equation
        A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
        B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
        C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
        trial_state_variables[20] = C_helper*B_helper*exp(B_helper*(Δε_t[1] + Δε_t[5] + Δε_t[9]))/(1 - A_helper*C_helper*exp(B_helper*(Δε_t[1] + Δε_t[5] + Δε_t[9])))
         # Protect against nonsensical values
         if trial_state_variables[20] < kinetic_variables[53]
            trial_state_variables[20] = kinetic_variables[53]
        elseif trial_state_variables[20] > kinetic_variables[54]
            trial_state_variables[20] = kinetic_variables[54]
        elseif isnan(trial_state_variables[20])
            trial_state_variables[20] = current_state_variables[20]
        end
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place when all elements are under strain control
function inplace_implicit_return_map_residual!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables, Δt))
    # Protect against NaN values breaking the system
    new_state_variables[isnan.(new_state_variables)] = trial_state_variables[isnan.(new_state_variables)]
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    new_kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state, first starting with the elastic strains and curvatures
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + Δt*new_state_variables[22]*kinetic_variables_from_preallocation[82:90]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + Δt*new_state_variables[22]*kinetic_variables_from_preallocation[71:79]
    # Residual 19 is the density which a priori doesn't need to be varied implicity, however we impose equality with the trial value just to keep a consistent system
    residual[19] = new_state_variables[19] - trial_state_variables[19]
    # We then get the solid fraction, noting that the sign of the plastic flow rules is negative
    residual[20] = new_state_variables[20] - trial_state_variables[20] - Δt*new_state_variables[22]*kinetic_variables_from_preallocation[55]*kinetic_variables_from_preallocation[80]
    # Residual 21 is the breakage index, once again with a negative sign in front of the plastic flow rule
    residual[21] = new_state_variables[21] - trial_state_variables[21] - Δt*new_state_variables[22]*kinetic_variables_from_preallocation[81]
    # Residual 22 is the yield surface
    residual[22] = kinetic_variables_from_preallocation[60]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all elements are under strain control
function implicit_return_map(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, Δt)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:21] = trial_state_variables[1:21]
    new_state_variables[22] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables, Δt))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = RELTOL, abstol = ABSTOL)
    return sol
end


# Write the one-step predictor-corrector algorithm when all elements are under strain control
function one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, Δε_t, Δt, C_type_return_val)
    # First, predict the elastic evolution
    elastic_prediction!(trial_state_variables, kinetic_variables, current_state_variables, Δε_t)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    new_kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[60] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, Δt)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
            C_type_return_val = 0
        else
            C_type_return_val = 1
        end
    end
    return new_state_variables, C_type_return_val
end


# Write the consistent elastoplastic tangent operator function, obtained by differentiating the stress update with respect to the trial strains and curvatures
function consistent_elastoplastic_tangent_operator!(dsdeGP_t, trial_state_variables::Vector{Float64}, dΨ_val::Vector{Float64}, kinetic_variables::Vector{Float64}, new_state_variables::Vector{Float64}, Δt::Float64)
    # Define the stress update function that includes the implicit return map
    function σ_update(x)
        # Create local copies that can work with dual numbers
        dΨ_local = similar(x, length(dΨ_val))
        kinetic_local = similar(x, length(kinetic_variables))
        new_state_local = similar(x, length(new_state_variables))
        
        # Initialize with original values
        copyto!(dΨ_local, dΨ_val)
        copyto!(kinetic_local, kinetic_variables)
        copyto!(new_state_local, new_state_variables)  # Keep original new_state_variables
        
        # Update gradient and kinetic variables with trial state (x)
        dΨ!(dΨ_local, x)
        new_kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Check yield condition
        if kinetic_local[60] < 0.0
            return kinetic_local[indices_stress_couple_stress]
        else
            # Plastic solution with implicit return map
            plastic_solution = implicit_return_map(new_state_local, dΨ_local, kinetic_local, x, Δt)
            # Check success of solution
            if SciMLBase.successful_retcode(plastic_solution)
                new_state_local = plastic_solution.u
                # Update gradient and kinetic variables with converged solution
                dΨ!(dΨ_local, new_state_local)
                new_kinetic_variables!(kinetic_local, dΨ_local, new_state_local)
                return kinetic_local[indices_stress_couple_stress]
            else
                # If it failed, return the trial state stresses
                return kinetic_local[indices_stress_couple_stress]
            end
        end
    end

    # Calculate the Jacobian including the implicit return map
    full_derivative_set = ForwardDiff.jacobian(σ_update, trial_state_variables)
    dsdeGP_t[:, :] = full_derivative_set[:, 1:18]
    # If we have activated the option to add elasticity to the consistent elastoplastic tangent stiffness, we add by the elasticity factor
    if elasticity
        dsdeGP_t[1:9, 1:9] .+= elasticity_factor*C_matrix
        dsdeGP_t[10:18, 10:18] .+= elasticity_factor*D_matrix
    end
end


function materialsolver3D(stressGP_t, deGP, svarsGP_t, dsdeGP_t, dt, GP_id, aux_deGP, C_type_return_val)
    # stressGP_t is the (generalised) stress at the Gauss point. This is overwritten with the new stress and passed to the nonlinear finite element solver
    # deGP is the (generalised) strain increment at the Gauss point. This drives the evolution problem, and is an input from the nonlinear finite element solver
    # svarsGP_t is the state variables at the Gauss point. State is understood very broadly, including not only the true thermodynamic state variables, but other quantities that are either helpful for the model solution, or of interest for post-processing
    # dsdeGP_t is the elastoplastic tangent stiffness at the Gauss point. This is also overwritten with the new elastoplastic tangent stiffness and passed to the nonlinear finite element solver.
    # dt is the time step size. This model is quasi-static and rate independent, so all times are pseudo-times, but we maintain the form for compatibilty with problems that have true times such as diffusion problems, and to clearly distinguish the plastic multilplier λ in the code
    # GP_id is the Gauss point number. It is not used in this model, and is retained for formal compatibilty with the existing Numerical Geolab code
    # aux_deGP is the auxiliary strain increment at the Gauss point. It is not used in this model, and is retained for formal compatibilty with the existing Numerical Geolab code
    
    # First, use the increment of the generalised strain and the current value of the state variables, plus the time step, to predict the new state variables, and return a flag for whether the numerical return code is good
    #=println("stressGP_t = $stressGP_t")
    println("deGP = $deGP")
    println("svarsGP_t = $svarsGP_t")
    #println("dsdeGP_t = $dsdeGP_t")
    println("dt = $dt")
    println("GP_id = $GP_id")
    println("aux_deGP = $aux_deGP")=#
    kinetic_variables = svarsGP_t[1:90]
    current_state_variables = svarsGP_t[91:112]
    trial_state_variables = zeros(22)
    new_state_variables = zeros(22)
    dΨ_val = zeros(22)
    # Update the various quantities of interest with respect to the current variables to ensure that they start at the right values
    dΨ!(dΨ_val, current_state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
    # Because the deGP given by Numerical Geolab is tension positive, but the material model is compression postive, we multiply by -1 when we pass the argument into the one_step_predictor_corrector function
    new_state_variables, C_type_return_val = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, -1*deGP, dt, C_type_return_val)
    #=println("GP_id = $GP_id")
    println("deGP = $deGP")
    println("new_state_variables = $new_state_variables")
    println("kinetic_variables[22:30] = ", kinetic_variables[22:30])
    println("y = ", kinetic_variables[60])
    println("C_type_return_val = $C_type_return_val")
    readline()=#
    if C_type_return_val == 0
        # If the return code is good, read the variables back into svarsGP_t
        svarsGP_t[1:90] = kinetic_variables
        # The gradients and kinetic variables are likewise passed
        svarsGP_t[91:112] = new_state_variables
        # The consistent elastoplastic tangent stiffness is calculated using the trial state variables
        consistent_elastoplastic_tangent_operator!(dsdeGP_t, trial_state_variables, dΨ_val, kinetic_variables, new_state_variables, dt)
        # We can also read in the accumulated plastic and total strains, although these variables are not used in the model. We start by adding the total (generalised) strain increment to the total strain
        svarsGP_t[113:130] = svarsGP_t[113:130] + -1*deGP[:]  # The -1 is because the strain increment is tension positive, but the model is compression positive
        # Then, we calculate the accumulated plastic (generalised) strains by subtracting the elastic (generalised) strains from the total accumulated (generalised) strains
        svarsGP_t[131:148] = svarsGP_t[113:130] - svarsGP_t[91:108]
        # Now we can get other quantities of interest, such as the strain invariants. We start with the elastic strains, then total then plastic.
        svarsGP_t[149] = ε_v(svarsGP_t[91:99])
        svarsGP_t[150:158] = e(svarsGP_t[91:99])
        svarsGP_t[159:167] = z(svarsGP_t[91:108])
        svarsGP_t[168] = γ_s(kinetic_variables, svarsGP_t[91:108])
        svarsGP_t[169] = ε_v(svarsGP_t[113:121])
        svarsGP_t[170:178] = e(svarsGP_t[113:121])
        svarsGP_t[179:187] = z(svarsGP_t[113:130])
        svarsGP_t[188] = γ_s(kinetic_variables, svarsGP_t[113:130])
        svarsGP_t[189] = ε_v(svarsGP_t[131:139])
        svarsGP_t[190:198] = e(svarsGP_t[131:139])
        svarsGP_t[199:207] = z(svarsGP_t[131:148])
        svarsGP_t[208] = γ_s(kinetic_variables, svarsGP_t[131:148])
        # We can also get the tortuosity, the harmonic mean of the grain size distribution and the solid fraction
        svarsGP_t[209] = tortuosity(svarsGP_t[91:112])
        svarsGP_t[210] = d_H(svarsGP_t[91:112])
        svarsGP_t[211] = permeability_ratio(svarsGP_t[91:112])
    end
    # The generalised stresses can be straightforwardly taken from the state variables vector, multiplied by -1 to account for the sign convention
    stressGP_t[:] = -1*svarsGP_t[indices_stress_couple_stress]
    #=println("svarsGP_t[22:30] = $(svarsGP_t[22:30])")
    println("svarsGP_t[10:18] = $(svarsGP_t[10:18])")
    readline()=#
    if C_type_return_val == 1
        println("C_type_return_val = $C_type_return_val")
        println("new_state_variables = $new_state_variables")
        println("current_state_variables = $current_state_variables")
        println("trial_state_variables = $trial_state_variables")
        println("dΨ_val = $dΨ_val")
        println("kinetic_variables = $kinetic_variables")
        println("deGP = $deGP")
    end
    # The svars, stress and dsde are modified in-place, so we don't need to return them. The return code is the only thing we need to return
    return C_type_return_val
end


# ----------------------------------------------------------------------------------------------- #
# ------------------ The function that is exposed to the Numerical Geolab code ------------------ #
# ----------------------------------------------------------------------------------------------- #


function usermaterial_(umat_id, stressGP_t, deGP, svarsGP_t, dsdeGP_t, dt, GP_id, aux_deGP, C_type_return_val)
    # This function is the one that exposed to the Numerical Geolab code. umat_id allows the selection of the material model (we can have multiple material models in the same library, e.g. a full 3D, one that is specialised for 1D shear etc), and all other variables are passed through to the material model
    if umat_id == 0
        # This is the full 3D Cosserat plasticity model
        # We reshape dsdeGP_t to be a matrix because Numerical Geolab gives a vector
        C_type_return_val = materialsolver3D(stressGP_t, deGP, svarsGP_t, reshape(dsdeGP_t, (18, 18)), dt, GP_id, aux_deGP, C_type_return_val)
    elseif umat_id == 1
        # This is the 1D shear plasticity model where quantities can vary in the x1 direction only, and only ω3 is non-zero for the micro-rotation
        dummy_stressGP_t = zeros(18)
        dummy_deGP = zeros(18)
        dummy_dsdeGP_t = zeros(18, 18)
        # Initialise the dummmies with the values into the appropriate entries (we don't need to worry about the stiffness matrix here)
        dummy_stressGP_t[1] = stressGP_t[1]
        dummy_stressGP_t[2] = stressGP_t[2]
        dummy_stressGP_t[4] = stressGP_t[3]
        dummy_stressGP_t[16] = stressGP_t[4]
        dummy_deGP[1] = deGP[1]
        dummy_deGP[2] = deGP[2]
        dummy_deGP[4] = deGP[3]
        dummy_deGP[16] = deGP[4]
        # Pass the dummy values to the 3D solver
        C_type_return_val = materialsolver3D(dummy_stressGP_t, dummy_deGP, svarsGP_t, dummy_dsdeGP_t, dt, GP_id, aux_deGP, C_type_return_val)
        # Read the values back into the vectors exposed to the outside code
        stressGP_t[1] = dummy_stressGP_t[1]
        stressGP_t[2] = dummy_stressGP_t[2]
        stressGP_t[3] = dummy_stressGP_t[4]
        stressGP_t[4] = dummy_stressGP_t[16]
        deGP[1] = dummy_deGP[1]
        deGP[2] = dummy_deGP[2]
        deGP[3] = dummy_deGP[4]
        deGP[4] = dummy_deGP[16]
        dsdeGP_t[1:4] = dummy_dsdeGP_t[1, [1, 2, 4, 16]]
        dsdeGP_t[5:8] = dummy_dsdeGP_t[2, [1, 2, 4, 16]]
        dsdeGP_t[9:12] = dummy_dsdeGP_t[4, [1, 2, 4, 16]]
        dsdeGP_t[13:16] = dummy_dsdeGP_t[16, [1, 2, 4, 16]]
    elseif umat_id == 2
        # This is the 2D plasticity model where quantities can vary in the x1 and x2 directions, and only ω3 is non-zero for the micro-rotation
        dummy_stressGP_t = zeros(18)
        dummy_deGP = zeros(18)
        dummy_dsdeGP_t = zeros(18, 18)
        # Initialise the dummmies with the values into the appropriate entries (we don't need to worry about the stiffness matrix here)
        dummy_stressGP_t[1] = stressGP_t[1]
        dummy_stressGP_t[2] = stressGP_t[2]
        dummy_stressGP_t[4] = stressGP_t[3]
        dummy_stressGP_t[5] = stressGP_t[4]
        dummy_stressGP_t[16] = stressGP_t[5]
        dummy_stressGP_t[17] = stressGP_t[6]
        dummy_deGP[1] = deGP[1]
        dummy_deGP[2] = deGP[2]
        dummy_deGP[4] = deGP[3]
        dummy_deGP[5] = deGP[4]
        dummy_deGP[16] = deGP[5]
        dummy_deGP[17] = deGP[6]
        # Pass the dummy values to the 3D solver
        C_type_return_val = materialsolver3D(dummy_stressGP_t, dummy_deGP, svarsGP_t, dummy_dsdeGP_t, dt, GP_id, aux_deGP, C_type_return_val)
        # Read the values back into the vectors exposed to the outside code
        stressGP_t[1] = dummy_stressGP_t[1]
        stressGP_t[2] = dummy_stressGP_t[2]
        stressGP_t[3] = dummy_stressGP_t[4]
        stressGP_t[4] = dummy_stressGP_t[5]
        stressGP_t[5] = dummy_stressGP_t[16]
        stressGP_t[6] = dummy_stressGP_t[17]
        deGP[1] = dummy_deGP[1]
        deGP[2] = dummy_deGP[2]
        deGP[3] = dummy_deGP[4]
        deGP[4] = dummy_deGP[5]
        deGP[5] = dummy_deGP[16]
        deGP[6] = dummy_deGP[17]
        dsdeGP_t[1:6] = dummy_dsdeGP_t[1, [1, 2, 4, 5, 16, 17]]
        dsdeGP_t[7:12] = dummy_dsdeGP_t[2, [1, 2, 4, 5, 16, 17]]
        dsdeGP_t[13:18] = dummy_dsdeGP_t[4, [1, 2, 4, 5, 16, 17]]
        dsdeGP_t[19:24] = dummy_dsdeGP_t[5, [1, 2, 4, 5, 16, 17]]
        dsdeGP_t[25:30] = dummy_dsdeGP_t[16, [1, 2, 4, 5, 16, 17]]
        dsdeGP_t[31:36] = dummy_dsdeGP_t[17, [1, 2, 4, 5, 16, 17]]
    else
        # If the material model is not recognised, return a bad return code and raise an exception
        C_type_return_val = 1
        throw(ArgumentError("The material model with ID $umat_id is not recognised"))
    end
    return C_type_return_val
end