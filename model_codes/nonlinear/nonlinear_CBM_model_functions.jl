#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This file holds the nonlinear model functions. The state variables are defined by [γ_e, κ_e, ρ, φ, B, λ] i.e. the first 9 entries are the elastic strains, the second nine are the elastic curvatures, followed by the density, the solid fraction and the breakage index. The plastic multiplier is treated like a state variable for numerical reasons, even though it is not formally one =#
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
using NLopt
using FiniteDiff
include("nonlinear_CBM_material_parameters.jl")

# ----------------------------------------------------------------------------------------------- #
# ---------------------- We start with some generic mathematical functions ---------------------- #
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
    elseif ((27/2)*det(reshape(kinetic_variables[32:40], (3, 3)))/((kinetic_variables[52]^3))) < -1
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
function kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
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
#  Now some functions that we don't need for the integration, but produce useful information for us #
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


# Write a function that makes the elastic prediction when all entries are under strain control
function elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:21] = current_state_variables[1:21]
    trial_state_variables[22] = 0.0
    # Increment the strains and curvatures by the generalised strain rates
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
    # The density update follows straightforwardly from the volumetric strain rate (regardless of elasticity or plasticity or the sign of the volumetric strain rate)
    trial_state_variables[19] = current_state_variables[19]*exp(h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]))
    # If the increment of volumetric strain is zero, then the solid fraction is constant (we use a small numerical value for consistency with libplast code)
    if abs(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]) <= 1e-12
        trial_state_variables[20] = current_state_variables[20]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution of the Bernoulli differential equation
        A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
        B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
        C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
        trial_state_variables[20] = C_helper*B_helper*exp(B_helper*h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9]))/(1 - A_helper*C_helper*exp(B_helper*h_step*(ε_t_dot[1] + ε_t_dot[5] + ε_t_dot[9])))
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


# Write a function that evaluates the residual of the fully implicit problem in-place when all entries are under strain control
function inplace_implicit_return_map_residual_strain_control!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables))
    # Protect against NaN values breaking the system
    new_state_variables[isnan.(new_state_variables)] = trial_state_variables[isnan.(new_state_variables)]
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state, first starting with the elastic strains and curvatures
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[22]*kinetic_variables_from_preallocation[82:90]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[22]*kinetic_variables_from_preallocation[71:79]
    # Residual 19 is the density which a priori doesn't need to be varied implicity, however we impose equality with the trial value just to keep a consistent system
    residual[19] = new_state_variables[19] - trial_state_variables[19]
    # We then get the solid fraction, noting that the sign of the plastic flow rule is negative
    residual[20] = new_state_variables[20] - trial_state_variables[20] - h_step*new_state_variables[22]*kinetic_variables_from_preallocation[55]*kinetic_variables_from_preallocation[80]
    # Residual 21 is the breakage index, once again with a negative sign in front of the plastic flow rule
    residual[21] = new_state_variables[21] - trial_state_variables[21] - h_step*new_state_variables[22]*kinetic_variables_from_preallocation[81]
    # Residual 22 is the yield surface
    residual[22] = kinetic_variables_from_preallocation[60]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all entries are under strain control
function implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:21] = trial_state_variables[1:21]
    new_state_variables[22] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual_strain_control!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables))
    if load_type == "volumetric"
        sol = solve(prob, NewtonRaphson(; autodiff = AutoFiniteDiff()), reltol = 1e-12, abstol = 1e-12)
    else
        sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    end
    return sol
end


# Write the one-step predictor-corrector algorithm when all entries are under strain control
function one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    # First, predict the elastic evolution
    elastic_prediction_strain_control!(trial_state_variables, kinetic_variables, current_state_variables, ε_t_dot)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[60] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_strain_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
        else
            error("The implicit return map failed to converge")
        end
    end
    return new_state_variables
end


# Write a function that returns the elastic residual when the system has entries under stress control
function elastic_prediction_stress_control_residual!(ε_u, gradient, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Protect against NaN values breaking the system
    if any(isnan.(ε_u))
        residual_norm = Inf
    else
        # Read the unknown generalised strain guess into the trial state variables
        trial_state_variables[extended_stress_control_vector] = ε_u
        # Get the increment of volumetric strain and make the corresponding updates of the density and solid fraction
        Δε_v = trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9]
        trial_state_variables[19] = current_state_variables[19]*exp(Δε_v)
        if abs(Δε_v) <= 1e-12
            trial_state_variables[20] = current_state_variables[20]
        else
            A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
            B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
            C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
            # This gives the value of φ that is coherent with the trial strains
            trial_state_variables[20] = C_helper*B_helper*exp(B_helper*Δε_v)/(1 - A_helper*C_helper*exp(B_helper*Δε_v))
            # Protect against nonsensical values
            if trial_state_variables[20] < kinetic_variables[53]
                trial_state_variables[20] = kinetic_variables[53]
            elseif trial_state_variables[20] > kinetic_variables[54]
                trial_state_variables[20] = kinetic_variables[54]
            elseif isnan(trial_state_variables[20])
                trial_state_variables[20] = current_state_variables[20]
            end
        end
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Get the residual of the stress-controlled entries
        residual_vec = (vcat(kinetic_variables[22:30], kinetic_variables[10:18]) .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that returns the solution from the fully implicit problem when some elements are under stress control
function elastic_prediction_stress_control!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
    # Get the increment of volumetric strain
    Δε_v = h_step*(trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])
    # Get the initial value of the density based on the initial strain guess
    trial_state_variables[19] = current_state_variables[19]*exp(Δε_v)
    # Guess the solid fraction based on the initial strain guess
    if abs(Δε_v) <= 1e-12
        trial_state_variables[20] = current_state_variables[20]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution of the Bernoulli differential equation
        A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
        B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
        C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
        # This gives the value of φ that is coherent with the trial strains
        trial_state_variables[20] = C_helper*B_helper*exp(B_helper*Δε_v)/(1 - A_helper*C_helper*exp(B_helper*Δε_v))
        # Protect against nonsensical values
        if trial_state_variables[20] < kinetic_variables[53]
            trial_state_variables[20] = kinetic_variables[53]
        elseif trial_state_variables[20] > kinetic_variables[54]
            trial_state_variables[20] = kinetic_variables[54]
        elseif isnan(trial_state_variables[20])
            trial_state_variables[20] = current_state_variables[20]
        end
    end
    # The breakage index is set to the current value and the plastic multiplier is set to zero
    trial_state_variables[21] = current_state_variables[21]
    trial_state_variables[22] = 0.0
    # Initialise the unknown strain vector
    ε_u = trial_state_variables[extended_stress_control_vector]
    # Establish the residual vector
    residual_vec = zeros(size(ε_u)[1])
    # Establish the optimisation problem, starting with the choice of algorithm
    opt = Opt(:LN_NELDERMEAD, size(ε_u)[1])
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (ε_u, grad) -> elastic_prediction_stress_control_residual!(ε_u, grad, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector))
    opt.ftol_abs = 1e-12
    # Optimise and get the result
    (minf, minimiser, ret) = optimize(opt, ε_u)
    if ret == :XTOL_REACHED || ret == :FTOL_REACHED || ret == :SUCCESS || ret == :STOPVAL_REACHED
        # We have a successful minimiser, so update the trial state variables with the minimiser, then update the density and solid fraction
        trial_state_variables[extended_stress_control_vector] = minimiser
        Δε_v = trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9]
        trial_state_variables[19] = current_state_variables[19]*exp(Δε_v)
        if abs(Δε_v) <= 1e-12
            trial_state_variables[20] = current_state_variables[20]
        else
            A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
            B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
            C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
            # This gives the value of φ that is coherent with the trial strains
            trial_state_variables[20] = C_helper*B_helper*exp(B_helper*Δε_v)/(1 - A_helper*C_helper*exp(B_helper*Δε_v))
            # Protect against nonsensical values
            if trial_state_variables[20] < kinetic_variables[53]
                trial_state_variables[20] = kinetic_variables[53]
            elseif trial_state_variables[20] > kinetic_variables[54]
                trial_state_variables[20] = kinetic_variables[54]
            elseif isnan(trial_state_variables[20])
                trial_state_variables[20] = current_state_variables[20]
            end
        end
    else
        # We have not found a successful minimiser, so throw an error
        println("ret is ", ret)
        ErrorException("ret is not Success, terminating")
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place under stress control
function inplace_implicit_return_map_stress_control_residual!(residual, new_state_variables, (dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    # Using preallocation tools to get the right types
    dΨ_from_preallocation = get_tmp(dΨ_val, new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, new_state_variables)
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables)
    # Update the kinetic variables with the new state variables
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables)
    # Calculate the residual of the fully implicit problem using the trial state and the current state, starting with strains and curvatures
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + h_step*new_state_variables[22]*kinetic_variables_from_preallocation[82:90]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + h_step*new_state_variables[22]*kinetic_variables_from_preallocation[71:79]
    # The new density must account for possible changes to the volumetric strain so we don't use the trial state
    residual[19] = new_state_variables[19] - current_state_variables[19]*exp(new_state_variables[1] + new_state_variables[5] + new_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9] + h_step*new_state_variables[22]*(kinetic_variables_from_preallocation[82] + kinetic_variables_from_preallocation[86] + kinetic_variables_from_preallocation[90]))
    # Likewise we don't use the trial state for the solid fraction due to possible changes to the volumetric strain
    residual[20] = new_state_variables[20]*(1 - (1 - kinetic_variables_from_preallocation[55])*(new_state_variables[1] + new_state_variables[5] + new_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])) - current_state_variables[20] - h_step*new_state_variables[22]*kinetic_variables_from_preallocation[80]
    # The breakage index proceeds normally
    residual[21] = new_state_variables[21] - trial_state_variables[21] - h_step*new_state_variables[22]*kinetic_variables_from_preallocation[81]
    # Residual 22 is the yield surface
    residual[22] = kinetic_variables_from_preallocation[60]
    # Now we overwrite the residual for the stress-controlled entries and insert the stress residuals
    residual[extended_stress_control_vector] = (vcat(kinetic_variables_from_preallocation[22:30], kinetic_variables_from_preallocation[10:18]) .- σ_at_previous_time_step .- h_step*σ_dot)[stress_control_vector]
    return nothing
end


# Write a function that solves the return map under stress control
function implicit_return_map_stress_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:21] = trial_state_variables[1:21]
    new_state_variables[22] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_stress_control_residual!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoForwardDiff(; chunksize = NonlinearSolve.pickchunksize(prob.u0))), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when some entries are under stress control
function one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_stress_control!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[60] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_stress_control(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution)
            new_state_variables = plastic_solution.u
        else
            println("plastic solution retcode is ", plastic_solution.retcode)
            ErrorException("retcode is not Success, terminating")
        end
    end
    return new_state_variables
end


# Write a function that returns the elastic residual when the system is under drained triaxial loading condtions
function elastic_prediction_drained_triaxial_residual!(reduced_variable_vec, gradient, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Protect against NaN values breaking the system
    if any(isnan.(reduced_variable_vec))
        residual_norm = Inf
    else
        # Read the unknown generalised strain guess into the trial state variables
        trial_state_variables[5] = reduced_variable_vec[1]
        trial_state_variables[9] = reduced_variable_vec[1]
        # Get the increment of volumetric strain and make the corresponding updates of the density. We don't need to check the solid fraction as it doesn't enter the residuals directly here
        Δε_v = trial_state_variables[1] + 2*reduced_variable_vec[1] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9]
        trial_state_variables[19] = reduced_variable_vec[2]
        # Update the gradient of Ψ with the trial state variables
        dΨ!(dΨ_val, trial_state_variables)
        # Update the kinetic variables with the trial state variables
        kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
        # Get the residual of the stress-controlled entries
        residual_vec[1] = kinetic_variables[26] .- σ_at_previous_time_step[5] .- h_step*σ_dot[5]
        residual_vec[2] = reduced_variable_vec[2] - current_state_variables[19]*exp(Δε_v)
        residual_norm = norm(residual_vec)
    end
    return residual_norm
end


# Write a function that returns the solution from the fully implicit problem when some elements are under stress control
function elastic_prediction_drained_triaxial!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Initialise the trial state variables and make an initial guess of the unknown new elastic strains and curvatures
    trial_state_variables[1:18] = current_state_variables[1:18] + h_step*ε_t_dot
    # Get the increment of volumetric strain
    Δε_v = h_step*(trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])
    # Get the initial value of the density based on the initial strain guess
    trial_state_variables[19] = current_state_variables[19]*exp(Δε_v)
    # The breakage doesn't change, and we start with an assumption that the solid fraction doesn't either
    trial_state_variables[20:21] = current_state_variables[20:21]
    # Induce an update of the minimum solid fraction, p_t, p_e and q_e from the current variables, just in case
    φmin!(kinetic_variables, current_state_variables)
    # Initialise the reduced state variable vector that holds the unknown strain and the density, and initialise it with the first guesses
    reduced_variable_vec = zeros(Float64, 2)
    reduced_variable_vec[1] = trial_state_variables[5]
    reduced_variable_vec[2] = trial_state_variables[19]
    # Establish the residual vector
    residual_vec = zeros(Float64, 2)
    # Establish the optimisation problem, starting with the choice of algorithm
    opt = Opt(:LN_NELDERMEAD, 2)
    # Establish upper and lower bounds on the values of the unknown strains.
    lower_bounds = zeros(Float64, size(reduced_variable_vec)[1])
    upper_bounds = zeros(Float64, size(reduced_variable_vec)[1])
    # The lower strain bounds are given by the incompressible limit where the axial strain is perfectly balanced by the lateral strains
    lower_bounds[1] = current_state_variables[5] .- ((trial_state_variables[1] - current_state_variables[1])/2)
    # The density is bounded from below by the unstressed density times the minimum solid fraction from the current state variables
    lower_bounds[2] = ρ_s_star*kinetic_variables[53]
    # The upper strain bounds are given by the incompressible limit where the axial strain is perfectly transferred to the lateral strains
    upper_bounds[1] = current_state_variables[5] .+ ((trial_state_variables[1] - current_state_variables[1])/2)
    # The density is unbounded from above (it should have bounds, but numerical errors can result, so we allow Inf)
    upper_bounds[2] = Inf
    # Ensure that the bounds are the right way round, and that the initial guess is within them
    for i in 1:length(lower_bounds)
        if lower_bounds[i] > upper_bounds[i]
            temp = lower_bounds[i]
            lower_bounds[i] = upper_bounds[i]
            upper_bounds[i] = temp
        end
        if reduced_variable_vec[i] < lower_bounds[i]
            reduced_variable_vec[i] = lower_bounds[i] + 1e-6
        elseif reduced_variable_vec[i] > upper_bounds[i]
            reduced_variable_vec[i] = upper_bounds[i] - 1e-6
        end
    end
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (reduced_variable_vec, grad) -> elastic_prediction_drained_triaxial_residual!(reduced_variable_vec, grad, (trial_state_variables, residual_vec, dΨ_val, kinetic_variables, current_state_variables, σ_at_previous_time_step, σ_dot))
    opt.ftol_abs = 1e-12
    opt.xtol_abs = 1e-12
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    (minf, minimiser, ret) = optimize(opt, reduced_variable_vec)
    if ret == :XTOL_REACHED || ret == :FTOL_REACHED || ret == :SUCCESS || ret == :STOPVAL_REACHED
        # We have a successful minimiser, so update the trial state variables with the minimiser, then update the solid fraction
        trial_state_variables[5] = minimiser[1]
        trial_state_variables[9] = minimiser[1]
        trial_state_variables[19] = minimiser[2]
        Δε_v = trial_state_variables[1] + trial_state_variables[5] + trial_state_variables[9] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9]
        if abs(Δε_v) <= 1e-12
            trial_state_variables[20] = current_state_variables[20]
        else
            A_helper = -1/(kinetic_variables[54] - kinetic_variables[53])
            B_helper = (1 + kinetic_variables[53]/(kinetic_variables[54] - kinetic_variables[53]))
            C_helper = current_state_variables[20]/(A_helper*current_state_variables[20] + B_helper)
            # This gives the value of φ that is coherent with the trial strains
            trial_state_variables[20] = C_helper*B_helper*exp(B_helper*Δε_v)/(1 - A_helper*C_helper*exp(B_helper*Δε_v))
            # Protect against nonsensical values
            if trial_state_variables[20] < kinetic_variables[53]
                trial_state_variables[20] = kinetic_variables[53]
            elseif trial_state_variables[20] > kinetic_variables[54]
                trial_state_variables[20] = kinetic_variables[54]
            elseif isnan(trial_state_variables[20])
                trial_state_variables[20] = current_state_variables[20]
            end
        end
    else
        # We have not found a successful minimiser, so throw an error
        ErrorException("ret is not Success, terminating")
    end
end


# Write a function that evaluates the residual of the fully implicit problem in-place under drained triaxial conditions
function inplace_implicit_return_map_drained_triaxial_residual!(residual_vec, reduced_new_state_variables, (dΨ_val, kinetic_variables, new_state_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot))
    # Using preallocation tools to get the right types.
    dΨ_from_preallocation = get_tmp(dΨ_val, reduced_new_state_variables)
    kinetic_variables_from_preallocation = get_tmp(kinetic_variables, reduced_new_state_variables)
    new_state_variables_from_preallocation = get_tmp(new_state_variables, reduced_new_state_variables)
    # Now read our reduced new state variables into the new state variables array
    new_state_variables_from_preallocation[1] = reduced_new_state_variables[1]
    new_state_variables_from_preallocation[5] = reduced_new_state_variables[2]
    new_state_variables_from_preallocation[9] = reduced_new_state_variables[2]
    new_state_variables_from_preallocation[19:22] = reduced_new_state_variables[3:6]
    # Update the gradient of Ψ with the new state variables
    dΨ!(dΨ_from_preallocation, new_state_variables_from_preallocation)
    # Update the kinetic variables with the new state variables
    kinetic_variables!(kinetic_variables_from_preallocation, dΨ_from_preallocation, new_state_variables_from_preallocation)
    # Calculate the residual of the fully implicit problem using the trial state and the current state, starting with strains (curvatures can be ignored in this condition).
    residual_vec[1] = reduced_new_state_variables[1] - trial_state_variables[1] + h_step*reduced_new_state_variables[6]*kinetic_variables_from_preallocation[82]
    # Now we write the residual_vec for the stress-controlled entries and insert the stress residuals
    residual_vec[2] = kinetic_variables_from_preallocation[26] .- σ_at_previous_time_step[5] .- h_step*σ_dot[5]
    # The new density must account for possible changes to the volumetric strain so we don't use the trial state
    residual_vec[3] = reduced_new_state_variables[3] - current_state_variables[19]*exp(reduced_new_state_variables[1] + 2*reduced_new_state_variables[2] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9] + h_step*reduced_new_state_variables[6]*(kinetic_variables_from_preallocation[82] + kinetic_variables_from_preallocation[86] + kinetic_variables_from_preallocation[90]))
    # Likewise we don't use the trial state for the solid fraction due to possible changes to the volumetric strain
    residual_vec[4] = reduced_new_state_variables[4]*(1 - (1 - kinetic_variables_from_preallocation[55])*(reduced_new_state_variables[1] + 2*reduced_new_state_variables[2] - current_state_variables[1] - current_state_variables[5] - current_state_variables[9])) - current_state_variables[20] - h_step*reduced_new_state_variables[6]*kinetic_variables_from_preallocation[80]
    # The breakage index proceeds normally
    residual_vec[5] = reduced_new_state_variables[5] - trial_state_variables[21] - h_step*reduced_new_state_variables[6]*kinetic_variables_from_preallocation[81]
    # residual_vec 6 is the yield surface.
    residual_vec[6] = kinetic_variables_from_preallocation[60]
end


# Write a function that solves the return map under stress control
function implicit_return_map_drained_triaxial(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:21] = trial_state_variables[1:21]
    new_state_variables[22] = 1.0
    # Establish the optimisation problem on a reduced set of state variables, γ_e_11/22, ρ, φ, B and λ
    reduced_new_state_variables = zeros(Float64, 6)
    residual_vec = zeros(Float64, 6)
    reduced_new_state_variables[1] = new_state_variables[1]
    reduced_new_state_variables[2] = new_state_variables[5]
    reduced_new_state_variables[3:6] = new_state_variables[19:22]
    prob = NonlinearProblem(inplace_implicit_return_map_drained_triaxial_residual!, reduced_new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), DiffCache(new_state_variables), trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector))
    sol = solve(prob, NewtonRaphson(; autodiff = AutoFiniteDiff()), reltol = 1e-12, abstol = 1e-12)
    return sol
end


# Write the one-step predictor-corrector algorithm when some entries are under stress control
function one_step_predictor_corrector_drained_triaxial(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # First, predict the elastic evolution
    elastic_prediction_drained_triaxial!(trial_state_variables, dΨ_val, kinetic_variables, current_state_variables, ε_t_dot, σ_at_previous_time_step, σ_dot, stress_control_vector, extended_stress_control_vector)
    # Update the gradient of Ψ with the trial state variables
    dΨ!(dΨ_val, trial_state_variables)
    # Update the kinetic variables with the trial state variables
    kinetic_variables!(kinetic_variables, dΨ_val, trial_state_variables)
    # Check the yield surface
    if kinetic_variables[60] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map_drained_triaxial(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, current_state_variables, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
        new_state_variables[1] = plastic_solution[1]
        new_state_variables[5] = plastic_solution[2]
        new_state_variables[9] = plastic_solution[2]
        new_state_variables[19:22] = plastic_solution[3:6]
        # Update dΨ and kinetic variables one last time
        dΨ!(dΨ_val, new_state_variables)
        kinetic_variables!(kinetic_variables, dΨ_val, new_state_variables)
    end
    return new_state_variables
end


# Write the predictor-corrector algorithm for the fully implicit return map, regardless of loading condition
function one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    # Determine which loading condition we are under, and hence which algorithm to use
    if sum(stress_control_vector) == 0
        # If we are under strain control, use the strain control algorithm
        new_state_variables = one_step_predictor_corrector_strain_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot)
    elseif load_type == "drained_triaxial"
        # If we are under drained triaxial conditions, use the special-purpose drained triaxial algorithm
        new_state_variables = one_step_predictor_corrector_drained_triaxial(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    else
        # If we are under stress control, use the stress control algorithm
        new_state_variables = one_step_predictor_corrector_stress_control(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    end
    return new_state_variables
end


# Write the consistent elastoplastic tangent operator function, obtained by differentiating the stress update with respect to the trial strains and curvatures
function consistent_elastoplastic_tangent_operator(trial_state_variables::Vector{Float64}, dΨ_val::Vector{Float64}, kinetic_variables::Vector{Float64}, new_state_variables::Vector{Float64})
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
        kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Check yield condition
        if kinetic_local[60] < 0.0
            return kinetic_local[indices_stress_couple_stress]
        else
            # Plastic solution with implicit return map
            plastic_solution = implicit_return_map_strain_control(new_state_local, dΨ_local, kinetic_local, x)
            # Check success of solution
            if SciMLBase.successful_retcode(plastic_solution)
                new_state_local = plastic_solution.u
                # Update gradient and kinetic variables with converged solution
                dΨ!(dΨ_local, new_state_local)
                kinetic_variables!(kinetic_local, dΨ_local, new_state_local)
                return kinetic_local[indices_stress_couple_stress]
            else
                return fill(convert(eltype(x), Inf), 18)
            end
        end
    end

    # Calculate the Jacobian including the implicit return map
    full_derivative_set = ForwardDiff.jacobian(σ_update, trial_state_variables)
    dσdε_trial = full_derivative_set[:, 1:18]
    return dσdε_trial
end


# Write the function that is optimised in order to find the strains associated with a given uniform confining pressure
function p_target_optimisation_function(γ_e, gradient, (p_target, B_nought, φ_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We only pass in γ_11, γ_22 and γ_33 are identical, so set these values in the state variables
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[1]
    state_variables[9] = γ_e[1]
    # Get the density from the volumetric strain
    state_variables[19] = ρ_s_star*φ_nought*exp(state_variables[1] + state_variables[5] + state_variables[9])
    # Set the initial values of the solid fraction and the breakage index
    state_variables[20] = φ_nought
    state_variables[21] = B_nought
    # We want to make sure we apply uniform streses, so get the stress state by updating the kinetic variables
    dΨ!(dΨ_val, state_variables)
    kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Get the value of the pressure difference, making sure each entry is counted individually. We are using the full stress here, not just the elastic part
    opt_val = norm(kinetic_variables[22:30] - p_target*vectorised_I())
    return opt_val
end


# Write a function that does the optimisation
function p_target_strain_finder(p_target, B_nought, φ_nought)
   # Initialise the state variables
   state_variables = zeros(Float64, 21)
   dΨ_val = zeros(Float64, 21)
   kinetic_variables = zeros(Float64, 90)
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
   opt.min_objective = (γ_e, grad) -> p_target_optimisation_function(γ_e, grad, (p_target, B_nought, φ_nought, state_variables, dΨ_val, kinetic_variables))
   # Optimise
   (minf, minx, ret) = optimize(opt, γ_e)
   return minx
end


# Write a function that initialises the system
function initialise_system(p_target, B_nought, φ_nought, load_type, γ_t_dot_applied)
    # Set the initial state
    B = B_nought
    φ = φ_nought
    γ_e = zeros(Float64, (9, 1))
    κ_e = zeros(Float64, (9, 1))
    λ = 0.0
    γ_target = p_target_strain_finder(p_target, B_nought, φ_nought)
    γ_e[1] = γ_target[1]
    γ_e[5] = γ_target[1]
    γ_e[9] = γ_target[1]
    ρ = ρ_s_star*φ_nought*exp(γ_e[1] + γ_e[5] + γ_e[9])
    # Depending on whether we consider φ_nought to be the value at zero stress or at p_target, we may need to adjust it
    if φ_adjust
        # In this case, φ_nought is treated as the solid fraction at zero stress, so we need to adjust it to be consistent with p_target
        A_helper = -1/((1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)) - (1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought)))
        B_helper = (1 + (1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought))/((1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)) - (1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought))))
        C_helper = φ_nought/(A_helper*φ_nought + B_helper)
        φ = C_helper*B_helper*exp(B_helper*(γ_e[1] + γ_e[5] + γ_e[9]))/(1 - A_helper*C_helper*exp(B_helper*(γ_e[1] + γ_e[5] + γ_e[9])))
    end
    # Set the initial strain and curvature rates
    γ_t_dot = zeros(Float64, (9, 1))
    κ_t_dot = zeros(Float64, (9, 1))
    # Set the initial stress and couple-stress rates
    τ_dot = zeros(Float64, (9, 1))
    μ_dot = zeros(Float64, (9, 1))
    # Set the initial stress control vector
    stress_control_vector = falses(18)
    # Now specify some common geotechnical loading types
    if load_type == "constant_volume_shear"
        γ_t_dot[2] = γ_t_dot_applied
        γ_t_dot[4] = γ_t_dot_applied
    elseif load_type == "constant_confining_stress_shear"
        stress_control_vector[1] = true
        γ_t_dot[2] = γ_t_dot_applied
        γ_t_dot[4] = γ_t_dot_applied
    elseif load_type == "biaxial"
        stress_control_vector[5] = true
        γ_t_dot[1] = γ_t_dot_applied
    elseif load_type == "drained_triaxial"
        stress_control_vector[5] = true
        stress_control_vector[9] = true
        γ_t_dot[1] = γ_t_dot_applied
    elseif load_type == "undrained_triaxial"
        γ_t_dot[1] = γ_t_dot_applied
        γ_t_dot[5] = -γ_t_dot_applied/2
        γ_t_dot[9] = -γ_t_dot_applied/2
    elseif load_type == "oedometric"
        γ_t_dot[1] = γ_t_dot_applied
    elseif load_type == "volumetric"
        γ_t_dot[1] = γ_t_dot_applied
        γ_t_dot[5] = γ_t_dot_applied
        γ_t_dot[9] = γ_t_dot_applied
    else
        ErrorException("Invalid loading type, please choose from: constant_volume_shear, constant_confining_stress_shear, biaxial, drained_triaxial, undrained_triaxial, oedometric, volumetric")
    end
    return γ_e, κ_e, ρ, φ, B, λ, γ_t_dot, κ_t_dot, τ_dot, μ_dot, stress_control_vector
end


# Write a function that calculates the analytical stress for a given loading type
function σ_analytical(t, load_type, σ_dot, σ_initial)
    σ = zeros(Float64, (18))
    if load_type == "constant_volume_shear" || load_type == "undrained_triaxial" || load_type == "volumetric" || load_type == "oedometric"
        # Fully strain-controlled loading types, so we don't care about the stress rate
    elseif load_type == "constant_confining_stress_shear"
        # Make sure we are always referring back to the original stress
        σ[1] = σ_initial[1] + σ_dot[1]*t
    elseif load_type == "biaxial"
        # Make sure we are always referring back to the original stress
        σ[5] = σ_initial[5] + σ_dot[5]*t
    elseif load_type == "drained_triaxial"
        # Make sure we are always referring back to the original stress
        σ[5] = σ_initial[5] + σ_dot[5]*t
        σ[9] = σ_initial[9] + σ_dot[9]*t
    else
        ErrorException("Invalid loading type, please choose from: constant_volume_shear, constant_confining_stress_shear, biaxial, drained_triaxial, undrained_triaxial, oedometric, volumetric")
    end
    return σ
end


# Write a function that outputs the initial values of all of the variables saved in the equivalenet libplast. The kinetic variables are assumed to already be properly initialised
function libplast_initial_values(kinetic_variables, state_variables)
    # Initialise the libplast equivalent of the kinetic variables vector, which is larger because it stores additional information about the strains and curvatures
    svarsGP_t = zeros(Float64, 211)
    # Read in the kinetic variables to svarsGP_t
    svarsGP_t[1:90] = kinetic_variables
    # Now write in the various additional variables that are not in the kinetic variables but that the libplast tracks, starting with the state variables
    svarsGP_t[91:112] = state_variables[1:22]
    # Now the total strains and curvatures, which will just be the elastic strains at initialisation
    svarsGP_t[113:130] = state_variables[1:18]
    # Plastic strains and curvatures are zero at initialisation so we don't need to touch them. We then systematically get the volumetric strain, deviatoric parts of the strains and curvatures, and the shear strain invariant for each of the elastic, total and plastic parts (noting the plastic parts are zero at initialisation)
    svarsGP_t[149] = ε_v(state_variables)
    svarsGP_t[150:158] = e(state_variables)
    svarsGP_t[159:167] = z(state_variables)
    svarsGP_t[168] = γ_s(kinetic_variables, state_variables)
    svarsGP_t[169] = svarsGP_t[149]
    svarsGP_t[170:178] = e(state_variables)
    svarsGP_t[179:187] = z(state_variables)
    svarsGP_t[188] = γ_s(kinetic_variables, state_variables)
    # We don't need to touch the plastic parts as they are already zero. We then get the tortuosity, the harmonic mean grain size, and the permeability ratio
    svarsGP_t[209] = tortuosity(state_variables)
    svarsGP_t[210] = d_H(state_variables)
    svarsGP_t[211] = permeability_ratio(state_variables)
    # Get the directory where this script file is located and build the absolute path
    script_dir = @__DIR__
    model_root = dirname(script_dir)  # Go up one levels
    save_folder_libplast = joinpath(model_root, "FEM")
    # Now write to a .csv file
    if χ_nought == 0.0 || χ_nought == 0.5 || χ_nought == 1.0
        filename = joinpath(save_folder_libplast, "libplast_initial_values_zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.1f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * ".csv")
    else
        filename = joinpath(save_folder_libplast, "libplast_initial_values_zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.2f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * ".csv")
    end
    open(filename, "w") do file
        # Write the header
        write(file, "svarsGP_t,\n")
        # Write the values
        for value in svarsGP_t
            write(file, "$value,\n")
        end
    end
end


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Get the incremental matrices required for the LSA ---------------------- #
# ----------------------------------------------------------------------------------------------- #


# Pre-allocating version for computing the Jacobian of τ
function dτ!(dτ, state_variables) 
    # Create a function that works with ForwardDiff
    function τ_for_diff(x)
        # Create arrays with the same element type as x (dual numbers)
        dΨ_local = similar(x, 21)
        kinetic_local = similar(x, 90)
        result_local = similar(x, 9)
        
        # Update gradient and kinetic variables
        dΨ!(dΨ_local, x)
        kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Extract the total stress (entries 22:30 in kinetic_variables)
        result_local[:] = kinetic_local[22:30]
        return result_local
    end
    
    # Compute the Jacobian
    ForwardDiff.jacobian!(dτ, τ_for_diff, state_variables)
end


# Compute the Jacobian of μ
function dμ!(dμ, state_variables)
    # Create a function that works with ForwardDiff
    function μ_for_diff(x)
        # Create arrays with the same element type as x (dual numbers)
        dΨ_local = similar(x, 21)
        kinetic_local = similar(x, 90)
        
        # Update gradient and kinetic variables
        dΨ!(dΨ_local, x)
        kinetic_variables!(kinetic_local, dΨ_local, x)
        
        # Return the couple-stress (entries 10:18 in kinetic_variables)
        return kinetic_local[10:18]
    end
    
    # Compute the Jacobian
    ForwardDiff.jacobian!(dμ, μ_for_diff, state_variables)
end


# Create a pre-allocating wrapper function for y
function yfunc_preallocated!(y_val, kinetic_variables, dΨ_val, state_variables)
    # Update gradient and kinetic variables using pre-allocated arrays
    dΨ!(dΨ_val, state_variables)
    kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    
    # Return the yield surface value
    y_val[1] = kinetic_variables[60]
end


# Wrapper for ForwardDiff
function yfunc(state_variables)
    # Create arrays with correct sizes
    dΨ_val = similar(state_variables, 21)
    kinetic_variables = similar(state_variables, 90)
    y_temp = similar(state_variables, 1)
    
    yfunc_preallocated!(y_temp, kinetic_variables, dΨ_val, state_variables)
    return y_temp[1]
end


# Get the gradient
function dy!(dy, state_variables)
    ForwardDiff.gradient!(dy, yfunc, state_variables)
    problem_found = false
    # Now check dy for NaNs or Infs
    for i in 1:length(dy)
        if isnan(dy[i]) || isinf(dy[i])
            # There is a problem with the gradient, so break the loop
            problem_found = true
            break
        end
    end
    # Now, if there is a problem, we use finite differences to get the gradient
    if problem_found
        cache = FiniteDiff.GradientCache(dy, state_variables)
        FiniteDiff.finite_difference_gradient!(dy, yfunc, state_variables, cache)
    end
end


# Get a sequence of helper functions on the way to λ
function λ_den_γ_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂γ*γ_p_bar
    λ_variables[1] = transpose(dy[1:9])*kinetic_variables[82:90]
end


function λ_den_κ_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂κ*κ_p_bar
    λ_variables[2] = transpose(dy[10:18])*kinetic_variables[71:79]
end


function λ_den_φ_part!(λ_variables, kinetic_variables, dy, state_variables)
    # ∂y∂φ*(∂ϕ/dγ*γ_p_bar - γ_p_bar)
    λ_variables[3] = dy[20]*(transpose(state_variables[20]*(1 - kinetic_variables[55])*vectorised_I())*kinetic_variables[82:90] - kinetic_variables[80])
end


function λ_den_B_part!(λ_variables, kinetic_variables, dy)
    # ∂y∂B*B_bar
    λ_variables[4] = dy[21]*kinetic_variables[81]
end


function λ_den!(λ_variables)
    # Sum of the denominator parts (negative for the breakage)
    λ_variables[5] = λ_variables[1] + λ_variables[2] + λ_variables[3] - λ_variables[4]
end


function λ_γ_numerator!(λ_variables, kinetic_variables, dy, state_variables)
    # Given by ∂y∂γ + ∂y∂ρ*∂ρdot∂γdot*I + ∂y∂φdot*∂ϕ̇dot∂γ̇dot. This term will be multiplied with γ̇_dot when forming λ
    λ_variables[6:14] = dy[1:9] + dy[19]*state_variables[19]*vectorised_I() + dy[20]*state_variables[20]*(1 - kinetic_variables[55])[1]*vectorised_I()
end


function λ_κ_numerator!(λ_variables, dy)
    λ_variables[15:23] = dy[10:18]
end


function λ_γ!(λ_variables)
    λ_variables[24:32] = λ_variables[6:14]/λ_variables[5]
end


function λ_κ!(λ_variables)
    λ_variables[33:41] = λ_variables[15:23]/λ_variables[5]
end


# Get λ for the sake of completeness
function λfunc!(λ_variables, γ_t_dot, κ_t_dot)
    λ_variables[42] = transpose(λ_variables[24:32])*γ_t_dot + transpose(λ_variables[33:41])*κ_t_dot
end


# Get a function that updates all of the λs
function λ_variables!(λ_variables, kinetic_variables, dy, state_variables, γ_t_dot, κ_t_dot)
    λ_den_γ_part!(λ_variables, kinetic_variables, dy)
    λ_den_κ_part!(λ_variables, kinetic_variables, dy)
    λ_den_φ_part!(λ_variables, kinetic_variables, dy, state_variables)
    λ_den_B_part!(λ_variables, kinetic_variables, dy)
    λ_den!(λ_variables)
    λ_γ_numerator!(λ_variables, kinetic_variables, dy, state_variables)
    λ_κ_numerator!(λ_variables, dy)
    λ_γ!(λ_variables)
    λ_κ!(λ_variables)
    λfunc!(λ_variables, γ_t_dot, κ_t_dot)
end


# Elastoplastic tangent components
function Eepfunc!(Eep_val, elastic_part, dτ, kinetic_variables, λ_variables, state_variables)
    # First we get the elastic part, which is ∂τ∂γ + ∂τ∂ρ*ρ*I
    elastic_part[:, :] = dτ[:, 1:9] + dτ[:, 19]*transpose(state_variables[19]*vectorised_I())

    # Now if the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[22] > 0.0
        # Elastic part - (∂τ∂γ*γ_p_bar + ∂τ∂κ*κ_p_bar - ∂τ∂B*B_bar)*λ_γ^T
        Eep_val[:, :] = elastic_part - (dτ[:, 1:9]*kinetic_variables[82:90] + dτ[:, 10:18]*kinetic_variables[71:79] - dτ[:, 21]*kinetic_variables[81])*transpose(λ_variables[24:32])
    else
        Eep_val[:, :] = elastic_part
    end
end



function Fepfunc!(Fep_val, elastic_part, dτ, kinetic_variables, λ_variables, state_variables)
    # First we get the elastic part, which is ∂τ∂κ
    elastic_part[:, :] = dτ[:, 10:18]

    # Now if the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[22] > 0.0
        # Elastic part - (∂τ∂γ*γ_p_bar + ∂τ∂κ*κ_p_bar - ∂τ∂B*B_bar)*λ_κ^T
        Fep_val[:, :] = elastic_part - (dτ[:, 1:9]*kinetic_variables[82:90] + dτ[:, 10:18]*kinetic_variables[71:79] - dτ[:, 21]*kinetic_variables[81])*transpose(λ_variables[33:41])
    else
        Fep_val[:, :] = elastic_part
    end
end


function Kepfunc!(Kep_val, elastic_part, dμ, kinetic_variables, λ_variables, state_variables)
    # First we get the elastic part, which is ∂μ∂γ + ∂μ∂ρ*ρ*I
    elastic_part[:, :] = dμ[:, 1:9] + dμ[:, 19]*transpose(state_variables[19]*vectorised_I())

    # Now, if the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[22] > 0.0
        # Elastic part - (∂μ∂γ*γ_p_bar + ∂μ∂κ*κ_p_bar - ∂μ∂B*B_bar)*λ_γ^T
        Kep_val[:, :] = elastic_part - (dμ[:, 1:9]*kinetic_variables[82:90] + dμ[:, 10:18]*kinetic_variables[71:79] - dμ[:, 21]*kinetic_variables[81])*transpose(λ_variables[24:32])
    else
        Kep_val[:, :] = elastic_part
    end
end


function Mepfunc!(Mep_val, elastic_part, dμ, kinetic_variables, λ_variables, state_variables)
    # First we get the elastic part, which is ∂μ∂κ
    elastic_part[:, :] = dμ[:, 10:18]

    # Now, if the plastic multiplier is positive, plasticity is active and we have to take that into account
    if state_variables[22] > 0.0
        # Elastic part - (∂μ∂γ*γ_p_bar + ∂μ∂κ*κ_p_bar - ∂μ∂B*B_bar)*λ_κ^T
        Mep_val[:, :] = elastic_part - (dμ[:, 1:9]*kinetic_variables[82:90] + dμ[:, 10:18]*kinetic_variables[71:79] - dμ[:, 21]*kinetic_variables[81])*transpose(λ_variables[33:41])
    else
        Mep_val[:, :] = elastic_part
    end
end