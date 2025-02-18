#= This file holds the nonlinear model functions for the material model that will be implemented in Numerical Geolab =#


# Include the packages we will need to resolve the system
using LinearAlgebra
using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath


# Include the material parameters. These are written into a separate file by external Python code in Numerical Geolab, and then read in by Julia
include("libplast_Cosserat3D-nonlinear-Breakage_material-parameters.jl")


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
    ε_v = state_variables[3] + state_variables[7] + state_variables[11]
    return ε_v
end


# Potential energy function
function Ψ(state_variables)
    Ψ_val = (state_variables[2]^n_φ)*((state_variables[3] + state_variables[7] + state_variables[11])^n_ε)*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_matrix*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_matrix*state_variables[12:20])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables)
    dΨ_val = ForwardDiff.gradient!(dΨ_val, Ψ, state_variables)
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[1] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[1])
end


# Minimum solid fraction
function φmin!(kinetic_variables, state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[2] = 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
end


# Maximum solid fraction
function φMax!(kinetic_variables, state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[3] = 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
end


# Relative solid fraction
function χ!(kinetic_variables, state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[1] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        kinetic_variables[4] = 1
    else
        kinetic_variables[4] = (state_variables[2] - kinetic_variables[2])/(kinetic_variables[3] - kinetic_variables[2])
    end
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[5] = -1*dΨ_val[1]
    # Put protection against nonsensical values
    if kinetic_variables[5] < 0.0
        kinetic_variables[5] = 0.0
    elseif kinetic_variables[5] == NaN
        kinetic_variables[5] = 0.0
    end
end


# Get τ from the energy potential
function τ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[6:14] = dΨ_val[3:11] + state_variables[2]*(1 - kinetic_variables[4])*dΨ_val[2]*vectorised_I()
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[15:23] = dΨ_val[12:20]
end


function p!(kinetic_variables)
    kinetic_variables[24] = (1/3)*(kinetic_variables[6] + kinetic_variables[10] + kinetic_variables[14])
end


function s!(kinetic_variables)
    kinetic_variables[25:33] = kinetic_variables[6:14] - kinetic_variables[24]*vectorised_I()
end


function μ_p!(kinetic_variables)
    kinetic_variables[34] = (1/3)*(kinetic_variables[15] + kinetic_variables[19] + kinetic_variables[23])
end


function m!(kinetic_variables)
    kinetic_variables[35:43] = kinetic_variables[15:23] - kinetic_variables[34]*vectorised_I()
end


function q!(kinetic_variables)
    kinetic_variables[44] = NaNMath.sqrt(h1*dot(kinetic_variables[25:33], kinetic_variables[25:33]) + h2*dot(kinetic_variables[25:33], kinetic_variables[25:33][transpose_9x1]) + (1/kinetic_variables[1]^2)*(h3*dot(kinetic_variables[35:43], kinetic_variables[35:43]) + h4*dot(kinetic_variables[35:43], kinetic_variables[35:43][transpose_9x1])))
end


# Define some functions that will be used in the fully implicit return map
function F!(kinetic_variables, state_variables)
    # Protect from nonsenical B values
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    kinetic_variables[45] = NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1]) - ζ*kinetic_variables[4]
end


function y!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[46] = kinetic_variables[45]^2 + ((kinetic_variables[5]/Ec)*((1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])^2 - 2*kinetic_variables[45]*NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])*(sin(kinetic_variables[47])^2) + (kinetic_variables[44]/(M*kinetic_variables[24]))^2 - 1
end


function ω!(kinetic_variables, state_variables)
    kinetic_variables[47] = (π/2)*(1 - kinetic_variables[4]*Heaviside(F!(kinetic_variables, state_variables)))
end


function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[48] = Mac(kinetic_variables[45])*(2*(1 - state_variables[1])/NaNMath.sqrt(kinetic_variables[5]*Ec))*(cos(kinetic_variables[47])^2)
end


function dyΦdτ!(kinetic_variables, dΨ_val, state_variables)
    kinetic_variables[49:57] = (kinetic_variables[45] - NaNMath.sqrt(kinetic_variables[5]/Ec)*(1 - state_variables[1])*(state_variables[2]/kinetic_variables[24])*dΨ_val[2])*(2*(1 - state_variables[1])/(3*kinetic_variables[24]))*NaNMath.sqrt(kinetic_variables[5]/Ec)*(sin(kinetic_variables[47])^2)*vectorised_I() + (2/((M*kinetic_variables[24])^2))*(h1*kinetic_variables[25:33] + h2*kinetic_variables[25:33][transpose_9x1])
end


function dyΦdμ!(kinetic_variables)
    kinetic_variables[58:66] = (2/((kinetic_variables[1]*M*kinetic_variables[24])^2))*(h3*kinetic_variables[35:43] + h4*kinetic_variables[35:43][transpose_9x1])
end


function volumetric_part_of_plastic_flow!(kinetic_variables)
    kinetic_variables[67] = kinetic_variables[49] + kinetic_variables[53] + kinetic_variables[57]
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # We start by updating the internal length scale, the minimum and maximum solid fractions, and the relative solid fraction
    l_e!(kinetic_variables, state_variables)
    φmin!(kinetic_variables, state_variables)
    φMax!(kinetic_variables, state_variables)
    χ!(kinetic_variables, state_variables)
    # Entry 5 is the breakage energy, entries 6:15 are the stress components and entries 16:23 are the couple stress components
    EB!(kinetic_variables, dΨ_val)
    τ!(kinetic_variables, dΨ_val, state_variables)
    μ!(kinetic_variables, dΨ_val)
    # Then, the mean stress is entry 24, and the deviatoric stress is entries 25:33
    p!(kinetic_variables)
    s!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 34, and the deviatoric couple-stress is entries 35:43
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The second deviatoric stress invariant is entry 44
    q!(kinetic_variables)
    # Then, F, y and ω are entries 45, 46 and 47, respectively
    F!(kinetic_variables, state_variables)
    y!(kinetic_variables, dΨ_val, state_variables)
    ω!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with B_dot in entry 48, γ_p_dot in entries 49:57 and κ_p_dot in entries 58:66. The volumetric part of γ_p_dot is in entry 67
    dyΦdEB!(kinetic_variables, state_variables)
    dyΦdτ!(kinetic_variables, dΨ_val, state_variables)
    dyΦdμ!(kinetic_variables)
    volumetric_part_of_plastic_flow!(kinetic_variables)
end


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction!(trial_state_variables, kinetic_variables, current_state, Δε_t)
    # Set the initial state to the current state and set λ = 0
    trial_state_variables[1:20] = current_state[1:20]
    trial_state_variables[21] = 0.0
    # Increment the strains and curvatures by the strain rates
    trial_state_variables[3:20] = current_state[3:20] + Δε_t
    # If the increment of volumetric strain is (numerically very close to) zero, then the solid fraction is constant
    if abs(Δε_t[1] + Δε_t[5] + Δε_t[9]) <= ABSTOL
        trial_state_variables[2] = current_state[2]
    else
        # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution (positive root of the quadratic equation)
        a = Δε_t[1] + Δε_t[5] + Δε_t[9]
        b = (1 - (Δε_t[1] + Δε_t[5] + Δε_t[9]))*kinetic_variables[3] - kinetic_variables[4]
        c = -1*(kinetic_variables[3] - kinetic_variables[4])*current_state[2]
        trial_state_variables[2] = (-1*b + NaNMath.sqrt(b^2 - 4*a*c))/(2*a)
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
    # Calculate the residual of the fully implicit problem using the trial state
    residual[1] = new_state_variables[1] - trial_state_variables[1] - Δt*new_state_variables[21]*kinetic_variables_from_preallocation[48]
    residual[2] = new_state_variables[2] - trial_state_variables[2] - Δt*new_state_variables[21]*new_state_variables[2]*kinetic_variables_from_preallocation[4]*kinetic_variables_from_preallocation[67]
    residual[3:11] = new_state_variables[3:11] - trial_state_variables[3:11] + Δt*new_state_variables[21]*kinetic_variables_from_preallocation[49:57]
    residual[12:20] = new_state_variables[12:20] - trial_state_variables[12:20] + Δt*new_state_variables[21]*kinetic_variables_from_preallocation[58:66]
    residual[21] = kinetic_variables_from_preallocation[46]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all elements are under strain control
function implicit_return_map(new_state_variables, dΨ_val, kinetic_variables, trial_state, Δt)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:20] = trial_state[1:20]
    new_state_variables[21] = 1.0
    prob = NonlinearProblem(inplace_implicit_return_map_residual!, new_state_variables, (DiffCache(dΨ_val), DiffCache(kinetic_variables), trial_state, Δt))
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
    if kinetic_variables[46] < 0.0
        # If the yield surface is negative, we can return the trial state as the new state
        new_state_variables[:] = trial_state_variables[:]
    else
        # If the yield surface is positive, we need to run the fully implicit return map
        plastic_solution = implicit_return_map(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, Δt)
        # Provided the retcode is good, we take these values as the new state
        if SciMLBase.successful_retcode(plastic_solution.retcode)
            new_state_variables = plastic_solution.u
            C_type_return_val = 0
        else
            C_type_return_val = 1
        end
    end
    return new_state_variables, C_type_return_val
end


# ----------------------------------------------------------------------------------------------- #
# --- Now the functions for the continuum elastoplastic tangent operator (for the time being) --- #
# ----------------------------------------------------------------------------------------------- #


# Get an allocating version of dΨ
function dΨ(state_variables)
    dΨ_val = ForwardDiff.gradient(Ψ, state_variables)
    return dΨ_val
end


# Get an allocating version of d²Ψ
function d²Ψ(state_variables)
    d²Ψ_val = ForwardDiff.hessian(Ψ, state_variables)
    return d²Ψ_val
end


# Similarly, allocating versions of φmin, φmax, χ and l_e
function φmin(state_variables)
    φmin_val = 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
    return φmin_val
end


function φmax(state_variables)
    φmax_val = 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
    return φmax_val
end


function χ(state_variables)
    χ_val = (state_variables[2] - φmin(state_variables))/(φmax(state_variables) - φmin(state_variables))
    return χ_val
end


function l_e(state_variables)
    l_e_val = dmax*sqrt(1 - θ_κ*state_variables[1])
    return l_e_val
end


# Differentiate χ with respect to the state variables
function dχ(state_variables)
    dχ_val = ForwardDiff.gradient(χ, state_variables)
    return dχ_val
end


# Get the breakage energy
function EBfunc(state_variables)
    EB_val = -1*dΨ(state_variables)[1]
    return EB_val
end


# Get the stress
function τfunc(state_variables)
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ(state_variables))*dΨ(state_variables)[2]*vectorised_I()
    return τ_val
end


# Mean stress
function pfunc(state_variables)
    p_val = (τfunc(state_variables)[1] + τfunc(state_variables)[5] + τfunc(state_variables)[9])/3
    return p_val
end


# Deviatoric stress
function sfunc(state_variables)
    sfunc_val = τfunc(state_variables) - pfunc(state_variables)*vectorised_I()
    return sfunc_val
end


# Couple stress
function μfunc(state_variables)
    μ_val = dΨ(state_variables)[12:20]
    return μ_val
end


# Mean couple stress
function μpfunc(state_variables)
    μp_val = (μfunc(state_variables)[1] + μfunc(state_variables)[5] + μfunc(state_variables)[9])/3
    return μp_val
end


# Deviatoric couple stress
function mfunc(state_variables)
    mfunc_val = μfunc(state_variables) - μpfunc(state_variables)*vectorised_I()
    return mfunc_val
end


# Deviatoric stress invariant
function qfunc(state_variables)
    q_val = sqrt(h1*dot(sfunc(state_variables), sfunc(state_variables)) + h2*dot(sfunc(state_variables), sfunc(state_variables)[transpose_9x1]) + (1/(l_e(state_variables)^2))*(h3*dot(mfunc(state_variables), mfunc(state_variables)) + h4*dot(mfunc(state_variables), mfunc(state_variables)[transpose_9x1])))
    return q_val
end


# F function
function Ffunc(state_variables)
    F_val = (sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables))
    return F_val
end


# ω function
function ωfunc(state_variables)
    ωfunc_val = (π/2)*(1 - χ(state_variables)*Heaviside(Ffunc(state_variables)))
    return ωfunc_val
end


# Yield function
function yfunc(state_variables)
    yfunc_val = (Ffunc(state_variables)^2) + ((EBfunc(state_variables)/Ec)*((1 - state_variables[1])*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2])^2 - 2*Ffunc(state_variables)*sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2]))*(sin(ωfunc(state_variables))^2) + ((qfunc(state_variables)/(M*pfunc(state_variables)))^2) - 1
    return yfunc_val
end


# Now, differentiate the stress with respect to the state variables
function dτ(state_variables)
    dτ_val = ForwardDiff.jacobian(τfunc, state_variables)
    return dτ_val
end


# Now write some helper functions to make our life easier that follow directly from the autoderivatives
function dτdB(state_variables)
    dτdB_val = dτ(state_variables)[:, 1]
    return dτdB_val
end


function dτdφ(state_variables)
    dτdφ_val = dτ(state_variables)[:, 2]
    return dτdφ_val
end


function dτdγ(state_variables)
    dτdγ_val = dτ(state_variables)[:, 3:11]
    return dτdγ_val
end


function dτdκ(state_variables)
    dτdκ_val = dτ(state_variables)[:, 12:20]
    return dτdκ_val
end


function dμdB(state_variables)
    dμdB_val = d²Ψ(state_variables)[12:20, 1]
    return dμdB_val
end


function dμdφ(state_variables)
    dμdφ_val = d²Ψ(state_variables)[12:20, 2]
    return dμdφ_val
end


function dμdγ(state_variables)
    dμdγ_val = d²Ψ(state_variables)[12:20, 3:11]
    return dμdγ_val
end


function dμdκ(state_variables)
    dμdκ_val = d²Ψ(state_variables)[12:20, 12:20]
    return dμdκ_val
end


# Get the derivatives of y with respect to the state variables
function dy(state_variables)
    dy_val = ForwardDiff.gradient(yfunc, state_variables)
    return dy_val
end


# Get the terms that act on the solid fraction rates
function dφedotdεvedot(state_variables)
    dφedotdεvedot = state_variables[2]*(1 - χ(state_variables))
    return dφedotdεvedot
end


function dεvedotdγedot(state_variables)
    dεvedotdγedot_val = vectorised_I()
    return dεvedotdγedot_val
end


function dφpdotdεvpdot(state_variables)
    dφpdotdεvpdot = state_variables[2]
    return dφpdotdεvpdot
end


function dεvpdotdγpdot(state_variables)
    dεvpdotdγpdot_val = vectorised_I()
    return dεvpdotdγpdot_val
end


# Get the (non λ) parts of the flow rules
function dyΦdEBfunc(state_variables)
    dyΦdEBfunc_val = Mac(Ffunc(state_variables))*((2*(1 - state_variables[1])/(sqrt(EBfunc(state_variables)*Ec))))*cos(ωfunc(state_variables))^2
    return dyΦdEBfunc_val
end


function dyΦdτfunc(state_variables)
    dyΦdτfunc_val = (Ffunc(state_variables) - sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1])*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2])*((2*(1 - state_variables[1]))/(3*pfunc(state_variables)))*sqrt(EBfunc(state_variables)/Ec)*(sin(ωfunc(state_variables))^2)*vectorised_I() + (2/((M*pfunc(state_variables))^2))*(h1*sfunc(state_variables) + h2*sfunc(state_variables)[transpose_9x1])
    return dyΦdτfunc_val
end


function dyΦdμfunc(state_variables)
    dyΦdμfunc_val = (2/((l_e(state_variables)*M*pfunc(state_variables))^2))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
    return dyΦdμfunc_val
end


# Now write the helper functions we need to get the expression for λ
function λ_den_γ_part(state_variables)
    λ_den_γ_val = transpose(dy(state_variables)[3:11])*dyΦdτfunc(state_variables)
    return λ_den_γ_val
end


function λ_den_κ_part(state_variables)
    λ_den_κ_val = transpose(dy(state_variables)[12:20])*dyΦdμfunc(state_variables)
    return λ_den_κ_val
end


function λ_den_φ_part(state_variables)
    λ_den_φ_val = dy(state_variables)[2]*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables))*dyΦdτfunc(state_variables)
    return λ_den_φ_val
end


function λ_den_B_part(state_variables)
    λ_den_B_val = dy(state_variables)[1]*dyΦdEBfunc(state_variables)
    return λ_den_B_val
end


function λ_den(state_variables)
    λ_den_val = λ_den_γ_part(state_variables) + λ_den_κ_part(state_variables) + λ_den_φ_part(state_variables) - λ_den_B_part(state_variables)
    return λ_den_val
end


function λ_γ_numerator(state_variables)
    λ_γ_val = dy(state_variables)[3:11] + dy(state_variables)[2]*dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables)
    return λ_γ_val
end


function λ_κ_numerator(state_variables)
    λ_κ_val = dy(state_variables)[12:20]
    return λ_κ_val
end


function λ_γ(state_variables)
    λ_γ_val = λ_γ_numerator(state_variables)/λ_den(state_variables)
    return λ_γ_val
end


function λ_κ(state_variables)
    λ_κ_val = λ_κ_numerator(state_variables)/λ_den(state_variables)
    return λ_κ_val
end


# We write some functions giving us the components of the (continuum for the time being) elastoplastic tangent stiffness
function Eepfunc(state_variables)
    elastic_part = dτdγ(state_variables) + dτdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables))
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Eep_val = elastic_part - ((dτdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dτdγ(state_variables))*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Eep_val = elastic_part
    end
    return Eep_val
end


function Fepfunc(state_variables)
    elastic_part = dτdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Fep_val = elastic_part - (dτdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables))*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Fep_val = elastic_part
    end
    return Fep_val
end


function Kepfunc(state_variables)
    elastic_part = dμdγ(state_variables) + dμdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables))
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Kep_val = elastic_part - ((dμdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dμdγ(state_variables))*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Kep_val = elastic_part
    end
    return Kep_val
end


function Mepfunc(state_variables)
    elastic_part = dμdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Mep_val = elastic_part - ((dμdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dμdγ(state_variables))*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Mep_val = elastic_part
    end
    return Mep_val
end


# Use the above functions to write the function that returns the elastoplastic tangent stiffness
function dsdefunc!(dsdeGP_t, state_variables)
    dsdeGP_t[1:9, 1:9] = Eepfunc(state_variables)
    dsdeGP_t[1:9, 10:18] = Fepfunc(state_variables)
    dsdeGP_t[10:18, 1:9] = Kepfunc(state_variables)
    dsdeGP_t[10:18, 10:18] = Mepfunc(state_variables)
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
        if kinetic_local[46] < 0.0
            return kinetic_local[6:23]
        else
            # Plastic solution with implicit return map
            plastic_solution = implicit_return_map(new_state_local, dΨ_local, kinetic_local, x, Δt)
            # Check success of solution
            if SciMLBase.successful_retcode(plastic_solution)
                new_state_local = plastic_solution.u
                # Update gradient and kinetic variables with converged solution
                dΨ!(dΨ_local, new_state_local)
                new_kinetic_variables!(kinetic_local, dΨ_local, new_state_local)
                return kinetic_local[6:23]
            else
                return fill(convert(eltype(x), Inf), 18)
            end
        end
    end

    # Calculate the Jacobian including the implicit return map
    full_derivative_set = ForwardDiff.jacobian(σ_update, trial_state_variables)
    dsdeGP_t[:, :] = full_derivative_set[:, 3:20]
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
    new_state_variables = svarsGP_t[1:21]
    current_state_variables = svarsGP_t[22:42]
    trial_state_variables = svarsGP_t[43:63]
    dΨ_val = svarsGP_t[64:84]
    kinetic_variables = svarsGP_t[85:151]
    # Update the various quantities of interest with respect to the current variables to ensure that they start at the right values
    dΨ!(dΨ_val, current_state_variables)
    new_kinetic_variables!(kinetic_variables, dΨ_val, current_state_variables)
    # Because the deGP given by Numerical Geolab is tension positive, but the material model is compression postive, we multiply by -1 when we pass the argument into the one_step_predictor_corrector function
    new_state_variables, C_type_return_val = one_step_predictor_corrector(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, -1*deGP, dt, C_type_return_val)
    if C_type_return_val == 0
        # If the return code is good, read the variables back into svarsGP_t
        svarsGP_t[1:21] = new_state_variables[:]
        # The gradients and kinetic variables are likewise passed
        svarsGP_t[64:84] = dΨ_val
        svarsGP_t[85:151] = kinetic_variables
        # The consistent elastoplastic tangent stiffness is calculated using the trial state var
        consistent_elastoplastic_tangent_operator!(dsdeGP_t, trial_state_variables, dΨ_val, kinetic_variables, new_state_variables, dt)
        # The current values of the true thermodynamic state variables are updated to the new values. Even in the case where one of the other Gauss points doesn't converge, this will not pose any problems, as Numerical Geolab actually makes a copy of the state variables, passes this copy to the material model, and only updates the true state variables if the return code is good for all Gauss points
        svarsGP_t[22:42] = svarsGP_t[1:21]
        # We can also read in the accumulated plastic and total strains, although these variaables are not used in the model. We start by adding the total (generalised) strain increment to the total strain
        svarsGP_t[152:169] = svarsGP_t[152:169] + -1*deGP[:]  # The -1 is because the strain increment is tension positive, but the model is compression positive
        # Then, we calculate the accumulated plastic (generalised) strains by subtracting the elastic (generalised) strains from the total accumulated (generalised) strains
        svarsGP_t[170:187] = svarsGP_t[152:169] - svarsGP_t[3:20]
    end
    # The generalised stresses can be straightforwardly taken from the state variables vector, multiplied by -1 to account for the sign convention
    stressGP_t[:] = -1*svarsGP_t[90:107]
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
        # This is the 1D shear plasticity model where quantities can vary in the x1 direction only, and only ω3 is non-zero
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
    else
        # If the material model is not recognised, return a bad return code and raise an exception
        C_type_return_val = 1
        throw(ArgumentError("The material model with ID $umat_id is not recognised"))
    end
    return C_type_return_val
end