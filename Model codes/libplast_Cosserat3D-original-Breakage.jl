include("libplast_Cosserat3D-original-Breakage_material-parameters.jl")
#= This file holds the model functions for the original Cosserat Breakage Mechanics material model from the paper "A Cosserat Breakage Mechanics model for brittle granular media" that will be implemented in Numerical Geolab, with the parameters loaded from the file above =#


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


# Set the vector that does transposition of a 9x1 vector as if we had transposed a 3x3 matrix
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Now the constant part of the stiffnesses ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write the unmodified stiffness tensors
Celastic = zeros(Float64, (3, 3, 3, 3))
Delastic = zeros(Float64, (3, 3, 3, 3))
for i = 1:3
    for j = 1:3
        for k = 1:3
            for l = 1:3
                Celastic[i, j, k, l] = (K - 2*G/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G + Gc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G - Gc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic[i, j, k, l] = (L - 2*H/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H + Hc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H - Hc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
            end
        end
    end
end
# Reshape the tensors to be matrices
C_matrix = reshape(Celastic, (9, 9))
D_matrix = reshape(Delastic, (9, 9))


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


# Get τ from the energy potential
function τ!(kinetic_variables, dΨ_val)
    kinetic_variables[1:9] = dΨ_val[1:9]
end


# Get μ from the energy potential
function μ!(kinetic_variables, dΨ_val)
    kinetic_variables[10:18] = dΨ_val[10:18]
end


# Get the breakage energy from the energy potential
function EB!(kinetic_variables, dΨ_val)
    kinetic_variables[19] = -1*dΨ_val[19]
    # Put protection against nonsensical values
    if kinetic_variables[19] < 0.0
        kinetic_variables[19] = 0.0
    elseif kinetic_variables[19] == NaN
        kinetic_variables[19] = 0.0
    end
end


# Get the mean stress
function p!(kinetic_variables)
    kinetic_variables[20] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Get the deviatoric stress
function s!(kinetic_variables)
    kinetic_variables[21:29] = kinetic_variables[1:9] - kinetic_variables[20]*vectorised_I()
end


function μ_p!(kinetic_variables)
    kinetic_variables[30] = (1/3)*(kinetic_variables[10] + kinetic_variables[15] + kinetic_variables[18])
end


function m!(kinetic_variables)
    kinetic_variables[31:39] = kinetic_variables[10:18] - kinetic_variables[30]*vectorised_I()
end


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[40] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[19])
end


function q!(kinetic_variables)
    kinetic_variables[41] = NaNMath.sqrt(h1*dot(kinetic_variables[21:29], kinetic_variables[21:29]) + h2*dot(kinetic_variables[21:29], kinetic_variables[21:29][transpose_9x1]) + (1/kinetic_variables[40]^2)*(h3*dot(kinetic_variables[31:39], kinetic_variables[31:39]) + h4*dot(kinetic_variables[31:39], kinetic_variables[31:39][transpose_9x1])))
end


# Yield surface
function y!(kinetic_variables, state_variables)
    kinetic_variables[42] = (kinetic_variables[19]/Ec)*((1 - state_variables[19])^2) + (kinetic_variables[41]/(M*kinetic_variables[20]))^2 - 1
end


# Plastic strain rate flow rule
function dyΦdτ!(kinetic_variables, state_variables)
    kinetic_variables[43:51] = (2*kinetic_variables[19]*((1 - state_variables[19])^2)*(sind(ω)^2))/(3*kinetic_variables[20]*Ec)*vectorised_I() + (2/((M*kinetic_variables[20])^2))*(h1*kinetic_variables[21:29] + h2*kinetic_variables[21:29][transpose_9x1])
end


# Plastic curvature rate flow rule
function dyΦdμ!(kinetic_variables)
    kinetic_variables[52:60] = (2/((kinetic_variables[40]*(M*kinetic_variables[20]))^2))*(h3*kinetic_variables[31:39] + h4*kinetic_variables[31:39][transpose_9x1])
end


# Breakage rate flow rule
function dyΦdEB!(kinetic_variables, state_variables)
    kinetic_variables[61] = 2*(((1 - state_variables[19])*cosd(ω))^2)/Ec
end


# Write the kinetic variable update function
function new_kinetic_variables!(kinetic_variables, dΨ_val, state_variables)
    # Entries 1:9 are the stress components and entries 10:18 are the couple stress components
    τ!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    # The breakage enery is entry 19
    EB!(kinetic_variables, dΨ_val)
    # The mean stress is entry 20, and the deviatoric stress is entries 21:29
    p!(kinetic_variables)
    s!(kinetic_variables)
    # Similarly, the mean couple-stress is entry 30, and the deviatoric couple-stress is entries 31:39
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    # The internal length scale is entry 40
    l_e!(kinetic_variables, state_variables)
    # The second deviatoric stress invariant is entry 41
    q!(kinetic_variables)
    # Then y is 42
    y!(kinetic_variables, state_variables)
    # Finally, the plastic flow rules are updated, with γ_p_dot in entries 43:51, κ_p_dot in entries 52:60 and B_dot in entry 61.
    dyΦdτ!(kinetic_variables, state_variables)
    dyΦdμ!(kinetic_variables)
    dyΦdEB!(kinetic_variables, state_variables)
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


# ----------------------------------------------------------------------------------------------- #
# ----------------- Now the functions that implement the return mapping ------------------------- #
# ----------------------------------------------------------------------------------------------- #


# Write a function that makes the elastic prediction when all elements are under strain control
function elastic_prediction!(trial_state_variables, kinetic_variables, current_state_variables, Δε_t)
    # Set the initial state to the current state and set λ = 0
    rial_state_variables[1:19] = current_state_variables[1:19]
    trial_state_variables[20] = 0.0
    # Increment the strains and curvatures by the generalised strain rates
    trial_state_variables[1:18] = current_state_variables[1:18] + Δε_t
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
    residual[1:9] = new_state_variables[1:9] - trial_state_variables[1:9] + Δt*new_state_variables[20]*kinetic_variables_from_preallocation[43:51]
    residual[10:18] = new_state_variables[10:18] - trial_state_variables[10:18] + Δt*new_state_variables[20]*kinetic_variables_from_preallocation[52:60]
    # Residual 19 is the breakage index, with a negative sign in front of the plastic flow rules
    residual[19] = new_state_variables[19] - trial_state_variables[19] - Δt*new_state_variables[20]*kinetic_variables_from_preallocation[61]
    # Residual 20 is the yield surface
    residual[20] = kinetic_variables_from_preallocation[42]
    return nothing
end


# Write a function that returns the solution from the fully implicit problem when all elements are under strain control
function implicit_return_map(new_state_variables, dΨ_val, kinetic_variables, trial_state_variables, Δt)
    # Set the initial state to the trial state, but with λ = 1
    new_state_variables[1:19] = trial_state_variables[1:19]
    new_state_variables[20] = 1.0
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
    if kinetic_variables[42] < 0.0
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
        if kinetic_local[42] < 0.0
            return kinetic_local[1:18]
        else
            # Plastic solution with implicit return map
            plastic_solution = implicit_return_map(new_state_local, dΨ_local, kinetic_local, x, Δt)
            # Check success of solution
            if SciMLBase.successful_retcode(plastic_solution)
                new_state_local = plastic_solution.u
                # Update gradient and kinetic variables with converged solution
                dΨ!(dΨ_local, new_state_local)
                new_kinetic_variables!(kinetic_local, dΨ_local, new_state_local)
                return kinetic_local[1:18]
            else
                # If it failed, return the trial state stresses
                return kinetic_local[1:18]
            end
        end
    end

    # Calculate the Jacobian including the implicit return map
    full_derivative_set = ForwardDiff.jacobian(σ_update, trial_state_variables)
    dsdeGP_t[:, :] = full_derivative_set[:, 1:18]
    """WE TRY ADDING A BIT OF ELASTICITY TO THE TANGENT OPERATOR"""
    dsdeGP_t[1:9, 1:9] .+= 0.1*C_matrix
    dsdeGP_t[10:18, 10:18] .+= 0.1*D_matrix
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
    #=println("new_state_variables = $new_state_variables")
    println("kinetic_variables = $kinetic_variables")
    println("C_type_return_val = $C_type_return_val")
    readline()=#
    if C_type_return_val == 0
        # If the return code is good, read the variables back into svarsGP_t
        svarsGP_t[1:61] = kinetic_variables
        # The gradients and kinetic variables are likewise passed
        svarsGP_t[62:81] = new_state_variables
        # The consistent elastoplastic tangent stiffness is calculated using the trial state variables
        consistent_elastoplastic_tangent_operator!(dsdeGP_t, trial_state_variables, dΨ_val, kinetic_variables, new_state_variables, dt)
        # We can also read in the accumulated plastic and total strains, although these variables are not used in the model. We start by adding the total (generalised) strain increment to the total strain
        svarsGP_t[82:99] = svarsGP_t[82:99] + -1*deGP[:]  # The -1 is because the strain increment is tension positive, but the model is compression positive
        # Then, we calculate the accumulated plastic (generalised) strains by subtracting the elastic (generalised) strains from the total accumulated (generalised) strains
        svarsGP_t[100:117] = svarsGP_t[82:99] - svarsGP_t[62:79]
        # Now we can get other quantities of interest, such as the strain invariants. We start with the elastic strains, then total then plastic.
        svarsGP_t[118] = ε_v(svarsGP_t[62:70])
        svarsGP_t[119:127] = e(svarsGP_t[62:70])
        svarsGP_t[128:136] = z(svarsGP_t[62:79])
        svarsGP_t[137] = γ_s(kinetic_variables, svarsGP_t[62:79])
        svarsGP_t[138] = ε_v(svarsGP_t[82:90])
        svarsGP_t[139:147] = e(svarsGP_t[82:90])
        svarsGP_t[148:156] = z(svarsGP_t[82:99])
        svarsGP_t[157] = γ_s(kinetic_variables, svarsGP_t[82:99])
        svarsGP_t[158] = ε_v(svarsGP_t[100:108])
        svarsGP_t[159:167] = e(svarsGP_t[100:108])
        svarsGP_t[168:176] = z(svarsGP_t[100:117])
        svarsGP_t[177] = γ_s(kinetic_variables, svarsGP_t[100:117])
    end
    # The generalised stresses can be straightforwardly taken from the state variables vector, multiplied by -1 to account for the sign convention
    stressGP_t[:] = -1*svarsGP_t[1:18]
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