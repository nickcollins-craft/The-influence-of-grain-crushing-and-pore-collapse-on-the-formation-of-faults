using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt


# Specify the density parameters
const ρ_s_star::Float64 = 2.01*(10^(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.

const n_ρ::Float64 = 3.0  # Index of nonlinearity in the solid fraction.
# Set the quantities we require to calculate the minimum and maximum solid fractions
const α_upper::Float64 = 0.2  # Leading term for the upper bound of the solid fraction. My estimate based on Klein et al. (2001) reported porosity values
const α_lower::Float64 = 0.25  # Leading term for the lower bound of the solid fraction.  My estimate based on Klein et al. (2001) and Noël et al. (2021) reported porosity values
const u_index::Float64 = 0.12  # Index for the upper bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.
const l_index::Float64 = 0.16  # Index for the lower bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.
const h1::Float64 = 6/5.  # First 3D Cosserat kinematic model parameter
const h2::Float64 = 3/10.  # Second 3D Cosserat kinematic model parameter
const h3::Float64 = 6/5.  # Third 3D Cosserat kinematic model parameter
const h4::Float64 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
const dmin::Float64 = 0.001  # Minimum grain size, following arguments from Kendall (1978) and Buscanera & Einav (2012)
const α::Float64 = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution. Value chosen in line with Sammis et al. (1986, 1987) and Sammis & Biegel (1989)
const dmax::Float64 = 0.5 
const θ_γ::Float64 = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias

# Specify the initial solid fraction
φ_nought = 0.76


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


# ----------------------------------------------------------------------------------------------- #
# ---------------------- Now the constant part of the stiffnesses ------------------------------- #
# ----------------------------------------------------------------------------------------------- #


function stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    L_bar = 0.00001
    Gc_bar = G_bar/2
    H_bar = G_bar/h3
    Hc_bar = G_bar/h3
    for l in 1:3
        for k in 1:3
            for j in 1:3
                for i in 1:3
                    C_true[i, j, k, l] = ((2*K_bar/((n_ε + 1)*(n_ε + 2))) - 2*G_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_bar + Gc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_bar - Gc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                    D_true[i, j, k, l] = ((2*L_bar/((n_ε + 1)*(n_ε + 2))) - 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                end
            end
        end
    end
end



# ----------------------------------------------------------------------------------------------- #
# ------------------- Now the very basic functions that act on the state ------------------------ #
# ----------------------------------------------------------------------------------------------- #


# Volumetric strain function
function ε_v_e(state_variables)
    ε_v = state_variables[1] + state_variables[5] + state_variables[9]
    return ε_v
end


# Potential energy function
function Ψ(state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the stiffness tensors
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    C_matrix = reshape(C_true, 9, 9)
    D_matrix = reshape(D_true, 9, 9)
    Ψ_val = ((state_variables[19]/ρ_s_star)^n_ρ)*(ε_v_e(state_variables)^n_ε)*(0.5*(1 - θ_γ*state_variables[21])*transpose(state_variables[1:9])*C_matrix*state_variables[1:9] + 0.5*(1 - θ_κ*state_variables[21])*(dmax^2)*transpose(state_variables[10:18])*D_matrix*state_variables[10:18])
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Build a 1-argument function that captures the extra pareameters
    f = x -> Ψ(x, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the gradient of the potential energy function
    ForwardDiff.gradient!(dΨ_val, f, state_variables)
    return dΨ_val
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
function p_t!(kinetic_variables, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    kinetic_variables[20] = state_variables[19]*kinetic_variables[19] - Ψ(state_variables, C_true, D_true, K_bar, G_bar, n_ε)
end


# Get the total stress
function τ!(kinetic_variables)
    kinetic_variables[21:29] = kinetic_variables[1:9] + kinetic_variables[20]*vectorised_I()
end


# Now, the apparent stiffness tensor will be the derivative of the total stress with respect to the strains
function C_apparent!(C_apparent_matrix, state_variables_eval_point::AbstractVector, kinetic_variables_template::AbstractVector, dΨ_val_template::AbstractVector, C_true::AbstractArray, D_true::AbstractArray, K_bar::Float64, G_bar::Float64, n_ε::Float64)

    # This inner function calculates total stress based on input strains.
    # It uses other components of state_variables from state_variables_eval_point (e.g., curvatures, B parameter)
    # and the material/model parameters (C_true, D_true, etc.).
    function calculate_total_stress_from_strains(current_strains::AbstractVector) # current_strains are Dual when called by ForwardDiff
        # T_dual is the element type of current_strains (e.g., ForwardDiff.Dual{Tag, Float64, N})
        T_dual = eltype(current_strains)

        # Create s_vars_ad: a version of state_variables_eval_point suitable for AD.
        # Initialize with values from state_variables_eval_point, converted to T_dual.
        # Float64 values become Duals with zero partial derivatives.
        s_vars_ad = Vector{T_dual}(undef, length(state_variables_eval_point))
        for i in eachindex(state_variables_eval_point)
            s_vars_ad[i] = T_dual(state_variables_eval_point[i]) # Convert Float64 to T_dual
        end
        
        # Overwrite the strain components with the input `current_strains`
        # (which are already T_dual with appropriate partial derivatives)
        s_vars_ad[1:9] = current_strains

        # Update density, which now also becomes a T_dual quantity
        # Ensure ε_v_e is used correctly or expand its calculation here for clarity with T_dual types
        current_vol_strain_ad = s_vars_ad[1] + s_vars_ad[5] + s_vars_ad[9] # This will be T_dual
        s_vars_ad[19] = ρ_s_star * exp(current_vol_strain_ad) # s_vars_ad[19] is now T_dual
        
        # Allocate local arrays for intermediate calculations using T_dual
        # The size is taken from the templates, but the element type must be T_dual.
        local_dΨ_val = Vector{T_dual}(undef, length(dΨ_val_template))
        local_kinetic_variables = Vector{T_dual}(undef, length(kinetic_variables_template))
        # Alternatively, using zeros:
        # local_dΨ_val = zeros(T_dual, length(dΨ_val_template))
        # local_kinetic_variables = zeros(T_dual, length(kinetic_variables_template))

        # Recalculate dependencies for total stress:
        # All functions called here (dΨ!, τ_e!, etc.) must be AD-compatible,
        # meaning they can handle T_dual inputs and produce T_dual outputs where appropriate.
        # dΨ! will fill local_dΨ_val with T_dual results.
        dΨ!(local_dΨ_val, s_vars_ad, C_true, D_true, K_bar, G_bar, n_ε)
        
        # Subsequent functions use local_dΨ_val (T_dual) and s_vars_ad (T_dual)
        # and will fill local_kinetic_variables with T_dual results.
        τ_e!(local_kinetic_variables, local_dΨ_val)
        μ!(local_kinetic_variables, local_dΨ_val)
        η!(local_kinetic_variables, local_dΨ_val)
        p_t!(local_kinetic_variables, s_vars_ad, C_true, D_true, K_bar, G_bar, n_ε)
        τ!(local_kinetic_variables)
        
        # Return the relevant slice of local_kinetic_variables. This will be a Vector{T_dual}.
        # ForwardDiff.jacobian! will correctly extract the partials from these Dual numbers.
        return local_kinetic_variables[21:29]
    end

    # Input strains for differentiation are taken from the evaluation point (these are Float64)
    initial_strains = state_variables_eval_point[1:9]

    # Compute the Jacobian of calculate_total_stress_from_strains w.r.t. initial_strains
    # C_apparent_matrix should be an array of Float64, as it stores the resulting Jacobian values.
    ForwardDiff.jacobian!(C_apparent_matrix, calculate_total_stress_from_strains, initial_strains)
end


# Get the limit solid fractions
function φ_min!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    kinetic_variables[30] = 1 - α_lower*((1 - state_variables[21])^l_index)*exp(-l_index*state_variables[21])
end


function φ_max!(kinetic_variables, state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 1.0
    end
    kinetic_variables[31] = α_upper*((1 - state_variables[21])^u_index)*exp(-u_index*state_variables[21])
end


# Write an update function that updates the kinetic variables in place
function update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the potential energy gradient
    dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the stress
    τ_e!(kinetic_variables, dΨ_val)
    # Get the shear modulus
    μ!(kinetic_variables, dΨ_val)
    # Get the density
    η!(kinetic_variables, dΨ_val)
    # Get the thermodynamic pressure
    p_t!(kinetic_variables, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the total stress
    τ!(kinetic_variables)
    # Get the apparent stiffness tensor
    C_apparent!(C_apparent, state_variables, kinetic_variables, dΨ_val, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the solid fraction
    φ_min!(kinetic_variables, state_variables)
    φ_max!(kinetic_variables, state_variables)
end


# Write a function that optimises the state variables to get a total mean stress that matches the reported stress
function state_variables_objective_function(x, grad, (kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, K_bar, G_bar, n_ε, p_target))
    if length(grad) > 0
        grad[:] = 0.0
    end
    opt_val = 0.0
    # We only need to optimise the 1 strain, everything else follows
    state_variables[1] = x[1]
    state_variables[5] = x[1]
    state_variables[9] = x[1]
    # Update the density
    state_variables[19] = ρ_s_star*exp(state_variables[1] + state_variables[5] + state_variables[9])
    # Update the solid fraction
    φ_min!(kinetic_variables, state_variables)
    φ_max!(kinetic_variables, state_variables)
    # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution of the Bernoulli differntial equation
    A_helper = -1/(kinetic_variables[31] - kinetic_variables[30])
    B_helper = (1 + kinetic_variables[30]/(kinetic_variables[31] - kinetic_variables[30]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[30]
        state_variables[20] = kinetic_variables[30]
    elseif state_variables[20] > kinetic_variables[31]
        state_variables[20] = kinetic_variables[31]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    # Get the stiffness tensors
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    # Update the kinetic variables
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the mean stress
    p_val = (1/3)*(kinetic_variables[21] + kinetic_variables[25] + kinetic_variables[29])
    # Get the objective function value
    opt_val = (p_val - p_target)^2
    return opt_val
end


# Write a function that uses the optimisation to get the state variables that match the reported stress
function optimise_state_variables!(state_variables, kinetic_variables, dΨ_val, C_apparent, C_true, D_true, K_bar, G_bar, n_ε, p_target)
    # Set the initial guess
    x0 = [0.0001]
    # Set the lower and upper bounds
    lower_bound = [0.0]
    upper_bound = [0.05]
    # Set the optimisation algorithm
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the stopping criteria
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    opt.lower_bounds = lower_bound
    opt.upper_bounds = upper_bound
    opt.min_objective = (x, grad) -> state_variables_objective_function(x, grad, (kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, K_bar, G_bar, n_ε, p_target))
    # Run the optimisation
    (minf, x_opt) = NLopt.optimize(opt, x0)
    # Update the state variables with the optimised values
    state_variables[1] = x_opt[1]
    state_variables[5] = x_opt[1]
    state_variables[9] = x_opt[1]
    # Update the density
    state_variables[19] = ρ_s_star*exp(state_variables[1] + state_variables[5] + state_variables[9])
    # Update the solid fraction
    φ_min!(kinetic_variables, state_variables)
    φ_max!(kinetic_variables, state_variables)
    # If the increment of volumetric strain is non-zero, we can update the solid fraction using an analytical solution of the Bernoulli differntial equation
    A_helper = -1/(kinetic_variables[31] - kinetic_variables[30])
    B_helper = (1 + kinetic_variables[30]/(kinetic_variables[31] - kinetic_variables[30]))
    C_helper = φ_nought/(A_helper*φ_nought + B_helper)
    state_variables[20] = C_helper*B_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9]))/(1 - A_helper*C_helper*exp(B_helper*(state_variables[1] + state_variables[5] + state_variables[9])))
    # Protect against nonsensical values
    if state_variables[20] < kinetic_variables[30]
        state_variables[20] = kinetic_variables[30]
    elseif state_variables[20] > kinetic_variables[31]  
        state_variables[20] = kinetic_variables[31]
    elseif isnan(state_variables[20])
        state_variables[20] = φ_nought
    end
    # Make sure B is set to 0
    state_variables[21] = 0.0
end


# Now write an objective function for the optimisation
function stiffness_objective_function(x, grad, (kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, C_list, p_list))
    if length(grad) > 0
        grad[:] = 0.0
    end
    # Unpack the variables
    K_bar = x[1]
    G_bar = x[2]
    n_ε = x[3]
    opt_val = 0.0
    # Get the stiffness tensors
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    println("K_bar = ", K_bar, " G_bar = ", G_bar, " n_ε = ", n_ε)
    # Loop over the reported values and get the associated state variables
    for i in eachindex(p_list)
        # Get the state variables that correspond to the reported pressure
        optimise_state_variables!(state_variables, kinetic_variables, dΨ_val, C_apparent, C_true, D_true, K_bar, G_bar, n_ε, p_list[i])
        println("p_list[i] = ", p_list[i])
        println("state_variables = ", state_variables)
        # Update the kinetic variables
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, K_bar, G_bar, n_ε)
        # Now the norm of the difference between the reported and calculated stiffnesses
        matrix_norm = norm(C_apparent - C_list[:, :, i])
        # Get the objective function value
        opt_val += matrix_norm
        println("matrix_norm = ", matrix_norm)
        readline()
    end
    # Return the objective function value
    return opt_val
end


# Write a function that uses the optimisation to get the set of stiffness parameters that match the reported stiffnesses
function optimise_stiffness(kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, C_list, p_list)
    # Set the initial guess
    x0 = [1E8, 1E8, 0.5]
    # Set the lower and upper bounds
    lower_bound = [1E7, 1E7, 0.0]
    upper_bound = [1E9, 1E9, 1.0]
    # Set the optimisation algorithm
    opt = Opt(:LN_NELDERMEAD, 3)
    opt.lower_bounds = lower_bound
    opt.upper_bounds = upper_bound
    opt.min_objective = (x, grad) -> stiffness_objective_function(x, grad, (kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, C_list, p_list))
    # Set the stopping criteria
    opt.ftol_abs = 1e-8
    # Run the optimisation
    (minf, minx, ret) = optimize(opt, x0)
    # Check the return value
    println("minf = ", minf)
    println("minx = ", minx)
    println("ret = ", ret)
    readline()
    return minx
end

# Run the optimisation
state_variables = zeros(Float64, 21)
dΨ_val = zeros(Float64, 21)
kinetic_variables = zeros(Float64, 31)
C_apparent = zeros(Float64, 9, 9)
C_true = zeros(Float64, 3, 3, 3, 3)
D_true = zeros(Float64, 3, 3, 3, 3)
# Convert the reported stiffness tensors to a 3D array (all values in MPa)
p_list = [3.5; 4.0; 5.0; 7.5; 10.0; 12.5; 15.0; 17.5; 20.0; 22.5; 25.0; 27.5; 30.0]
K_list = [13.24; 13.86; 13.84; 14.17; 14.53; 14.59; 15.06; 14.97; 15.21; 15.43; 15.27; 15.39; 15.51]*10^3
G_list = [9.02; 9.48; 10.37; 11.04; 11.09; 11.63; 11.86; 11.89; 12.08; 12.18; 12.09; 12.35; 12.24]*10^3
Gc_list = G_list./2
C_list = zeros(Float64, 9, 9, length(p_list))
C_reported = zeros(Float64, 3, 3, 3, 3)
for t in 1:length(p_list)
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    C_reported[i, j, k, l] = (K_list[t] - 2*G_list[t]/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_list[t] + Gc_list[t])*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_list[t] - Gc_list[t])*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                end
            end
        end
    end
    C_list[:, :, t] = reshape(C_reported, 9, 9)
end
# Now run the optimisation
x_opt = optimise_stiffness(kinetic_variables, dΨ_val, state_variables, C_apparent, C_true, D_true, C_list, p_list)
# Print the results
println("K_bar = ", x_opt[1])
println("G_bar = ", x_opt[2])
println("n_ε = ", x_opt[3])
println("C_apparent = ", C_apparent)
