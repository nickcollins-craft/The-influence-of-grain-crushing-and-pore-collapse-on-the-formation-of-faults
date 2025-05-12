using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt
using CSV
using DataFrames
using Revise


# Specify the density parameters
const ρ_s_star::Float64 = 2.01*(10^(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.

const n_ρ::Float64 = 3.0  # Index of nonlinearity in the solid fraction.
const n_ε::Float64 = 1.0  # Index of nonlinearity in the volumetric strain.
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

# Specify the initial solid fraction
φ_nought = 0.76


# Macaulay bracket function
function Mac(x)
    if x > 0
        return x
    else
        return 0.0
    end
end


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


# Write an update function that updates the kinetic variables in place
function update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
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
end


# Write a function that gets the difference between the experimental volumetric compression data and the model data
function bulk_stiffness_optimisation_function(x, grad, (ε_v_data, p_data, C_true, D_true, state_variables, dΨ_val, kinetic_variables))
    # Zero the gradient because we will use a gradient-free optimisation method
    if length(grad) > 0
        grad[:] .= 0.0
    end
    # Get the parameters (only K_bar, G_bar should be irrelevant here)
    K_bar = x[1]
    G_bar = 0.0
    # Zero the optimisation value
    opt_val = 0.0
    # Get the stiffness tensors associated with the guess of K_bar and G_bar
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    # Now, for each element of the data, we get the state variables, the gradient of the potential energy, and the kinetic variables
    for i in eachindex(ε_v_data)
        # Get the state variables
        state_variables[1] = ε_v_data[i]/3
        state_variables[5] = ε_v_data[i]/3
        state_variables[9] = ε_v_data[i]/3
        # Update the density
        state_variables[19] = ρ_s_star*exp(ε_v_data[i])
        # The solid fraction doesn't matter in this context, so we just set it to φ_nought
        state_variables[20] = φ_nought
        # Likewise the breakage is set to B_nought, which we assume to be 0
        state_variables[21] = 0.0
        # Get the gradient of the potential energy function
        dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
        # Get the kinetic variables
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
        # Calculate the mean stress from the model
        p_model = (kinetic_variables[21] + kinetic_variables[25] + kinetic_variables[29])/3
        # Work out the difference between the model and the data
        opt_val += sqrt((p_model - p_data[i])^2)
    end
    # Protect again
    if isnan(opt_val)
        opt_val = Inf
    end
    # Return the optimisation value
    return opt_val
end


# Now, write a function that does the optimisation
function bulk_stiffness_optimisation(K_bar, ε_v_data, p_data, C_true, D_true, state_variables, dΨ_val, kinetic_variables)
    # Set the optimisation parameters
    opt = NLopt.Opt(:LN_NELDERMEAD, 1)
    # Set the lower and upper bounds
    lower_bounds = [1E5]
    upper_bounds = [1E7]
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    # Set the initial guess
    x0 = [K_bar]
    # Set the objective function
    #println("Entering the optimisation")
    opt.min_objective = (x, grad) -> bulk_stiffness_optimisation_function(x, grad, (ε_v_data, p_data, C_true, D_true, state_variables, dΨ_val, kinetic_variables))
    # Set the stopping criteria
    opt.xtol_abs = 1e-11
    opt.ftol_rel = 1e-11
    (minf, minx, ret) = optimize(opt, x0)
    return minx
end


# Write a function that calculates the state variables corresponding to a given mean stress when K_bar is known
function volumetric_strain_optimisation_function(ε_v, grad, (p_data, C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables))
    # Zero the gradient because we will use a gradient-free optimisation method
    if length(grad) > 0
        grad[:] .= 0.0
    end
    # Zero the optimisation value
    opt_val = 0.0
    # Get the stiffness tensors associated with the guess of K_bar (G_bar is irrelevant here)
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    # Get the state variables
    state_variables[1] = ε_v[1]/3
    state_variables[5] = ε_v[1]/3
    state_variables[9] = ε_v[1]/3
    # Update the density
    state_variables[19] = ρ_s_star*exp(ε_v[1])
    # The solid fraction doesn't matter in this context, so we just set it to φ_nought
    state_variables[20] = φ_nought
    # Likewise the breakage is set to B_nought, which we assume to be 0
    state_variables[21] = 0.0
    # Get the gradient of the potential energy function
    dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the kinetic variables
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
    # Calculate the mean stress from the model
    p_model = (kinetic_variables[21] + kinetic_variables[25] + kinetic_variables[29])/3
    # Work out the difference between the model and the data
    opt_val += sqrt((p_model - p_data)^2)
    # Protect against NaN
    if isnan(opt_val)
        opt_val = Inf
    end
    return opt_val
end


# Write a function that does the optimisation
function volumetric_strain_optimisation(K_bar, p_data, C_true, D_true, state_variables, dΨ_val, kinetic_variables)
    # Set the optimisation parameters
    opt = NLopt.Opt(:LN_NELDERMEAD, 1)
    # Set the lower and upper bounds
    lower_bounds = [0.0]
    upper_bounds = [0.2]
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    # Set the initial guess
    x0 = [0.005]
    # Set the objective function
    opt.min_objective = (x, grad) -> volumetric_strain_optimisation_function(x, grad, (p_data, C_true, D_true, K_bar, 0.0, n_ε, state_variables, dΨ_val, kinetic_variables))
    # Set the stopping criteria
    opt.xtol_abs = 1e-11
    opt.ftol_rel = 1e-11
    (minf, minx, ret) = optimize(opt, x0)
    return minx
end


# Write a function that returns the difference in confinining stress produced by the state variables for a given set of parameters, an axial strain and an experimentally measured confining pressure
function state_variables_optimisation_function!(ε_r, grad, (ε_a, confining_stress, Δσ, C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables))
    # Zero the gradient because we will use a gradient-free optimisation method
    if length(grad) > 0
        grad[:] .= 0.0
    end
    # Get the state variables
    state_variables[1] = ε_a
    state_variables[5] = ε_r[1]
    state_variables[9] = ε_r[1]
    #println("ε_a: = ", ε_a)
    #println("ε_r: = ", ε_r[1])
    # Update the density
    state_variables[19] = ρ_s_star*exp(ε_a + 2*ε_r[1])
    # The solid fraction doesn't matter in this context, so we just set it to φ_nought
    state_variables[20] = φ_nought
    # Likewise the breakage is set to B_nought, which we assume to be 0
    state_variables[21] = 0.0
    # Get the gradient of the potential energy function
    dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the kinetic variables
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
    # Get the stress difference error
    Δσ_error = sqrt((kinetic_variables[21] - kinetic_variables[25] - Δσ)^2)
    #println("Δσ_error: ", Δσ_error)
    # Get the confining stress error
    confining_stress_error = sqrt((kinetic_variables[25] - confining_stress)^2)
    #println("confining_stress_error: ", confining_stress_error)
    # If the confining stress error is a long way away, penalise strongly
   # if confining_stress_error > 1
   #     opt_val = 1000*confining_stress_error
    # Do the same for the stress difference
    #elseif Δσ_error > 1
    #    opt_val = 1000*Δσ_error
    #else
        # Get the difference between the model and the data, adding a penalty that punishes negative differential stresses
    opt_val = confining_stress_error + Δσ_error
    #end
    # Protect against NaN
    if isnan(opt_val)
        opt_val = Inf
    end
    #println("opt_val: ", opt_val)
    #readline()
    # Return the optimisation value
    return opt_val
end


# Now, write a function that does the optimisation
function state_variables_optimisation(ε_a, confining_stress, ε_v_equivalent, Δσ, C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables, last_element)
    # Set the optimisation parameters
    opt = NLopt.Opt(:GN_MLSL, 1)
    # Set the lower and upper bounds, allowing negative values for the lower bound, and at most the isotropic volumetric strain that would produce the same confining stress as the upper bound
    lower_bounds = [-ε_a]
    upper_bounds = [ε_v_equivalent/3]
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    #if last_element == true
    #    println("ε_v_equivalent: ", ε_v_equivalent)
    #end
    # Set the initial guess
    x0 = [ε_v_equivalent/3]
    # Set the objective function
    opt.min_objective = (x, grad) -> state_variables_optimisation_function!(x, grad, (ε_a, confining_stress, Δσ, C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables))
    # Set the stopping criteria
    opt.maxeval = 100
    (minf, minx, ret) = optimize(opt, x0)
    #=if last_element == true
        println("minf: ", minf)
        println("minx: ", minx)
        println("ret: ", ret)
    end=#
    # Now polish using the Nelder-Mead method
    opt = NLopt.Opt(:LN_NELDERMEAD, 1)
    # Set the lower and upper bounds
    lower_bounds = [0.9*minx[1]]
    upper_bounds = [1.1*minx[1]]
    if lower_bounds[1] > upper_bounds[1]
        holding = lower_bounds[1]
        lower_bounds[1] = upper_bounds[1]
        upper_bounds[1] = holding
    end
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    # Set the initial guess
    x0 = [minx[1]]
    # Set the objective function
    opt.min_objective = (x, grad) -> state_variables_optimisation_function!(x, grad, (ε_a, confining_stress, Δσ, C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables))
    # Set the stopping criteria
    opt.xtol_abs = 1e-11
    opt.ftol_abs = 1e-11
    opt.maxeval = 1000
    (minf, minx, ret) = optimize(opt, x0)
    #=if last_element == true
        println("minf: ", minf)
        println("minx: ", minx)
        println("ret: ", ret)
        #readline()
    end=#
    return minx
end


# Write a function that gets the difference between the experimental axial compression data and the model data
function shear_stiffness_optimisation_function(x, grad, (ε_a_data, Δσ_data, confining_stress, ε_v_equivalent, C_true, D_true, K_bar, n_ε, dΨ_val, kinetic_variables))
    # Zero the gradient because we will use a gradient-free optimisation method
    if length(grad) > 0
        grad[:] .= 0.0
    end
    # Get the parameters (only G_bar)
    G_bar = x[1]
    #println("G_bar (in the function): ", G_bar)
    # Zero the optimisation value
    opt_val = 0.0
    # Get the stiffness tensors associated with the guess of K_bar and G_bar
    stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
    # Now, for each element of the data, we get the state variables, the gradient of the potential energy, and the kinetic variables
    for i in eachindex(ε_a_data)
        # Get the state variables
        if i == length(ε_a_data)
            last_element = true
        else
            last_element = false
        end
        ε_r_return = state_variables_optimisation(ε_a_data[i], confining_stress, ε_v_equivalent[i], Δσ_data[i], C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables, last_element)
        state_variables[1] = ε_a_data[i]
        state_variables[5] = ε_r_return[1]
        state_variables[9] = ε_r_return[1]
        # Update the density
        state_variables[19] = ρ_s_star*exp(ε_a_data[i] + 2*ε_r_return[1])
        # The solid fraction doesn't matter in this context, so we just set it to φ_nought
        state_variables[20] = φ_nought
        # Likewise the breakage is set to B_nought, which we assume to be 0
        state_variables[21] = 0.0
        # Get the gradient of the potential energy function
        dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
        # Get the kinetic variables
        update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
        # Calculate the stress difference from the model
        Δσ_model = kinetic_variables[21] - kinetic_variables[25]
        #if i == length(ε_a_data)
        #    opt_val += 1000*sqrt((Δσ_model - Δσ_data[i])^2 + (kinetic_variables[25] - confining_stress)^2)
        #else
        opt_val += sqrt((Δσ_model - Δσ_data[i])^2 + (kinetic_variables[25] - confining_stress)^2)# + (Mac(kinetic_variables[5] - kinetic_variables[1])^2))
        #end
    end
    # Protect again
    if isnan(opt_val)
        opt_val = Inf
    end
    #println("opt_val: ", opt_val)
    # Return the optimisation value
    return opt_val
end


# Now, write a function that does the optimisation
function shear_stiffness_optimisation(G_bar, ε_a_data, Δσ_data, confining_stress, ε_v_equivalent, C_true, D_true, K_bar, n_ε, dΨ_val, kinetic_variables)
    # Set the optimisation parameters
    opt = NLopt.Opt(:GN_AGS, 1)
    # Set the lower and upper bounds
    lower_bounds = [1E4]
    upper_bounds = [5E6]
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    opt.xtol_abs = 1e-11
    opt.ftol_abs = 1e-11
    opt.maxeval = 500
    # Set the initial guess
    x0 = [G_bar]
    # Set the objective function
    opt.min_objective = (x, grad) -> shear_stiffness_optimisation_function(x, grad, (ε_a_data, Δσ_data, confining_stress, ε_v_equivalent, C_true, D_true, K_bar, n_ε, dΨ_val, kinetic_variables))
    (minf, minx, ret) = optimize(opt, x0)
    #println("minf: ", minf)
    #println("minx: ", minx)
    #println("ret: ", ret)
    return minx
end

# Initialise the system
K_bar = 1E6
G_bar = 0.0
# Initialise the stiffness tensors
C_true = zeros(3, 3, 3, 3)
D_true = zeros(3, 3, 3, 3)
# Initialise the state variables
state_variables = zeros(21)
# Initialise the gradient of the potential energy function
dΨ_val = zeros(21)
# Initialise the kinetic variables
kinetic_variables = zeros(29)

# Load in the data using CSV and DataFrames
data = CSV.read("/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/experimental/Klein_et_al_Fig_1_upside_down_triangle_elastic.csv", DataFrame)
# Separate the data into ε_v and p
ε_v_data = collect(data[:, 1])
p_data = collect(data[:, 2])
# We know that the failure to have exactly 0 volumetric strain and 0 pressure is due to the low resolution of the image and the manual extraction of the data. We thus impose that the first data point is 0 volumetric strain and 0 pressure.
ε_v_data[1] = 0.0
p_data[1] = 0.0

# Now, we can run the optimisation
K_bar = bulk_stiffness_optimisation(K_bar, ε_v_data, p_data, C_true, D_true, state_variables, dΨ_val, kinetic_variables)[1]
# Print the result
println("K_bar: ", K_bar)

# Now load in the shear data
data = CSV.read("/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/experimental/Klein_et_al_Fig_unlabelled_triangle_data.csv", DataFrame)
# Separate the data in ε_a and σ_a - σ_r
ε_a_data = collect(data[:, 1])
Δσ_data = collect(data[:, 2])
# Cut off the last data point
ε_a_data = ε_a_data[1:end-1]
Δσ_data = Δσ_data[1:end-1]
# Create an array of sets of state variables that correspond with the data and fill in the first set
ε_v_equivalent = zeros(length(ε_a_data))
# Now, using the fundamental relation that dq/dp = 3 in drained triaxial compression, we can calculate the confinining pressure from the data, knowing we start at 300 MPa
p_data_axial = zeros(length(ε_a_data))
p_data_axial[1] = 300.0
for i in eachindex(ε_a_data)
    # We get the change in stress from the data
    p_data_axial[i] = p_data_axial[1] + (1/3)*Δσ_data[i]
    # We conduct an optimisation to get the volumetric strain that corresponds to the confining pressure
    ε_v_equivalent[i] = volumetric_strain_optimisation(K_bar, p_data_axial[i], C_true, D_true, state_variables, dΨ_val, kinetic_variables)[1]
end

# Work out what our calibrated bulk modulus infers is the confining pressure at the initial axial strain, as a check
stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
# Get the state variables
state_variables[1] = ε_a_data[1]
state_variables[5] = ε_a_data[1]
state_variables[9] = ε_a_data[1]
# Update the density
state_variables[19] = ρ_s_star*exp(3*ε_a_data[1])
# The solid fraction doesn't matter in this context, so we just set it to φ_nought
state_variables[20] = φ_nought
# Likewise the breakage is set to B_nought, which we assume to be 0
state_variables[21] = 0.0
# Get the gradient of the potential energy function
dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, 1.0)
# Get the kinetic variables
update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
# Calculate the mean stress from the model
p_model = (kinetic_variables[21] + kinetic_variables[25] + kinetic_variables[29])/3
println("p_model (for initial point): ", p_model)

# We know that Δσ should be zero at the first data point, so we enforce that
Δσ_data[1] = 0.0
# Reinitialise G_bar
G_bar = 1E6
# Confining stress
confining_stress_experiment = 300.0
# Now, we can run the optimisation
G_bar = shear_stiffness_optimisation(G_bar, ε_a_data, Δσ_data, confining_stress_experiment, ε_v_equivalent, C_true, D_true, K_bar, n_ε, dΨ_val, kinetic_variables)[1]
# Print the result
println("G_bar: ", G_bar)
# Force an update of the stiffness tensors
#=stiffness_tensors!(C_true, D_true, K_bar, G_bar, n_ε)
# Now, with our calibrated values, we can check how it fits the data
for i in eachindex(ε_a_data)
    if i == length(ε_a_data)
        last_element = true
    else
        last_element = false
    end
    # Get the state variables
    ε_r_return = state_variables_optimisation(ε_a_data[i], confining_stress_experiment, ε_v_equivalent[i], Δσ_data[i], C_true, D_true, K_bar, G_bar, n_ε, state_variables, dΨ_val, kinetic_variables, last_element)
    state_variables[1] = ε_a_data[i]
    state_variables[5] = ε_r_return[1]
    state_variables[9] = ε_r_return[1]
    # Update the density
    state_variables[19] = ρ_s_star*exp(ε_a_data[i] + 2*ε_r_return[1])
    # The solid fraction doesn't matter in this context, so we just set it to φ_nought
    state_variables[20] = φ_nought
    # Likewise the breakage is set to B_nought, which we assume to be 0
    state_variables[21] = 0.0
    # Get the gradient of the potential energy function
    dΨ!(dΨ_val, state_variables, C_true, D_true, K_bar, G_bar, n_ε)
    # Get the kinetic variables
    update_kinetic_variables!(kinetic_variables, dΨ_val, state_variables, C_true, D_true, K_bar, G_bar)
    # Calculate the stress difference from the model
    Δσ_model = kinetic_variables[21] - kinetic_variables[25]
    #println("Δσ_model: ", Δσ_model)
    #println("Δσ_data: ", Δσ_data[i])
    #println("confining model: ", kinetic_variables[25])
    #readline()
end=#