#= This is a code to calibrate the original Cosserat Breakage Mechanics model for given values of critical grain crushing pressure and p-q pairs that lie on the yield surface. It returns first Ec and then M =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt
using Statistics
using CSV
using DataFrames

# Set B to zero
B_nought = 0.0

# Set the known material parameters that we will need
dmin = 0.001
α = 2.6
dmax = 0.5
K = 8.5E3
G = 6.9E3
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
                Delastic_linear_part[i, j, k, l] = (L - 2*H/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H + Hc)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H - Hc)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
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


# Get the elastic mean stress
function p!(kinetic_variables)
    kinetic_variables[20] = (1/3)*(kinetic_variables[1] + kinetic_variables[5] + kinetic_variables[9])
end


# Get the elastic deviatoric stress
function s!(kinetic_variables)
    kinetic_variables[21:29] = kinetic_variables[1:9] - kinetic_variables[20]*vectorised_I()
end


# Get the mean couple stress
function μ_p!(kinetic_variables)
    kinetic_variables[30] = (1/3)*(kinetic_variables[10] + kinetic_variables[14] + kinetic_variables[18])
end


# Get the deviatoric couple-stress
function m!(kinetic_variables)
    kinetic_variables[31:39] = kinetic_variables[10:18] - kinetic_variables[30]*vectorised_I()
end


# Internal length scale function
function l_e!(kinetic_variables, state_variables)
    kinetic_variables[40] = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[19])
end


# Second deviatoric stress invariant function
function q!(kinetic_variables)
    kinetic_variables[41] = NaNMath.sqrt(h1*dot(kinetic_variables[21:29], kinetic_variables[21:29]) + h2*dot(kinetic_variables[21:29], kinetic_variables[21:29][transpose_9x1]) + (1/kinetic_variables[40]^2)*(h3*dot(kinetic_variables[31:39], kinetic_variables[31:39]) + h4*dot(kinetic_variables[31:39], kinetic_variables[31:39][transpose_9x1])))
end


# Yield surface
function y!(kinetic_variables, state_variables, M)
    kinetic_variables[42] = (kinetic_variables[19]*(1 - state_variables[19])^2)/Ec + (kinetic_variables[41]/(M*kinetic_variables[20]))^2 - 1
end


# Write the function that is optimised in order to find the strains associated with a given p-q pair
function pq_val_optimisation_function(γ_e, gradient, (p_target, q_target, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # We pass in γ_11 and γ_22 because we are in triaxial compression
    state_variables[1] = γ_e[1]
    state_variables[5] = γ_e[2]
    state_variables[9] = γ_e[2]
    # Read in the breakage value
    state_variables[19] = B_nought
    # Force updates of the stress state
    dΨ!(dΨ_val, state_variables)
    τ!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    p!(kinetic_variables)
    s!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q!(kinetic_variables)
    # Get the value of the stress differences, making sure each entry is counted individually and adding a term that will force τ_22 and τ_33 to be equal
    opt_val = sqrt((kinetic_variables[20] - p_target)^2 + (kinetic_variables[41] - q_target)^2 + (kinetic_variables[5] - kinetic_variables[9])^2)
    return opt_val
end


function pq_val_strain_finder(p_val, q_val, B_nought, dΨ_val, kinetic_variables)
    # Initialise the state variables
    state_variables = zeros(Float64, 19)
    state_variables[1] = 0.001
    state_variables[5] = 0.001
    state_variables[9] = 0.001
    state_variables[19] = B_nought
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
    opt.min_objective = (γ_e, grad) -> pq_val_optimisation_function(γ_e, grad, (p_val, q_val, B_nought, state_variables, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    # Read the results into the state variables
    state_variables[1] = minx[1]
    state_variables[5] = minx[2]
    state_variables[9] = minx[2]
    return state_variables
end


# Now write the function that is optimised in order to find the value of M
function M_optimisation_function(parameter_vec, gradient, (state_variables_vec, dΨ_val, kinetic_variables))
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
        τ!(kinetic_variables, dΨ_val)
        μ!(kinetic_variables, dΨ_val)
        EB!(kinetic_variables, dΨ_val)
        p!(kinetic_variables)
        s!(kinetic_variables)
        m!(kinetic_variables)
        l_e!(kinetic_variables, state_variables_vec[i, :])
        q!(kinetic_variables)
        # Get the value of the yield surface that depends on M
        y!(kinetic_variables, state_variables_vec[i, :], parameter_vec[1])
        # Get the norm of the yield surface at this point and add it to the total
        norm_val += kinetic_variables[42]^2
    end
    return norm_val
end


# Write the function that finds the values of M and c
function M_finder(state_variables_vec, dΨ_val, kinetic_variables)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go to zero or unreasonably large
    opt.lower_bounds = [0.001]
    opt.upper_bounds = [5]
    # Make an initial guess
    parameter_vec = [1.5]
    # Set the function to optimise
    opt.min_objective = (parameter_vec, grad) -> M_optimisation_function(parameter_vec, grad, (state_variables_vec, dΨ_val, kinetic_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, parameter_vec)
    return minx
end


# Load the data from Klein et al. (2001) and process it
data = CSV.read("/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/experimental/Klein_et_al_Fig_5_C_dash_and_C_star_and_P_star.csv", DataFrame)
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

# Take the crushing pressures given in Klein et al. (2001)
p_crushing = (p_data_Klein_et_al[end])

# Now we trim the data to exclude these last points because they will interfere with the optimisation if left in
p_data_Klein_et_al = p_data_Klein_et_al[1:end - 1]
q_data_Klein_et_al = q_data_Klein_et_al[1:end - 1]
p_vec_Baud = p_vec_Baud[1:end - 1]
q_vec_Baud = q_vec_Baud[1:end - 1]

# Now get the strains associated with the crushing pressure that reported in Klein et al. (2001)
dΨ_val = zeros(Float64, 19)
kinetic_variables = zeros(Float64, 42)
ε_crushing = (1/3)*(p_crushing/K)
state_variables_crushing = zeros(Float64, 19)
state_variables_crushing[1] = ε_crushing
state_variables_crushing[5] = ε_crushing
state_variables_crushing[9] = ε_crushing
dΨ!(dΨ_val, state_variables_crushing)
EB!(kinetic_variables, dΨ_val)
# Now get Ec by rearranging the yield surface (noting that q= 0 at crushing)
Ec = kinetic_variables[19]*(1 - B_nought)^2
println("Ec = ", Ec)

# Now merge all the data into one set and sort it
p_vec = [p_data_Klein_et_al; p_vec_Baud; p_vec_Klein_Reuschlé]
q_vec = [q_data_Klein_et_al; q_vec_Baud; q_vec_Klein_Reuschlé]
# Sort the data
p_sort_key = sortperm(p_vec)
p_vec = p_vec[p_sort_key]
q_vec = q_vec[p_sort_key]

# Get the isotropic strains associated with each p value
state_variables_vec = zeros(Float64, length(p_vec), 19)
state_variables = zeros(Float64, 19)
for i in eachindex(p_vec)
    # First get the isotropic strains associated with the p value
    state_variables_vec[i, :] = pq_val_strain_finder(p_vec[i], q_vec[i], B_nought, dΨ_val, kinetic_variables)
    # Update the relevant kinetic variables
    dΨ!(dΨ_val, state_variables_vec[i, :])
    τ!(kinetic_variables, dΨ_val)
    μ!(kinetic_variables, dΨ_val)
    p!(kinetic_variables)
    s!(kinetic_variables)
    μ_p!(kinetic_variables)
    m!(kinetic_variables)
    l_e!(kinetic_variables, state_variables)
    q!(kinetic_variables)
end


# Run the optimisation
parameter_vec = M_finder(state_variables_vec, dΨ_val, kinetic_variables)
M = parameter_vec[1]
println("M = ", M)
