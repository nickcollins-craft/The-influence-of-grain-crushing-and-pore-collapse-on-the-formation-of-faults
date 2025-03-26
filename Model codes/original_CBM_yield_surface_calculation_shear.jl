#= This is a code to calculate the points that belong to the yield surface, given the material parameters and a value of ω =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using ProgressBars
using JLD2


# Set where the data will be saved
save_directory = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/yield_surface/original_model_matching/"
# Set the vectors we want to investigate
B_nought_vec = [0.0; 0.1; 0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8; 0.9]
# Set the number of points we want to investigate
n_points = 600

# Set the known material parameters that we will need
dmin = 0.001
α = 2.6
dmax = 0.105 
K = 13833.
G = 7588.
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
Ec = 4.65
M = 1.7
c = 0.0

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
    Ψ_val = 0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[2:10])*C_matrix*state_variables[2:10] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[11:19])*D_matrix*state_variables[11:19]
    return Ψ_val
end


# Gradient of the potential energy function
function dΨ(state_variables)
    dΨ_val = ForwardDiff.gradient(Ψ, state_variables)
    return dΨ_val
end


# ----------------------------------------------------------------------------------------------- #
# ----- Now the functions that modify all the other variables in-place, depending on state  ----- #
# ----------------------------------------------------------------------------------------------- #


# Internal length scale function
function l_e(state_variables)
    return dmax*NaNMath.sqrt(1 - θ_κ*state_variables[1])
end


# Get the breakage energy from the energy potential
function EB(state_variables)
    EB_val = -1*dΨ(state_variables)[1]
    # Put protection against nonsensical values
    if EB_val < 0.0
        EB_val = 0.0
    elseif EB_val == NaN
        EB_val = 0.0
    end
    return EB_val
end


# Get τ from the energy potential
function τ(state_variables)
    τ_val = dΨ(state_variables)[2:10]
    return τ_val
end


# Get μ from the energy potential
function μ(state_variables)
    μ = dΨ(state_variables)[11:19]
end


# Get the various stress types
function p(state_variables)
    τ_val = τ(state_variables)
    p_val = (1/3)*(τ_val[1] + τ_val[5] + τ_val[9])
    return p_val
end


function s(state_variables)
    τ_val = τ(state_variables)
    p_val = p(state_variables)
    s_val = τ_val - p_val*vectorised_I()
    return s_val
end


function p_μ(state_variables)
    μ_val = μ(state_variables)
    p_μ_val = (1/3)*(μ_val[1] + μ_val[5] + μ_val[9])
    return p_μ_val
end


function m(state_variables)
    μ_val = μ(state_variables)
    p_μ_val = p_μ(state_variables)
    m_val = μ_val - p_μ_val*vectorised_I()
    return m_val
end


function q(state_variables)
    s_val = s(state_variables)
    m_val = m(state_variables)
    q_val = NaNMath.sqrt(h1*dot(s_val, s_val) + h2*dot(s_val, s_val[transpose_9x1]) + (1/l_e(state_variables)^2)*(h3*dot(m_val, m_val) + h4*dot(m_val, m_val[transpose_9x1])))
    return q_val
end


# We write the yield surface function also in terms of Ec and the state variables, excluding any terms that rely on q or M
function y(state_variables)
    y_val = (EB(state_variables)/Ec)*((1 - state_variables[1])^2) + (q(state_variables)/(M*p(state_variables)))^2 - 1
    return y_val
end


# We get the upper and lower bounds of the volumetric strain by using a crude bifurcation method
function y_vol_positive_strain_finder(B_nought)
    # Zero the state variables
    state_variables = zeros(Float64, 19)
    # Insert B into the state variables
    state_variables[1] = B_nought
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
        state_variables[2] = γ_e
        state_variables[6] = γ_e
        state_variables[10] = γ_e
        # Evaluate the yield function at the guess value
        y_val = y(state_variables)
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


# Write a function that returns the elastic strains in the 12/21 entries that produce given p-q pairs
function y_shear_strain_finder(state_variables, γ_e_min, γ_e_max)
    if state_variables[2] == γ_e_min || state_variables[2] == γ_e_max
        γ_e = 0.0
    else
        # Set a tolerance on the value of y
        y_tol = 1e-11
        # Choose zero shear strain to be the initial left bound (on the positive side)
        left_bound = 0.0
        # Choose an arbitrary large strain to act as the initial right bound
        right_bound = 0.5
        # Initialise the tolerance to some large value
        norm_val = 1
        # Now, start marching the shear strains rightwards using a bifurcation method
        γ_e = 0.0
        while norm_val > y_tol
            # Bifurcate the left and right bounds to get a guess
            γ_e = (left_bound + right_bound)/2
            # Read the guess into the state variables
            state_variables[3] = γ_e
            state_variables[5] = γ_e
            # Evaluate the yield function at the guess value
            y_val = y(state_variables)
            # If the value is negative, move the left bound up, if it's positive, move the right bound down, if we're exactly on zero (by a miracle), choose that
            if y_val < 0.0
                left_bound = γ_e
            elseif y_val > 0.0
                right_bound = γ_e
            elseif isnan(y_val)
                right_bound = γ_e
                y_val = 1e6
            else
                break
            end
            # Update the norm
            norm_val = norm(y_val)
        end
    end
    return γ_e
end


# Now run the loops to get the yield surface points
yield_surface_points = zeros(Float64, (length(B_nought_vec), n_points, 5))
for (i, B_nought) in ProgressBar(enumerate(B_nought_vec))
    # Get the maximal value of the volumetric strain
    γ_e_max = y_vol_positive_strain_finder(B_nought)
    # Get the minimal value of the volumetric strain (when there is cohesion)
    γ_e_min = 0.0
    # Create a vector ranging from 0 to the maximal value of the volumetric strain
    γ_e_vec = LinRange(γ_e_min, γ_e_max, n_points)
    # Adjust for γ_e_min = 0.0, which will cause NaNs to appear throughout
    γ_e_vec = LinRange(γ_e_vec[2], γ_e_max, n_points)
    # Get the state variables
    state_variables = zeros(Float64, 19)
    state_variables[1] = B_nought
    # Now loop through all the volumetric strains to get the yield surface points
    for (j, γ_e) in enumerate(γ_e_vec)
        # Insert the γ_e values into the 11, 22 and 33 entries
        state_variables[2] = γ_e
        state_variables[6] = γ_e
        state_variables[10] = γ_e
        # Get the elastic strains that give the point lying on the yield surface
        γ_e_12 = y_shear_strain_finder(state_variables, γ_e_min, γ_e_max)[1]
        # Insert the elastic strains into the state variables
        state_variables[3] = γ_e_12
        state_variables[5] = γ_e_12
        # Get the values of p and q
        p_val = p(state_variables)
        q_val = q(state_variables)
        # Insert the values into the yield surface points
        yield_surface_points[i, j, 1] = B_nought
        yield_surface_points[i, j, 2] = γ_e
        yield_surface_points[i, j, 3] = γ_e_12
        yield_surface_points[i, j, 4] = p_val
        yield_surface_points[i, j, 5] = q_val
    end
end
                
save(save_directory * "yield_surface_points.jld2", "yield_surface_points", yield_surface_points)
