#= This is a code to calculate the points that belong to the yield surface, given the material parameters and a value of χ =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt
using ProgressBars
using JLD2


# Set where the data will be saved
save_directory = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/concepts/calibration_yield_surface/"
# Set the vectors we want to investigate
χ_vec = [0.5]#[0.0; 0.25; 0.5; 0.75; 1.0]
B_nought_vec = [0.0]#[0.0; 0.1; 0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8; 0.9]
ζ_vec = [0.5]#[0.0; 0.5; 1.0]

# Set the known material parameters that we will need
α_upper = 0.2
α_lower = 0.25
u_index = 0.12
l_index = 0.16
n_ε = 0.0
n_φ = 1.0
dmin = 0.001  # Minimum grain size, following arguments from Kendall (1978) and Buscanera & Einav (2012)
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
Ec = 5.251
M = 0.544
c = 138.898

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
    ε_v = state_variables[3] + state_variables[7] + state_variables[11]
    return ε_v
end


# Strain hat function
function ε_hat(state_variables)
    # First get the elastic volumetric strain
    ε_v = ε_v_e(state_variables)
    # Now apply the hat function
    if ε_v <= 0.0
        ε_hat_val = 1.0
    else
        ε_hat_val = ε_v^n_ε
    end
    return ε_hat_val
end


# Potential energy function
function Ψ(state_variables)
    Ψ_val = (state_variables[2]^n_φ)*ε_hat(state_variables)*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_matrix*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_matrix*state_variables[12:20])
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


# Minimum solid fraction
function φmin(state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    return 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
end


# Maximum solid fraction
function φMax(state_variables)
    if state_variables[1] < 0.0
        state_variables[1] = 0.0
    elseif state_variables[1] > 1.0
        state_variables[1] = 1.0
    elseif state_variables[1] == NaN
        state_variables[1] = 0.0
    end
    return 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
end


# Relative solid fraction
function χ(state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[1] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        return 1
    else
        return (state_variables[2] - φmin(state_variables))/(φMax(state_variables) - φmin(state_variables))
    end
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
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ(state_variables))*dΨ(state_variables)[2]*vectorised_I()
    return τ_val
end


# Get μ from the energy potential
function μ(state_variables)
    μ = dΨ(state_variables)[12:20]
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


# Now, we write the F function in terms of the critical breakage energy and the state variables
function F(state_variables, ζ)
    # Split based on whether c is zero or not
    if c == 0.0
        F_val = NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables)
    else
        F_val = NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables) + Heaviside(-1*p(state_variables))*(p(state_variables)/(c*state_variables[2]*(1 - state_variables[1])))
    end
    return F_val
end


# Write the coupling angle function ω
function ω(state_variables, ζ)
    ω_val = (π/2)*(1 - Heaviside(F(state_variables, ζ)))
    return ω_val
end


# We write the yield surface function also in terms of Ec and the state variables, excluding any terms that rely on q or M
function y(state_variables, ζ)
    y_val = (F(state_variables, ζ))^2 + ((EB(state_variables)/Ec)*(((1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])^2) - 2*F(state_variables, ζ)*NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])*(NaNMath.sin(ω(state_variables, ζ)))^2 + ((q(state_variables)/(M*p(state_variables) + (1 - state_variables[1])*c))^2) - 1
    return y_val
end


# Now write a function that gets the set of volumetric strains associated with reaching the yield surface
function y_vol_optimisation_function(γ_e, gradient, (B_nought, φ_nought, state_variables, ζ))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Set the state variables
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # We only pass in γ_11, assuming that γ_22 and γ_33 are equal to γ_11
    state_variables[3] = γ_e[1]
    state_variables[7] = γ_e[1]
    state_variables[11] = γ_e[1]
    # Get the norm of y, and en
    opt_val = norm(y(state_variables, ζ))
    return opt_val
end


# Now formulate the optimisation problem
function y_vol_positive_strain_finder(B_nought, φ_nought, ζ)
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
        p_val = p(state_variables)
        # Evaluate the yield function at the guess value
        y_val = y(state_variables, ζ)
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


# We also need an optimisation problem to get the minimum value of the volumetric strain when we have cohesion
function y_vol_negative_strain_finder(B_nought, φ_nought, ζ)
    # Zero the state variables
    state_variables = zeros(Float64, 20)
    # Insert B and φ into the state variables
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # Set a tolerance on the value of y
    y_tol = 1e-11
    # Choose zero volumetric strain to be the initial left bound (on the positive side)
    left_bound = -0.01
    # Choose an arbitrary large strain to act as the initial right bound
    right_bound = 0.0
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
        p_val = p(state_variables)
        # Evaluate the yield function at the guess value
        y_val = y(state_variables, ζ)
        # If the value is positive, move the left bound up, if it's negative, move the right bound down, if we're exactly on zero (by a miracle), choose that
        if y_val < 0.0
            right_bound = γ_e
        elseif y_val > 0.0
            left_bound = γ_e
        else
            break
        end
        # Update the norm
        norm_val = norm(y_val)
    end
    return γ_e
end


# Write the function that returns the norm of the difference between the given p-q pair and the calculated p-q pair, enforcing τ_22 = τ_33
function y_optimisation_function(γ_e, gradient, (B_nought, φ_nought, state_variables, ζ))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Set the state variables
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # We only pass in γ_11
    state_variables[3] = γ_e[1]
    println("γ_e in optimisation function is ", γ_e)
    # Get the norm of y
    opt_val = norm(y(state_variables, ζ))
   return opt_val
end


# Write a function that returns the elastic strains that produce given p-q pairs
function y_strain_finder(state_variables, B_nought, φ_nought, ζ)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the upper bound, making sure we don't go unreasonably large
    opt.upper_bounds = [0.5]
    # We only allow the system to be probed in triaxial compression (not necessarily physically meaningful with negative volumetric strains, but we want to have all our points consistently ordered with increasing p, and this imposes this condition), so the lower bound is set equal to the γ_22 and γ_33 components
    opt.lower_bounds = [state_variables[7]]
    # We also set the initial guess to be just above the lower bound so it should probe diagonally upwards on the p-q plane
    γ_e = [state_variables[7] + 0.01]
    # Set the function to optimise, returning the γ_e_11 value that gives a p-q pair on the 
    opt.min_objective = (γ_e, grad) -> y_optimisation_function(γ_e, grad, (B_nought, φ_nought, state_variables, ζ))
    # Optimise
    println("going into the optimisation function")
    (minf, minx, ret) = optimize(opt, γ_e)
    println("minf in y_strain_finder = ", minf)
    println("minx in y_strain_finder = ", minx)
    println("ret in y_strain_finder = ", ret)
    readline()
    return minx
end


# Now run the loops to get the yield surface points
yield_surface_points = zeros(Float64, (length(ζ_vec), length(χ_vec), length(B_nought_vec), 200, 2))
for (i, ζ) in ProgressBar(enumerate(ζ_vec))
    for (j, χ_nought) in enumerate(χ_vec)
        for (k, B_nought) in enumerate(B_nought_vec)
            # Get the initiail solid fraction given by B and χ
            φmin_nought = 1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought)
            φmax_nought = 1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)
            φ_nought = χ_nought*(φmax_nought - φmin_nought) + φmin_nought
            # Get the maximal value of the volumetric strain
            γ_e_max = y_vol_positive_strain_finder(B_nought, φ_nought, ζ)
            # Get the minimal value of the volumetric strain (when there is cohesion)
            if c == 0.0
                γ_e_min = 0.0
            else
                γ_e_min = y_vol_negative_strain_finder(B_nought, φ_nought, ζ)[1]
            end
            # Create a vector ranging from 0 to the maximal value of the volumetric strain
            γ_e_vec = LinRange(γ_e_min, γ_e_max, 200)
            # Get the state variables
            state_variables = zeros(Float64, 20)
            state_variables[1] = B_nought
            state_variables[2] = φ_nought
            # Now loop through all the volumetric strains to get the yield surface points
            for (l, γ_e) in enumerate(γ_e_vec)
                # Insert the γ_e values into the 22 and 33 entries
                state_variables[7] = γ_e
                state_variables[11] = γ_e
                println("γ_e = ", γ_e)
                # Get the elastic strains that give the point lying on the yield surface
                γ_e_11 = y_strain_finder(state_variables, B_nought, φ_nought, ζ)[1]
                # Insert the elastic strains into the state variables
                state_variables[3] = γ_e_11
                println("γ_e_11 = ", γ_e_11)
                # Get the values of p and q
                p_val = p(state_variables)
                q_val = q(state_variables)
                println("p_val = ", p_val)
                println("q_val = ", q_val)
                readline()
                # Insert the values into the yield surface points
                yield_surface_points[i, j, k, l, 1] = p_val
                yield_surface_points[i, j, k, l, 2] = q_val
            end
        end
    end
end
                
save(save_directory * "yield_surface_points.jld2", "yield_surface_points", yield_surface_points)
