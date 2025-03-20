#= This is a code to calibrate the model for given values of critical grain crushing pressure and p-q pairs that lie on the yield surface. It returns first Ec and then M =#
using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt

# Set the initial solid fraction
φ_nought = 1 - 0.225
B_nought = 0.0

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


# Write the function that is optimised in order to find the isotropic strains associated with a given mean stress
function p_val_optimisation_function(γ_e, gradient, (p_val, B_nought, φ_nought, state_variables))
     # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Set the state variables
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    # We only pass in γ_11, γ_22 and γ_33
    state_variables[3] = γ_e[1]
    state_variables[7] = γ_e[2]
    state_variables[11] = γ_e[3]
    # We want to make sure we apply uniform streses, so get the stress state
    τ_val = τ(state_variables)
    # Get the value of the pressure difference, making sure each entry is counted individually
    opt_val = norm(τ_val - p_val*vectorised_I())
    return opt_val
end


function p_val_strain_finder(p_val, B_nought, φ_nought)
    # Initialise the state variables
    state_variables = zeros(Float64, 20)
    # Set the initial values
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 3)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go negative, nor unreasonably large
    opt.lower_bounds = [0.0, 0.0, 0.0]
    opt.upper_bounds = [0.2, 0.2, 0.2]
    # Make an initial guess
    γ_e = 0.001*ones(Float64, 3)
    # Set the function to optimise
    opt.min_objective = (γ_e, grad) -> p_val_optimisation_function(γ_e, grad, (p_val, B_nought, φ_nought, state_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    return minx
end


# Now, we write the F function in terms of the parameterss and the state variables
function F(parameter_vec, state_variables)
    Ec = parameter_vec[1]
    c = parameter_vec[3]
    # Split based on whether c is zero or not
    if c == 0.0
        F_val = NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables)
    else
        F_val = NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables) + Heaviside(-1*p(state_variables))*(p(state_variables)/(state_variables[2]*(1 - state_variables[1])*c))
    end
    return F_val
end


# Write the coupling angle function ω
function ω(parameter_vec, state_variables)
    ω_val = (π/2)*(1 - Heaviside(F(parameter_vec, state_variables)))
    return ω_val
end


# We write the yield surface function also in terms of the parameters and the state variables
function y(parameter_vec, state_variables)
    # Extract Ec, M and c from the vector form
    Ec = parameter_vec[1]
    M = parameter_vec[2]
    c = parameter_vec[3]
    # Get the value of the yield surface
    y_val = (F(parameter_vec, state_variables))^2 + ((EB(state_variables)/Ec)*(((1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])^2) - 2*F(parameter_vec, state_variables)*NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])*(NaNMath.sin(ω(parameter_vec, state_variables)))^2 + (q(state_variables)/(M*p(state_variables) + state_variables[2]*(1 - state_variables[1])*c))^2 - 1
    return y_val
end


# Write a function that finds the strains associated with the crushing pressure, using a crude (but robust!) bifurcation method
function y_vol_positive_strain_finder(parameter_vec, state_variables)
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
end


# Specify all the p-q pairs given in Baud et al. (2006) for Bentheim sandstone
p_vec_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394; 420]
q_vec_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129; 0]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_vec_Klein = (σ_1_vec + 2*σ_3_vec)/3
q_vec_Klein = σ_1_vec - σ_3_vec
# Now take the (large) sets of data from Reviron et al. (2009) for the same sandstone at "onset of dilatancy"
p_vec_Reviron = [2; 2; 2; 2; 2; 2; 10; 10; 10; 10; 10; 10; 20; 20; 20; 20; 20; 20; 30; 30; 30; 30; 30; 30; 40; 40; 40; 40; 40; 40; 50; 50; 50; 50; 50; 50]
q_vec_Reviron = [26; 24; 28; 26; 29; 27; 42; 43; 44; 40; 49; 45; 69; 66; 68; 66; 79; 64; 100; 105; 97; 100; 93; 90; 141; 132; 124; 133; 125; 126; 157; 150; 153; 152; 155; 146]
# Merge all the data into one set
p_vec = [p_vec_Baud; p_vec_Klein; p_vec_Reviron]
q_vec = [q_vec_Baud; q_vec_Klein; q_vec_Reviron]
# Sort the data
p_sort_key = sortperm(p_vec)
p_vec = p_vec[p_sort_key]
q_vec = q_vec[p_sort_key]
# Get the isotropic strains associated with each p value, except for the last because we will treat that separately
γ_vec = zeros(Float64, length(p_vec), 3)
for i in 1:length(p_vec) - 1
    γ_vec[i, :] = p_val_strain_finder(p_vec[i], B_nought, φ_nought)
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