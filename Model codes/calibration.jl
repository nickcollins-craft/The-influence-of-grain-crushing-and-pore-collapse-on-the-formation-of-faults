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
H_bar = (G_bar*dmax^2)/h3
Hc_bar = (G_bar*dmax^2)/h3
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


# Potential energy function
function Ψ(state_variables)
    Ψ_val = (state_variables[2]^n_φ)*((state_variables[3] + state_variables[7] + state_variables[11])^n_ε)*(0.5*(1 - θ_γ*state_variables[1])*transpose(state_variables[3:11])*C_matrix*state_variables[3:11] + 0.5*(1 - θ_κ*state_variables[1])*(dmax^2)*transpose(state_variables[12:20])*D_matrix*state_variables[12:20])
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


# Write the function that is optimised in order to find the strains associated with the pressure at which grains begin to crush
function p_crit_optimisation_function(γ_e, gradient, (p_crit, B_nought, φ_nought, state_variables))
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
    opt_val = norm(τ_val - p_crit*vectorised_I())
    return opt_val
end


function p_crit_strain_finder(p_crit, B_nought, φ_nought)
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
    opt.min_objective = (γ_e, grad) -> p_crit_optimisation_function(γ_e, grad, (p_crit, B_nought, φ_nought, state_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    return minx
end


# Run the optimisation
p_crit = 420  # This comes from Baud et al. (2006) and is in MPa
γ_crit = p_crit_strain_finder(p_crit, B_nought, φ_nought)
state_variables = zeros(Float64, 20)
state_variables[1] = B_nought
state_variables[2] = φ_nought
state_variables[3] = γ_crit[1]
state_variables[7] = γ_crit[2]
state_variables[11] = γ_crit[3]


# Now, we write the F function in terms of the critical breakage energy and the state variables
function F(Ec, state_variables)
    F_val = NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables)
    return F_val
end


# Write the coupling angle function ω
function ω(Ec, state_variables)
    ω_val = (π/2)*(1 - Heaviside(F(Ec, state_variables)))
    return ω_val
end


# We write the yield surface function also in terms of Ec and the state variables, excluding any terms that rely on q or M
function y_volumetric(Ec_vec, state_variables)
    # Extract Ec from the vector form
    Ec = Ec_vec[1]
    y_val = (F(Ec, state_variables))^2 + ((EB(state_variables)/Ec)*(((1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])^2) - 2*F(Ec, state_variables)*NaNMath.sqrt(EB(state_variables)/Ec)*(1 - state_variables[1])*(state_variables[2]/p(state_variables))*dΨ(state_variables)[2])*(NaNMath.sin(ω(Ec, state_variables)))^2 - 1
    return y_val
end


# Write the function that is optimised in order to find the value of Ec
function Ec_optimisation_function(Ec, gradient, (state_variables))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    # Get the value of the *norm* of the yield surface, so that we are always positive
    opt_val = norm(y_volumetric(Ec, state_variables))
    return opt_val
end


# Write the function that finds the value of Ec
function Ec_finder(state_variables)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 1)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go to zero, nor unreasonably large
    opt.lower_bounds = [0.001]
    opt.upper_bounds = [1000.0]
    # Make an initial guess
    Ec = 1.0
    # Set the function to optimise
    opt.min_objective = (Ec, grad) -> Ec_optimisation_function(Ec, grad, (state_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, [Ec])
    return minx
end


# Run the optimisation
Ec = Ec_finder(state_variables)[1]
println("Ec = ", Ec)


# Now we write the yield function including the terms that rely on M, c and q, taking M and c as arguments and Ec and the state variables as parameters
function y_shear(Mc_vec, (Ec, state_variables))
    M = Mc_vec[1]
    c = Mc_vec[2]
    y_val = y_volumetric([Ec], state_variables) + (q(state_variables)/(M*p(state_variables) + (1 - state_variables[1])*c))^2  # No -1 because that's already in the volumetric part
    return y_val
end


# Write the function that returns the norm of the difference between the given p-q pair and the calculated p-q pair, enforcing τ_22 = τ_33
function p_q_optimisation_function(γ_e, gradient, (p_val, q_val, B_nought, φ_nought, state_variables))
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
    # Get the stress state
    τ_val = τ(state_variables)
    p_val_calc = p(state_variables)
    q_val_calc = q(state_variables)
    # Get the value of the pressure differences, making sure to enforce τ_22 = τ_33
    opt_val = norm(p_val_calc - p_val) + norm(q_val_calc - q_val) + norm(τ_val[5] - τ_val[9])
   return opt_val
end


# Write a function that returns the elastic strains that produce given p-q pairs
function p_q_strain_finder(p_val, q_val, B_nought, φ_nought)
    # Initialise the state variables
    state_variables = zeros(Float64, 20)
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
    opt.min_objective = (γ_e, grad) -> p_q_optimisation_function(γ_e, grad, (p_val, q_val, B_nought, φ_nought, state_variables))
    # Optimise
    (minf, minx, ret) = optimize(opt, γ_e)
    return minx
end


# Run the optimisation for each p-q pair given in Baud et al. (2006) for Bentheim sandstone, with the exception of the pure volumetric compaction, which is considered above
p_vec = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394]
q_vec = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129]
γ_vec = zeros(Float64, (10, 3))
for i in 1:10
    γ_vec[i, :] = p_q_strain_finder(p_vec[i], q_vec[i], B_nought, φ_nought)
end


# Now write the function that is optimised in order to find the Values of M and c
function Mc_optimisation_function(Mc_vec, gradient, (Ec, B_nought, φ_nought, γ_vec))
    # Apply gradient-free method so set the grad vector to zero
    if length(gradient) > 0
        gradient[:] .= 0.0
    end
    opt_val = 0.0
    state_variables = zeros(Float64, 20)
    state_variables[1] = B_nought
    state_variables[2] = φ_nought
    for i in 1:10
        state_variables[3] = γ_vec[i, 1]
        state_variables[7] = γ_vec[i, 2]
        state_variables[11] = γ_vec[i, 3]
        opt_val += norm(y_shear(Mc_vec, (Ec, state_variables)))
    end
    return opt_val
end


# Write the function that finds the values of M and c
function Mc_finder(Ec, B_nought, φ_nought, γ_vec)
    # Set up the optimisation problem
    opt = Opt(:LN_NELDERMEAD, 2)
    # Set the tolerance
    opt.ftol_abs = 1e-11
    opt.xtol_abs = 1e-11
    # Set the bounds, making sure we don't go to zero for M or negative for c, nor unreasonably large for either
    opt.lower_bounds = [0.001, 0.0]
    opt.upper_bounds = [1000.0, 1000.0]
    # Make an initial guess
    Mc_vec = [1.0; 1.0]
    # Set the function to optimise
    opt.min_objective = (Mc_vec, grad) -> Mc_optimisation_function(Mc_vec, grad, (Ec, B_nought, φ_nought, γ_vec))
    # Optimise
    (minf, minx, ret) = optimize(opt, Mc_vec)
    return minx
end


# Run the optimisation
Mc_vec = Mc_finder(Ec, B_nought, φ_nought, γ_vec)
M = Mc_vec[1]
c = Mc_vec[2]
println("M = ", M)
println("c = ", c)

# Get the strains associated with a confining pressure of 200 MPa
γ_vec_200 = p_crit_strain_finder(200, B_nought, φ_nought)
println("γ_vec_200 = ", γ_vec_200)