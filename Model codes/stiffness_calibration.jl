using LinearAlgebra
using ForwardDiff
using NaNMath
using NLopt


# Specify the density parameters
const ρ_s_star::Float64 = 2.01*(10^(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.
const n_rho::Float64 = 3.0  # Index of nonlinearity in the solid fraction.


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
function C_apparent!(C_apparent, kinetic_variables, state_variables)
    # Differntiate the total stress with respect to the strains
    ForwardDiff.jacobian!(C_apparent, kinetic_variables[21:29], state_variables[1:9])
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
    C_apparent!(C_apparent, kinetic_variables, state_variables)
end


# Now write a function that performs the necessary optimisation
