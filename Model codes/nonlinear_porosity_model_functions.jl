#= This file holds the nonlinear model functions=#
using NLopt
include("nonlinear_porosity_material_parameters.jl")


# Kronecker delta function
function Kronecker_δ(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Macaulay bracket function
function Mac(x)
    if x < 0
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


# Write the unmodified stiffness tensors
Celastic_linear_part = zeros(Float64, (3, 3, 3, 3))
Delastic_linear_part = zeros(Float64, (3, 3, 3, 3))
for l in 1:3
    for k in 1:3
        for j in 1:3
            for i in 1:3
                Celastic_linear_part[i, j, k, l] = (K_bar - 2*G_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (G_bar + Gc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (G_bar - Gc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
                Delastic_linear_part[i, j, k, l] = (L_bar - 2*H_bar/3)*Kronecker_δ(i, j)*Kronecker_δ(k, l) + (H_bar + Hc_bar)*Kronecker_δ(i, k)*Kronecker_δ(j, l) + (H_bar - Hc_bar)*Kronecker_δ(i, l)*Kronecker_δ(j, k)
            end
        end
    end
end
# Re-arrange to a matrix form
C_matrix = reshape(Celastic_linear_part, (9, 9))
D_matrix = reshape(Delastic_linear_part, (9, 9))


# Volumetric strain function
function ε_v_e(γ_e)
    ε_v = γ_e[1] + γ_e[5] + γ_e[9]
    return ε_v
end


# Deviatoric strain function
function e_e(γ_e)
    e_val = γ_e
    e_val[1] = e_val[1] - (1/3)*ε_v_e(γ_e)
    e_val[5] = e_val[5] - (1/3)*ε_v_e(γ_e)
    e_val[9] = e_val[9] - (1/3)*ε_v_e(γ_e)
    return e_val
end


# Stress function
function τ(B, φ, γ_e)
    τ_val = ((1 - φ)^3)*(1 - θ_γ*B)*ε_v_e(γ_e)*C_matrix*γ_e 
    return τ_val
end


# Mean stress function
function p(B, φ, γ_e)
    τ_val = τ(B, φ, γ_e)
    p_val = (1/3)*(τ_val[1] + τ_val[5] + τ_val[9])
    return p_val
end


# Deviatoric stress function
function s_dev(B, φ, γ_e)
    s_val = τ(B, φ, γ_e)
    p_val = p(B, φ, γ_e)
    s_val[1] = s_val[1] - p_val
    s_val[5] = s_val[5] - p_val
    s_val[9] = s_val[9] - p_val
    return s_val
end


# Couple stress function
function μ(B, φ, κ_e)
    μ_val = ((1 - φ)^3)*(1 - θ_κ*B)*(dmax^2)*D_matrix*κ_e
    return μ_val
end


# Mean couple stress function
function p_μ(B, φ, κ_e)
    μ_val = μ(B, φ, κ_e)
    p_μ_val = (1/3)*(μ_val[1] + μ_val[5] + μ_val[9])
    return p_μ_val
end


# Deviatoric couple function
function m_dev(B, φ, κ_e)
    μ_val = μ(B, φ, κ_e)
    p_μ_val = p_μ(B, φ, κ_e)
    μ_val[1] = μ_val[1] - p_μ_val
    μ_val[5] = μ_val[5] - p_μ_val
    μ_val[9] = μ_val[9] - p_μ_val
    return μ_val
end


# Internal length scale function
function l_e(B)
    l_e_val = dmax*sqrt(1 - θ_κ*B)
    return l_e_val
end


# Second deviatoric stress invariant
function q(B, φ, γ_e, κ_e)
    s_val = reshape(s_dev(B, φ, γ_e), (3, 3))
    m_val = reshape(m_dev(B, φ, κ_e), (3, 3))
    q_sum = 0
    for i in 1:3
        for j in 1:3
            q_sum = q_sum + h1*s_val[i, j]*s_val[i, j] + h2*s_val[i, j]*s_val[j, i] + (1/l_e(B)^2)*(h3*m_val[i, j]*m_val[i, j] + h4*m_val[i, j]*m_val[j, i])
        end
    end
    q_val = sqrt(q_sum)
    return q_val
end


# Total stress-like variables
function σ(B, φ, ε_e)
    σ_val = vcat(τ(B, φ, ε_e[1:9]), μ(B, φ, ε_e[10:18]))
    return σ_val
end


# Breakage energy
function EB(φ, γ_e, κ_e)
    first_product = θ_γ*ε_v_e(γ_e)*C_matrix*γ_e
    second_product = θ_κ*D_matrix*κ_e
    EB_val = ((1 - φ)^3)*((1/3)*transpose(first_product)*γ_e + (1/2)*((dmax)^2)*transpose(second_product)*κ_e)
    return EB_val[1]
end


# Porosity energy
function Eφ(B, φ, γ_e)
    first_product = ε_v_e(γ_e)*C_matrix*γ_e
    Eφ_val = -(p(B, φ, γ_e)/(1 - φ)) + ((1 - φ)^2)*((1 - θ_γ*B)*transpose(first_product)*γ_e)
    return Eφ_val[1]
end


# Minimum porosity
function φmin(B)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    elseif B == NaN
        B_use = 0.0
    else
        B_use = B
    end
    φ_min = α_l*((1 - B_use)^l_index)*exp(-l_index*B_use)
    return φ_min
end


# Maximum porosity
function φMax(B)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    elseif B == NaN
        B_use = 0.0
    else
        B_use = B
    end
    φ_max = α_u*((1 - B_use)^u_index)*exp(-u_index*B_use)
    return φ_max
end


# Relative porosity
function χ(B, φ)
    χ_val = (φMax(B) - φ)/(φMax(B) - φmin(B))
    return χ_val
end


# "F" function
function F(B, φ, γ_e, κ_e)
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    F_val = sqrt(EB_use/Ec)*(1 - B) - ζ*χ(B, φ)
    return F_val
end


# Coupling angle function
function ω(B, φ, γ_e, κ_e)
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, γ_e, κ_e)))
    return ω_val
end


# Yield surface
function y(B, φ, γ_e, κ_e)
    y_val = (F(B, φ, γ_e, κ_e))^2 + (q(B, φ, γ_e, κ_e)/(M*p(B, φ, γ_e)))^2 - 1
    return y_val
end


# Elastic rate for φ_dot
function φ_e_dot_prefactor(B, φ)
    φ_e_dot_prefac = -((2*ν_g)^(1/φ))*(1 - φ)
    return φ_e_dot_prefac
end


# Write the flow rules without the plastic multiplier
function dyΦdEB(B, φ, γ_e, κ_e)
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    if ω(B, φ, γ_e, κ_e) == Inf
        cos_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == -Inf
        cos_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == NaN
        cos_omega_use = 0.0
    else
        cos_omega_use = cos(ω(B, φ, γ_e, κ_e))
    end
    B_flow_val = (Mac(F(B, φ, γ_e, κ_e))*(2*((1 - B))*cos_omega_use^2)/sqrt(EB_use*Ec))
    return B_flow_val
end


function dyΦdEφ(B, φ, γ_e, κ_e)
    if EB(φ, γ_e, κ_e) < 0.0
        EB_use = Inf
    elseif EB(φ, γ_e, κ_e) == NaN
        EB_use = Inf
    else
        EB_use = EB(φ, γ_e, κ_e)
    end
    if ω(B, φ, γ_e, κ_e) == Inf
        sin_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == -Inf
        sin_omega_use = 0.0
    elseif ω(B, φ, γ_e, κ_e) == NaN
        sin_omega_use = 0.0
    else
        sin_omega_use = sin(ω(B, φ, γ_e, κ_e))
    end
    φ_flow_val = (F(B, φ, γ_e, κ_e)*(EB(φ, γ_e, κ_e)/Eφ(B, φ, γ_e))*(2*((1 - B))*sin_omega_use^2)/sqrt(EB_use*Ec))
    return φ_flow_val
end


function dyΦdτ(B, φ, γ_e, κ_e)
    # Maybe s should just be (3, 3) anyway?
    s_val = reshape(s_dev(B, φ, γ_e), (3, 3))
    s_val_T = transpose(s_val)
    γ_p_flow_val = reshape((2/((M*p(B, φ, γ_e))^2))*(h1*s_val + h2*s_val_T), (9))
    vol_part = -dyΦdEφ(B, φ, γ_e, κ_e)/(1 - φ)
    γ_p_flow_val[1] = γ_p_flow_val[1] + (1/3)*vol_part
    γ_p_flow_val[5] = γ_p_flow_val[5] + (1/3)*vol_part
    γ_p_flow_val[9] = γ_p_flow_val[9] + (1/3)*vol_part
    return γ_p_flow_val
end


function dyΦdμ(B, φ, γ_e, κ_e)
    # Maybe m should also just be (3, 3)?
    m_val = reshape(m_dev(B, φ, κ_e), (3, 3))
    m_val_T = transpose(m_val)
    κ_p_flow_val = reshape((2/((l_e(B)*M*p(B, φ, γ_e))^2))*(h3*m_val + h4*m_val_T), (9))
    return κ_p_flow_val
end


# Group them together as flow rates
function flow_rates(state_vec)
    B = state_vec[1]
    φ = state_vec[2]
    γ_e = state_vec[3:11]
    κ_e = state_vec[12:20]
    # Negatives for the B and φ, because they evolve positively with λ (whereas γ_e and κ_e will reduce in a given time step)
    flow_set = vcat([-dyΦdEB(B, φ, γ_e, κ_e)], -dyΦdEφ(B, φ, γ_e, κ_e), dyΦdτ(B, φ, γ_e, κ_e), dyΦdμ(B, φ, γ_e, κ_e))
    return flow_set
end


# Now write some helper functions to make our life easier, starting with the derivatives of the stress and couple stress
function dτdγ(B, φ, γ_e)
    dτdγ_val = 2*((1 - φ)^3)*(1 - θ_γ*B)*ε_v_e(γ_e)*C_matrix
    return dτdγ_val
end


function dτdφ(B, φ, γ_e)
    dτdφ_val = -3*((1 - φ)^2)*(1 - θ_γ*B)*ε_v_e(γ_e)*C_matrix*γ_e
    return dτdφ_val
end


function dτdB(φ, γ_e)
    dτdB_val = -θ_γ*((1 - φ)^3)*ε_v_e(γ_e)*C_matrix*γ_e
    return dτdB_val
end


function dμdκ(B, φ)
    dμdκ_val = ((1 - φ)^3)*(1 - θ_κ*B)*(dmax^2)*D_matrix
    return dμdκ_val
end


function dμdB(φ, κ_e)
    dμdB_val = -θ_κ*((1 - φ)^3)*(dmax^2)*D_matrix*κ_e
    return dμdB_val
end


function dμdφ(B, φ, κ_e)
    dμdφ_val = -3*((1 - φ)^2)*(1 - θ_κ*B)*(dmax^2)*D_matrix*κ_e
    return dμdφ_val
end


# Create the vectorised Kronecker delta function for multiplication purposes
function vectorised_I()
    return [1 0 0 0 1 0 0 0 1]
end


# Write the elastic part of the incremental stress-strain tensor
function Eel_func(B, φ, γ_e)
    # Get the two dimensional matrix of dτdγ and add to it the outer product of dτdφ (vector, but theoretically a 2 dimensional tensor with indices i,j) and the vectorised I (representing theoretically the Kronecker δ with indices k,l)
    Eel_val = dτdγ(B, φ, γ_e) + dτdφ(B, φ, γ_e)*φ_e_dot_prefactor(B, φ).*vectorised_I()
    return Eel_val
end


# Now some helper functions that will be used for the elasto-plastic incremental stress-strain and stress-curvature tensors, as well as λ_γ and λ_κ
function A_ij(B, φ, γ_e, κ_e)
    # First, sum the k,l indices of the dτdγ tensor and the dyΦdτ tensor (returning a 9x1 vector), then do the same for the k,l indices of the dyΦdτ tensor and the Kronecker δ (to produce a scalar, although Julia will return a 1x1 vector)
    first_product = dτdγ(B, φ, γ_e)*dyΦdτ(B, φ, γ_e, κ_e)
    second_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    # Now combine the two products with the φ_e_dot_prefactor and the dτdφ tensor, to get a 9x1 vector (representing the 3x3 tensor A_ij)
    A_val = first_product + dτdφ(B, φ, γ_e)*φ_e_dot_prefactor(B, φ)*second_product[1]
    return A_val
end


function B_ij(B, φ, γ_e, κ_e)
    # B_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    B_val = dτdB(φ, γ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return B_val
end


function C_ij(B, φ, γ_e, κ_e)
    # C_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    C_val = dτdφ(B, φ, γ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    return C_val
end


# Write the elastic part of the incremental couple-stress-strain tensor
function Kel_func(B, φ, κ_e)
    # Get the outer product of dμdφ (vector, but theoretically a 2 dimensional tensor with indices i,j) and the vectorised I (representing theoretically the Kronecker δ with indices k,l)
    Kel_val = dμdφ(B, φ, κ_e)*φ_e_dot_prefactor(B, φ).*vectorised_I()
    return Kel_val
end


# Now some helper functions that will be used for the elasto-plastic incremental couple-stress-strain and couple-stress-curvature tensors, as well as λ_γ and λ_κ
function D_ij(B, φ, γ_e, κ_e)
    # D_ij represents a contraction of the dμdκ tensor with the dyΦdμ tensor along the k,l indices, so should be a 9x1 vector, representing a 3x3 tensor
    D_val = dμdκ(B, φ)*dyΦdμ(B, φ, γ_e, κ_e)
    return D_val
end


function E_ij(B, φ, γ_e, κ_e)
    # E_ij requires summing the k,l indices of the Kronecker δ with the dyΦdτ tensor (to produce a scalar, although Julia will return a 1x1 vector), then multiplying this with the dμdφ tensor to produce a 9x1 vector, representing a 3x3 tensor
    first_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    E_val = dμdφ(B, φ, κ_e)*φ_e_dot_prefactor(B, φ)*first_product[1]
    return E_val
end


function F_ij(B, φ, γ_e, κ_e)
    # F_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    F_val = dμdB(φ, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return F_val
end


function G_ij(B, φ, γ_e, κ_e)
    # G_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    G_val = dμdφ(B, φ, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    return G_val
end


# Now we write the derivatives with respect to the yield surface in mixed space
function dymixdEB(B, φ, γ_e, κ_e)
    dymixdEB_val = (1/sqrt(Ec*EB(φ, γ_e, κ_e)))*F(B, φ, γ_e, κ_e)
    return dymixdEB_val
end


function dymixdB(B, φ, γ_e, κ_e)
    dymixdB_val = -sqrt(EB(φ, γ_e, κ_e)/Ec)*F(B, φ, γ_e, κ_e)
    return dymixdB_val
end


function dymixdχ(B, φ, γ_e, κ_e)
    dymixdχ_val = -ζ*F(B, φ, γ_e, κ_e)
    return dymixdχ_val
end


function dymixdτ(B, γ_e, κ_e)
    sbit = reshape(s_dev(B, φ, γ_e), (3, 3))
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, φ, γ_e))^2)
    tracepart = ((-2*(q(B, φ, γ_e, κ_e)^2))/(3*(M^2)*(p(B, φ, γ_e)^3)))*I(3)
    dydτ_val = tracepart + deviatorpart
    return reshape(dydτ_val, (9, 1))
end


function dymixdμ(B, γ_e, κ_e)
    mbit = reshape(m_dev(B, φ, κ_e), (3, 3))
    mbit_T = transpose(mbit)
    dydμ_val = (2/((l_e(B)*M*p(B, φ, γ_e))^2))*(h3*mbit + h4*mbit_T)
    return reshape(dydμ_val, (9, 1))
end


# Now we need the derivatives that we don't already have (EB and χ)
function dEBdγ(φ, γ_e)
    dEBdγ_val = θ_γ*((1 - φ)^3)*ε_v_e(γ_e)*C_matrix*γ_e
    return dEBdγ_val
end


function dEBdκ(φ, κ_e)
    dEBdκ_val = θ_κ*((1 - φ)^3)*(dmax^2)*D_matrix*κ_e
    return dEBdκ_val
end


function dEBdφ(φ, γ_e, κ_e)
    first_product = θ_γ*ε_v_e(γ_e)*C_matrix*γ_e
    second_product = θ_κ*D_matrix*κ_e
    dEBdφ_val = -3*((1 - φ)^2)*((1/3)*transpose(first_product)*γ_e + (1/2)*((dmax)^2)*transpose(second_product)*κ_e)
    return dEBdφ_val
end


# Get some helper functions for the derivatives of χ
function dφMaxdB(B)
    dφMaxdB_val = -α_u*u_index*exp(-u_index*B)*(((1 - B)^u_index) + ((1 - B)^(u_index - 1)))
    return dφMaxdB_val
end


function dφmindB(B)
    dφMindB_val = -α_l*l_index*exp(-l_index*B)*(((1 - B)^l_index) + ((1 - B)^(l_index - 1)))
    return dφMindB_val
end


function dχdB(B, φ)
    dχdφ_val = (dφMaxdB(B)*(φMax(B) - φmin(B)) - (φMax(B) - φ)*(dφMaxdB(B) - dφmindB(B)))/((φMax(B) - φmin(B))^2)
    return dχdφ_val
end


function dχdφ(B)
    dχdB_val = -1/(φMax(B) - φmin(B))
    return dχdB_val
end


# Get the derivative of q w.r.t. B
function dqdB(B, φ, γ_e, κ_e)
    m_val = reshape(m_dev(B, φ, κ_e), (3, 3))
    q_mom_sum = 0
    for i in 1:3
        for j in 1:3
            q_mom_sum = q_mom_sum + h3*m_val[i, j]*m_val[i, j] + h4*m_val[i, j]*m_val[j, i]
        end
    end
    dqdB_val = (-θ_κ*q_mom_sum)/(q(B, φ, γ_e, κ_e)*(dmax^2)*(l_e(B)^2))
    return dqdB_val
end


# Now write helper terms for the denominator of λ
function λ_denom_EB_part(B, φ, γ_e, κ_e)
    first_product = transpose(dEBdγ(φ, γ_e))*dyΦdτ(B, φ, γ_e, κ_e)
    second_product = transpose(dEBdκ(φ, κ_e))*dyΦdμ(B, φ, γ_e, κ_e)
    third_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    λ_denom_EB_val = dymixdEB(B, φ, γ_e, κ_e)*(first_product + second_product + dEBdφ(φ, γ_e, κ_e)*φ_e_dot_prefactor(B, φ)*third_product[1] - dEBdφ(φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e))
    return λ_denom_EB_val
end


function λ_denom_B_part(B, φ, γ_e, κ_e)
    λ_denom_B_val = dymixdB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return λ_denom_B_val
end


function λ_denom_χ_part(B, φ, γ_e, κ_e)
    first_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    λ_denom_χ_val = dymixdχ(B, φ, γ_e, κ_e)*(-dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e) + dχdφ(B)*(φ_e_dot_prefactor(B, φ)*first_product[1] - dyΦdEφ(B, φ, γ_e, κ_e)))
    return λ_denom_χ_val
end


function λ_denom_τ_part(B, φ, γ_e, κ_e)
    λ_denom_τ_val = transpose(dymixdτ(B, γ_e, κ_e))*(A_ij(B, φ, γ_e, κ_e) - B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e))
    return λ_denom_τ_val[1]
end


function λ_denom_μ_part(B, φ, γ_e, κ_e)
    λ_denom_μ_val = transpose(dymixdμ(B, γ_e, κ_e))*(D_ij(B, φ, γ_e, κ_e) + E_ij(B, φ, γ_e, κ_e) - F_ij(B, φ, γ_e, κ_e) - G_ij(B, φ, γ_e, κ_e))
    return λ_denom_μ_val[1]
end


# There is also a small part that goes with dqdB that is not accounted for in the above functions
function λ_denom_q_B_part(B, φ, γ_e, κ_e)
    λ_denom_q_B_val = dydq(B, φ, γ_e, κ_e)*dqdB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return λ_denom_q_B_val
end


# Now we can get the denominator of λ
function λ_denom(B, φ, γ_e, κ_e)
    λ_denom_val = λ_denom_EB_part(B, φ, γ_e, κ_e) - λ_denom_B_part(B, φ, γ_e, κ_e) + λ_denom_χ_part(B, φ, γ_e, κ_e) + λ_denom_τ_part(B, φ, γ_e, κ_e) + λ_denom_μ_part(B, φ, γ_e, κ_e) - λ_denom_q_B_part(B, φ, γ_e, κ_e)
    return λ_denom_val
end


# Now we write some helper functions to help with the numerator of λ
function λ_γ_EB_part(B, φ, γ_e, κ_e)
    λ_γ_EB_val = dymixdEB(B, φ, γ_e, κ_e)*(transpose(dEBdγ(φ, γ_e)) + dEBdφ(φ, γ_e, κ_e)*φ_e_dot_prefactor(B, φ)*vectorised_I())
    return λ_γ_EB_val
end


function λ_γ_χ_part(B, φ, γ_e, κ_e)
    λ_γ_χ_val = dymixdχ(B, φ, γ_e, κ_e)*dχdφ(B)*φ_e_dot_prefactor(B, φ)*vectorised_I()
    return λ_γ_χ_val
end


function λ_γ_τ_part(B, φ, γ_e, κ_e)
    λ_γ_τ_val = transpose(dymixdτ(B, γ_e, κ_e))*Eel_func(B, φ, γ_e)
    return λ_γ_τ_val
end


function λ_γ_μ_part(B, φ, γ_e, κ_e)
    λ_γ_μ_val = transpose(dymixdμ(B, γ_e, κ_e))*Kel_func(B, φ, κ_e)
    return λ_γ_μ_val
end


function λ_κ_EB_part(B, φ, γ_e, κ_e)
    λ_κ_EB_val = dymixdEB(B, φ, γ_e, κ_e)*transpose(dEBdκ(φ, κ_e))
    return λ_κ_EB_val
end


function λ_κ_μ_part(B, φ, γ_e, κ_e)
    λ_κ_μ_val = transpose(dymixdμ(B, γ_e, κ_e))*dμdκ(B, φ)
    return λ_κ_μ_val
end


# Now get the λ_γ and λ_κ tensors
function λ_γ_numerator(B, φ, γ_e, κ_e)
    λ_γ_val = λ_γ_EB_part(B, φ, γ_e, κ_e) + λ_γ_χ_part(B, φ, γ_e, κ_e) + λ_γ_τ_part(B, φ, γ_e, κ_e) + λ_γ_μ_part(B, φ, γ_e, κ_e)
    return λ_γ_val
end


function λ_κ_numerator(B, φ, γ_e, κ_e)
    λ_κ_val = λ_κ_EB_part(B, φ, γ_e, κ_e) + λ_κ_μ_part(B, φ, γ_e, κ_e)
    return λ_κ_val
end


function λ_γ(B, φ, γ_e, κ_e)
    λ_γ_val = λ_γ_numerator(B, φ, γ_e, κ_e)/λ_denom(B, φ, γ_e, κ_e)
    return λ_γ_val
end


function λ_κ(B, φ, γ_e, κ_e)
    λ_κ_val = λ_κ_numerator(B, φ, γ_e, κ_e)/λ_denom(B, φ, γ_e, κ_e)
    return λ_κ_val
end


# Get λ for the sake of completeness
function λ_func(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot)
    λ_val = (λ_γ_numerator(B, φ, γ_e, κ_e)*γ_t_dot + λ_κ_numerator(B, φ, γ_e, κ_e)*κ_t_dot)/λ_denom(B, φ, γ_e, κ_e)
    return λ_val[1]
end


# Now write some functions giving us the components of the bifurcation matrix
function Eep_func(B, φ, γ_e, κ_e)
    first_product = (A_ij(B, φ, γ_e, κ_e) - B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e))*λ_γ(B, φ, γ_e, κ_e)
    Eep_val = Eel_func(B, φ, γ_e) - first_product
    return Eep_val
end


function Fep_func(B, φ, γ_e, κ_e)
    Fep_val = -(A_ij(B, φ, γ_e, κ_e) - B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e))*λ_κ(B, φ, γ_e, κ_e)
    return Fep_val
end


function Kep_func(B, φ, γ_e, κ_e)
    first_product = (D_ij(B, φ, γ_e, κ_e) + E_ij(B, φ, γ_e, κ_e) - F_ij(B, φ, γ_e, κ_e) - G_ij(B, φ, γ_e, κ_e))*λ_γ(B, φ, γ_e, κ_e)
    Kep_val = Kel_func(B, φ, κ_e) - first_product
    return Kep_val
end


function Mep_func(B, φ, γ_e, κ_e)
    first_product = (D_ij(B, φ, γ_e, κ_e) + E_ij(B, φ, γ_e, κ_e) - F_ij(B, φ, γ_e, κ_e) - G_ij(B, φ, γ_e, κ_e))*λ_κ(B, φ, γ_e, κ_e)
    Mep_val = dμdκ(B, φ) - first_product
    return Mep_val
end


function reduced_stress_rate_function(state_new_u, args)
    # Small reduction in complexity for sake of predictor-corrector method, we
    # assume a fully-elastic step
    ε_new = args[1]
    ε_current = args[2]
    σ_dot = args[3]
    stress_control_vector = args[4]
    φ_current = args[5]
    B = args[6]
    φ_new = state_new_u[1]
    ε_new[stress_control_vector] = @view state_new_u[2:end]
    # Calculate the stress residual
    residual_full = ((σ(B, φ_new, ε_new) - σ(B, φ_current, ε_current))/h_step) - σ_dot
    residual_strains = residual_full[stress_control_vector]
    porosity_args = [ε_current, ε_new, φ_current, B]
    residual_squared = (elastic_porosity_rate_function(φ_new, porosity_args)[1])^2
    for i in 1:length(residual_strains)
        residual_squared = residual_squared + residual_strains[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function elastic_porosity_rate_function(φ_new, args)
    ε_old = args[1]
    ε_new = args[2]
    φ_old = args[3]
    B = args[4]
    ε_v_e_inc = ε_v_e(ε_new) - ε_v_e(ε_old)
    φ_residual = φ_new[1] - φ_old - φ_e_dot_prefactor(B, φ_new[1])*ε_v_e_inc
    residual = abs(φ_residual)
    return residual
end


function elastic_predictor(B, φ, γ_e, κ_e, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector)
    # Allocate all strain elastically
    γ_e_new = γ_e + h_step*γ_t_dot
    κ_e_new = κ_e + h_step*κ_t_dot
    ε_e = vcat(γ_e, κ_e)
    ε_e_new = vcat(γ_e_new, κ_e_new)
    # Make a guess of φ
    ε_v_e_inc = ε_v_e(γ_e_new) - ε_v_e(γ_e)
    φ_e_inc = φ_e_dot_prefactor(B, φ)*ε_v_e_inc
    φ_guess = φ + φ_e_inc
    # Check if stress-controlled entries
    if sum(stress_control_vector) >= 1
        # Specify the variable to be modified (dofs subject to stress control + φ)
        state_guess = vcat([φ_guess], ε_e_new[stress_control_vector])
        # Assemble the vector of arguments that the stress rate function requries
        args_vec = [ε_e_new, ε_e, σ_dot, stress_control_vector, φ, B]
        # Solve the function such that the γ_e of the dofs under stress rate control respect that stress rate
        # Declare the optimisation object, the algorithm and tolerance
        opt = Opt(:LN_NELDERMEAD, 1 + sum(stress_control_vector))
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLOpt syntax)
        opt.min_objective = (x, grad) -> reduced_stress_rate_function(x, args_vec)
        opt.ftol_abs = 1e-11
        # Optimise and get the result
        (minf, state_nl, ret) = optimize(opt, state_guess)
        φ_new = state_nl[1]
        ε_e_new[stress_control_vector] = @view state_nl[2:end]
        γ_e_new = ε_e_new[1:9]
        κ_e_new = ε_e_new[10:18]
        γ_e = γ_e_new
        κ_e = κ_e_new
    else
        # Get the φ_e_increment, B and φ taken explicitly for the guess, γ_e_dot implictly
        φ_args_vec = [ε_e, ε_e_new, φ, B]
        # Implictly solve the porosity residual
        # Declare the optimisation object, the algorithm and tolerance
        opt = Opt(:LN_NELDERMEAD, 1)
        # Declare the function to optimise, using an anonymous function to turn it into a function of one vector
        opt.min_objective = (x, grad) -> elastic_porosity_rate_function(x, φ_args_vec)
        opt.ftol_abs = 1e-11
        # Optimise and get the result
        (minf, state_nl, ret) = optimize(opt, [φ_guess])
        φ_new = state_nl[1]
        γ_e = γ_e_new
        κ_e = κ_e_new
    end
    results = vcat([B], [φ_new], γ_e, κ_e)
    return results
end


function scalar_residual_predictor_corrector(guess_state, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    # Update residual vector, of state variables, noting that we include in the
    # guess state λ, which we multiply by the time-step to get the increment
    resi_vec = -guess_state[1:20] + trial_state[1:20] - (guess_state[21]*h_step)*flow_rates(current_state)
    #resi_vec = vcat(resi_vec, -guess_state[12:20] + trial_state[12:20])
    # Now calculate and insert the elastic porosity rate into the appropriate residual entry
    ε_v_e_inc = ((guess_state[3] + guess_state[7] + guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    resi_vec[2] = resi_vec[2] + φ_e_inc # Plus to give it the same effective sign as the porosity flow rate (we included a negative in the flow rate function)
    # Append the yield surface to the residual vector
    resi_vec = vcat(resi_vec, 10*y(guess_state[1], guess_state[2], guess_state[3:11], guess_state[12:20]))
    # Add this term in because somehow the stress control is lengthening???
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Append falses to the front and back of the stress control vector, so that we can access the right entries of the guess vector
        resi_control_vector = vcat([false, false], stress_control_vector, [false])
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    # Calculate the scalar sum of the residual vector
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function scalar_plastic_corrector(trial_state, guess_state, current_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, B_dot_val)
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector]
    B = current_state[1]
    γ_e = current_state[3:11]
    κ_e = current_state[12:20]
    # Create the bounds on the guess vector. We include B_dot_val in the lower B bound to give slightly more room if it's dense
    left_bound = vcat(B, φmin(B + h_step*B_dot_val), γ_e, κ_e, 0.0)
    right_bound = reshape(vcat(1.0, φMax(B), γ_e + h_step*γ_t_dot, κ_e + h_step*κ_t_dot, Inf), (21))
    # Loop through and check that the left bound is less than the right bound, and swap if this is the case
    for bound_index in 1:length(left_bound)
        if left_bound[bound_index] > right_bound[bound_index]
            swap_val = left_bound[bound_index]
            left_bound[bound_index] = right_bound[bound_index]
            right_bound[bound_index] = swap_val
        end
        # Put Infs for the stress controlled entries
        if  3 <= bound_index <= 20
            if stress_control_vector[bound_index - 2]
                left_bound[bound_index] = -Inf
                right_bound[bound_index] = Inf
            end
        end
        if guess_state[bound_index] < left_bound[bound_index]
            println("guess below bound at bound ", bound_index)
            guess_state[bound_index] = left_bound[bound_index]
        elseif guess_state[bound_index] > right_bound[bound_index]
            println("guess above bound at bound ", bound_index)
            guess_state[bound_index] = right_bound[bound_index]
        end
    end
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, 21)
    opt.min_objective = (x, grad) -> scalar_residual_predictor_corrector(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-11
    (minf, corrected_state, ret) = optimize(opt, guess_state)
    return corrected_state
end


# Write a smaller version of the scalar predictor-corrector that only uses λ and the stress-controlled entries
function minimal_scalar_residual(solver_variables, args_vec)
    # Get the components of the arguments out
    trial_state = args_vec[1]
    current_state = args_vec[2]
    σ_dot = args_vec[3]
    stress_control_vector = args_vec[4]
    resi_vec = args_vec[5]
    resi_control_vector = args_vec[6]
    # Start with the initial guess forward
    guess_state = trial_state - (solver_variables[end]*h_step)*flow_rates(current_state)
    # Insert the stress controlled entries
    solver_variable_counter = 1
    for i in 1:18
        if stress_control_vector[i]
            guess_state[2 + i] = solver_variables[solver_variable_counter]
            solver_variable_counter = solver_variable_counter + 1
        end
    end
    # Update the initial guess of φ with the elastic part (Δ calculated relative to current state)
    ε_v_e_inc = ((guess_state[3] + guess_state[7] + guess_state[11]) - (current_state[3] + current_state[7] + current_state[11]))
    φ_e_inc = φ_e_dot_prefactor(guess_state[1], guess_state[2])*ε_v_e_inc
    guess_state[2] = guess_state[2] + φ_e_inc
    # Now, construct the residual vector
    resi_vec[1:20] = trial_state - guess_state - (solver_variables[end]*h_step)*flow_rates(guess_state)
    # Append the elastic increment of the porosity
    resi_vec[2] = resi_vec[2] + φ_e_inc
    # Append the yield surface to the residual vector
    resi_vec[21] = 10*y(guess_state[1], guess_state[2], guess_state[3:11], guess_state[12:20])
    # Add this term in because somehow the stress control is lengthening???
    if length(stress_control_vector) > 18
        stress_control_vector = stress_control_vector[1:18]
    end
    if sum(stress_control_vector) > 0
        # Calculate the stress residual of the guess state, divided by K_bar to make it the same dimensionally
        σ_residual_full = ((σ(guess_state[1], guess_state[2], guess_state[3:20]) - σ(current_state[1], current_state[2], current_state[3:20]))/h_step) - σ_dot
        σ_residual_controlled = σ_residual_full[stress_control_vector]
        # Replace the stress controlled entries of the residual vector with the stress residuals
        resi_vec[resi_control_vector] = σ_residual_controlled
    end
    residual_squared = 0
    for i in 1:length(resi_vec)
        residual_squared = residual_squared + resi_vec[i]^2
    end
    residual = sqrt(residual_squared)
    return residual
end


function minimal_scalar_plastic_corrector(trial_state, guess_state, current_state, corrected_state, γ_t_dot, κ_t_dot, σ_dot, stress_control_vector, resi_vec, resi_control_vector, augmented_stress_control_vector)
    # Create some useful extended control vectors
    # Assemble the args vector
    args_vec = [trial_state, current_state, σ_dot, stress_control_vector, resi_vec, resi_control_vector]
    # Create the bounds on the guess vector.
    left_bound = vcat(-Inf*ones(sum(stress_control_vector)), [0.0])
    right_bound = vcat(Inf*ones(sum(stress_control_vector)), [Inf])
    # Declare the optimisation object, the algorithm and its bounds and tolerance
    opt = Opt(:LN_NELDERMEAD, sum(stress_control_vector) + 1)
    opt.min_objective = (x, grad) -> minimal_scalar_residual(x, args_vec)
    opt.lower_bounds = left_bound
    opt.upper_bounds = right_bound
    opt.ftol_abs = 1e-11
    (minf, minimising_state, ret) = optimize(opt, guess_state)
    # Make the first correction step from the calculated minimiser
    corrected_state[1:20] = trial_state - (minimising_state[end]*h_step)*flow_rates(current_state)#first_correction = trial_state - (minimising_state[end]*h_step)*flow_rates(current_state)
    # Insert the stress-controlled entries (if they exist)
    if sum(stress_control_vector) > 0
        corrected_state[resi_control_vector] = minimising_state[1:end - 1]#first_correction[augmented_stress_control_vector] = minimising_state[1:end - 1]
    end
    # Make the elastic porosity rate correction
    first_ε_v_e_inc = ((corrected_state[3] + corrected_state[7] + corrected_state[11]) - (current_state[3] + current_state[7] + current_state[11]))#((first_correction[3] + first_correction[7] + first_correction[11]) - (current_state[3] + current_state[7] + current_state[11]))
    first_φ_e_inc = φ_e_dot_prefactor(corrected_state[1], corrected_state[2])*first_ε_v_e_inc#φ_e_dot_prefactor(first_correction[1], first_correction[2])*first_ε_v_e_inc
    corrected_state[2] = corrected_state[2] + first_φ_e_inc#first_correction[2] = first_correction[2] + first_φ_e_inc
    corrected_state[21] = minimising_state[end]#vcat(first_correction, minimising_state[end])
    return corrected_state
end