#= This file hols functions that are used in the linear stability analysis of the model, and not for temporal integration =#
using ForwardDiff
include("nonlinear_material_parameters.jl")
include("nonlinear_model_functions.jl")


# Get an allocating version of dΨ
function dΨ(state_variables)
    dΨ_val = ForwardDiff.gradient(Ψ, state_variables)
    return dΨ_val
end


# Get an allocating version of d²Ψ
function d²Ψ(state_variables)
    d²Ψ_val = ForwardDiff.hessian(Ψ, state_variables)
    return d²Ψ_val
end


# Similarly, allocating versions of φmin, φmax and χ
function φmin(state_variables)
    φmin_val = 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
    return φmin_val
end


function φmax(state_variables)
    φmax_val = 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
    return φmax_val
end


function χ_allocating_LSA(state_variables)
    χ_val = (state_variables[1] - φmin(state_variables))/(φmax(state_variables) - φmin(state_variables))
    return χ_val
end


# Get the stress
function τfunc(state_variables)
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ_allocating_LSA(state_variables))*dΨ(state_variables)[2]*vectorised_I()
    return τ_val
end


# Now, differentiate the stress with respect to the state variables
function dτ(state_variables)
    dτ_val = ForwardDiff.jacobian(τfunc, state_variables)
    return dτ_val
end



# Now write some helper functions to make our life easier, starting with the derivatives of the stress and couple stress
function dτdγ(B, φ, γ_e)
    dτdγ_val = (2 + 3*c_func(φ)*ε_v_e(γ_e))*((1 - φ)^3)*(1 - θ_γ*B)*(ε_v_e(γ_e)/ε_ref)*C_matrix
    return dτdγ_val
end


function dτdφ(B, φ, γ_e, κ_e)
    dτdφ_val = -3*((1 - φ)^2)*((1 + c_func(φ)*ε_v_e(γ_e))*(1 - θ_γ*B)*(ε_v_e(γ_e)/ε_ref)*C_matrix*γ_e + (3/2)*(1 - θ_κ*B)*(dmax^2)*c_func(φ)*κ_v_e(κ_e)*D_matrix*κ_e)
    dτdφ_val = dτdφ_val + ((1 - φ)^3)*(ε_v_e(γ_e)*(1 - θ_γ*B)*(ε_v_e(γ_e)/ε_ref)*C_matrix*γ_e*dcdφ(φ) + (3/2)*(1 - θ_κ*B)*(dmax^2)*κ_v_e(κ_e)*D_matrix*κ_e*dcdφ(φ))
    return dτdφ_val
end


function dτdB(φ, γ_e, κ_e)
    dτdB_val = ((1 - φ)^3)*(-θ_γ*(1 + c_func(φ)*ε_v_e(γ_e))*(ε_v_e(γ_e)/ε_ref)*C_matrix*γ_e - (3*θ_κ/2)*(dmax^2)*c_func(φ)*κ_v_e(κ_e)*D_matrix*κ_e)
    return dτdB_val
end


function dτdκ(B, φ, κ_e)
    dτdκ_val = 3*((1 - φ)^3)*(1 - θ_κ*B)*(dmax^2)*(κ_v_e(κ_e)^2)*D_matrix
    return dτdκ_val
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


# Write the elastic part of the incremental stress-strain tensor
function Eel_func(B, φ, γ_e)
    # Get the two dimensional matrix of dτdγ and add to it the outer product of dτdφ (vector, but theoretically a 2 dimensional tensor with indices i,j) and the vectorised I (representing theoretically the Kronecker δ with indices k,l)
    Eel_val = dτdγ(B, φ, γ_e) + dτdφ(B, φ, γ_e, κ_e)*φ_e_dot_prefactor(φ).*vectorised_I()
    return Eel_val
end


# Write the elastic part of the incremental couple-stress-strain tensor
function Kel_func(B, φ, κ_e)
    # Get the outer product of dμdφ (vector, but theoretically a 2 dimensional tensor with indices i,j) and the vectorised I (representing theoretically the Kronecker δ with indices k,l)
    Kel_val = dμdφ(B, φ, κ_e)*φ_e_dot_prefactor(φ).*vectorised_I()
    return Kel_val
end


# Now some helper functions that will be used for the elasto-plastic incremental stress-strain and stress-curvature tensors, as well as λ_γ and λ_κ
function A_ij(B, φ, γ_e, κ_e)
    # First, sum the k,l indices of the dτdγ tensor and the dyΦdτ tensor (returning a 9x1 vector), then do the same for the k,l indices of the dyΦdτ tensor and the Kronecker δ (to produce a scalar, although Julia will return a 1x1 vector)
    first_product = dτdγ(B, φ, γ_e)*dyΦdτ(B, φ, γ_e, κ_e)
    second_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    # Now combine the two products with the φ_e_dot_prefactor and the dτdφ tensor, to get a 9x1 vector (representing the 3x3 tensor A_ij)
    A_val = first_product + dτdφ(B, φ, γ_e, κ_e)*φ_e_dot_prefactor(φ)*second_product[1]
    return A_val
end


function B_ij(B, φ, γ_e, κ_e)
    # B_ij requires summing the k,l indices of the dτdκ tensor and the dyΦdμ tensor (to produce a 9x1 vector)
    B_val = dτdκ(B, φ, κ_e)*dyΦdτ(B, φ, γ_e, κ_e)
    return B_val
end


function C_ij(B, φ, γ_e, κ_e)
    # C_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    C_val = dτdB(φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return C_val
end


function D_ij(B, φ, γ_e, κ_e)
    # D_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    D_val = dτdφ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    return D_val
end


function E_ij(B, φ, γ_e, κ_e)
    # E_ij represents a contraction of the dμdκ tensor with the dyΦdμ tensor along the k,l indices, so should be a 9x1 vector, representing a 3x3 tensor
    E_val = dμdκ(B, φ)*dyΦdμ(B, φ, γ_e, κ_e)
    return E_val
end


function F_ij(B, φ, γ_e, κ_e)
    # F_ij requires summing the k,l indices of the Kronecker δ with the dyΦdτ tensor (to produce a scalar, although Julia will return a 1x1 vector), then multiplying this with the dμdφ tensor to produce a 9x1 vector, representing a 3x3 tensor
    first_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    F_val = dμdφ(B, φ, κ_e)*φ_e_dot_prefactor(φ)*first_product[1]
    return F_val
end


function G_ij(B, φ, γ_e, κ_e)
    # G_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    G_val = dμdB(φ, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return G_val
end


function H_ij(B, φ, γ_e, κ_e)
    # H_ij should straightforwardly be a 9x1 vector, representing a 3x3 tensor
    H_val = dμdφ(B, φ, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    return H_val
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
    sbit = reshape(s_dev(B, φ, γ_e, κ_e), (3, 3))
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, φ, γ_e, κ_e))^2)
    tracepart = ((-2*(q(B, φ, γ_e, κ_e)^2))/(3*(M^2)*(p(B, φ, γ_e, κ_e)^3)))*I(3)
    dydτ_val = tracepart + deviatorpart
    return reshape(dydτ_val, (9, 1))
end


function dymixdμ(B, γ_e, κ_e)
    mbit = reshape(m_dev(B, φ, κ_e), (3, 3))
    mbit_T = transpose(mbit)
    dydμ_val = (2/((l_e(B)*M*p(B, φ, γ_e, κ_e))^2))*(h3*mbit + h4*mbit_T)
    return reshape(dydμ_val, (9, 1))
end


function dymixdq(B, φ, γ_e, κ_e)
    dydq_val = 2*q(B, φ, γ_e, κ_e)/((M*p(B, φ, γ_e, κ_e))^2)
    return dydq_val
end


# Now we need the derivatives that we don't already have (EB and χ)
function dEBdγ(φ, γ_e)
    dEBdγ_val = θ_γ*((1 - φ)^3)*(ε_v_e(γ_e)/ε_ref)*C_matrix*γ_e
    return dEBdγ_val
end


function dEBdκ(φ, κ_e)
    dEBdκ_val = θ_κ*((1 - φ)^3)*(dmax^2)*D_matrix*κ_e
    return dEBdκ_val
end


function dEBdφ(φ, γ_e, κ_e)
    first_product = θ_γ*(ε_v_e(γ_e)/ε_ref)*C_matrix*γ_e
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
    λ_denom_EB_val = dymixdEB(B, φ, γ_e, κ_e)*(first_product + second_product + dEBdφ(φ, γ_e, κ_e)*φ_e_dot_prefactor(φ)*third_product[1] - dEBdφ(φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e))
    return λ_denom_EB_val
end


function λ_denom_B_part(B, φ, γ_e, κ_e)
    λ_denom_B_val = dymixdB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return λ_denom_B_val
end


function λ_denom_χ_part(B, φ, γ_e, κ_e)
    first_product = vectorised_I()*dyΦdτ(B, φ, γ_e, κ_e)
    λ_denom_χ_val = dymixdχ(B, φ, γ_e, κ_e)*(-dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e) + dχdφ(B)*(φ_e_dot_prefactor(φ)*first_product[1] - dyΦdEφ(B, φ, γ_e, κ_e)))
    return λ_denom_χ_val
end


function λ_denom_τ_part(B, φ, γ_e, κ_e)
    λ_denom_τ_val = transpose(dymixdτ(B, γ_e, κ_e))*(A_ij(B, φ, γ_e, κ_e) + B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e) - D_ij(B, φ, γ_e, κ_e))
    return λ_denom_τ_val[1]
end


function λ_denom_μ_part(B, φ, γ_e, κ_e)
    λ_denom_μ_val = transpose(dymixdμ(B, γ_e, κ_e))*(E_ij(B, φ, γ_e, κ_e) + F_ij(B, φ, γ_e, κ_e) - G_ij(B, φ, γ_e, κ_e) - H_ij(B, φ, γ_e, κ_e))
    return λ_denom_μ_val[1]
end


# There is also a small part that goes with dqdB that is not accounted for in the above functions
function λ_denom_q_B_part(B, φ, γ_e, κ_e)
    λ_denom_q_B_val = dymixdq(B, φ, γ_e, κ_e)*dqdB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return λ_denom_q_B_val
end


# Now we can get the denominator of λ
function λ_denom(B, φ, γ_e, κ_e)
    λ_denom_val = λ_denom_EB_part(B, φ, γ_e, κ_e) - λ_denom_B_part(B, φ, γ_e, κ_e) + λ_denom_χ_part(B, φ, γ_e, κ_e) + λ_denom_τ_part(B, φ, γ_e, κ_e) + λ_denom_μ_part(B, φ, γ_e, κ_e) - λ_denom_q_B_part(B, φ, γ_e, κ_e)
    return λ_denom_val
end


# Now we write some helper functions to help with the numerator of λ
function λ_γ_EB_part(B, φ, γ_e, κ_e)
    λ_γ_EB_val = dymixdEB(B, φ, γ_e, κ_e)*(transpose(dEBdγ(φ, γ_e)) + dEBdφ(φ, γ_e, κ_e)*φ_e_dot_prefactor(φ)*vectorised_I())
    return λ_γ_EB_val
end


function λ_γ_χ_part(B, φ, γ_e, κ_e)
    λ_γ_χ_val = dymixdχ(B, φ, γ_e, κ_e)*dχdφ(B)*φ_e_dot_prefactor(φ)*vectorised_I()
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


function λ_κ_τ_part(B, φ, γ_e, κ_e)
    λ_κ_τ_val = transpose(dymixdτ(B, γ_e, κ_e))*dτdκ(B, φ, κ_e)
    return λ_κ_τ_val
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
    λ_κ_val = λ_κ_EB_part(B, φ, γ_e, κ_e) + λ_κ_τ_part(B, φ, γ_e, κ_e) + λ_κ_μ_part(B, φ, γ_e, κ_e)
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
    first_product = (A_ij(B, φ, γ_e, κ_e) + B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e) - D_ij(B, φ, γ_e, κ_e))*λ_γ(B, φ, γ_e, κ_e)
    Eep_val = Eel_func(B, φ, γ_e) - first_product
    return Eep_val
end


function Fep_func(B, φ, γ_e, κ_e)
    first_product = (A_ij(B, φ, γ_e, κ_e) + B_ij(B, φ, γ_e, κ_e) - C_ij(B, φ, γ_e, κ_e) - D_ij(B, φ, γ_e, κ_e))*λ_κ(B, φ, γ_e, κ_e)
    Fep_val = dτdκ(B, φ, κ_e) - first_product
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