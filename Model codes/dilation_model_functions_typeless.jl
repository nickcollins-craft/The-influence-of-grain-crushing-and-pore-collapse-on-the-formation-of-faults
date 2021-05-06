# A file to hold the model functions

using Base
using TensorOperations
using LinearAlgebra
include("dilation_material_parameters.jl")


# Kronecker delta function
function KroneckerDelta(i::Int, j::Int)::Int
    if i == j
        kron = 1
    else
        kron = 0
    end
    return kron
end


# Macaulay bracket function
function mac(x)
    if x >= 0
        y = x
    else
        y = 0
    end
    return y
end


# Heaviside function
function Heaviside(x)
    if x >= 0
        H_val = 1.0
    else
        H_val = 0.0
    end
    return H_val
end


# Volumetric strain function
@tensor function ε_v_e(γ_e)
    ε_v = γ_e[k, k]
    return ε_v
end


# Deviatoric strain function
function e_dev(γ_e)
    ε_v_mat = ε_v_e(γ_e)*Matrix(1.0I, ndim, ndim)
    e_e = γ_e - (1.0/3.0)*ε_v_mat
    return e_e
end


# "Volumetric" curvature function
@tensor function κ_v_e(κ_e)
    κ_v = κ_e[k, k]
    return κ_v
end


# Deviatoric strain function
function k_dev(κ_e)
    k_v_mat = κ_v_e(κ_e)*Matrix(1.0I, ndim, ndim)
    k_e = κ_e - (1.0/3.0)*k_v_mat
    return k_e
end


# Elastic length scale
function ell(B)
    # For the sake of convenience, check positive B here
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    ell = dmax*sqrt(1-θ_κ*B_use)
    return ell
end


# Deviatoric Cosserat strain invariant
@tensor function γ_inv(B, γ_e, κ_e)
    γ_square = g1*e_dev(γ_e)[i, j]*e_dev(γ_e)[i, j] + g2*e_dev(γ_e)[i, j]*e_dev(γ_e)[j, i] + ((ell(B))^2)*(g3*k_dev(κ_e)[i, j]*k_dev(κ_e)[i, j] + g4*k_dev(κ_e)[i, j]*k_dev(κ_e)[j, i])
    γ_val = sqrt(γ_square)
    return γ_val
end


# Minimum porosity function
function φmin(B)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    φ_min_val = α_l*(1-B_use)^l_index
    return φ_min_val
end


# Maximum porosity function
function φmax(B)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    φ_max_val = α_u*(1-B_use)^u_index
    return φ_max_val
end


# Relative porosity function
function χ(B, φ)
    χ_val = (φmax(B) - φ)/(φmax(B) - φmin(B))
    return χ_val
end


# Fill out the Cosserat linear elastic stiffness tensors
Celastic_linear = zeros(Float64, (ndim, ndim, ndim, ndim))
Delastic_linear = zeros(Float64, (ndim, ndim, ndim, ndim))
for l = 1:ndim
    for k = 1:ndim
        for j = 1:ndim
            for i = 1:ndim
                Celastic_linear[i, j, k, l] = (K - 2*G/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_linear[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end


# Elastic stiffness tensor function including linear/non-linear switch
function Celastic(γ_e)
    if linear
        return Celastic_linear
    else
        Celastic_transition = (ε_v_e_transition/ε_v_e_ref)*Celastic_linear
        if ε_v_e(γ_e) <= ε_v_e_transition
            Celastic_val = (ε_v_e(γ_e)/ε_v_e_ref)*Celastic_linear
        else
            Celastic_val = ((ε_v_e(γ_e)/ε_v_e_transition)^(1/2))*Celastic_transition
        end
        return Celastic_val
    end
end


# Elastic couple stiffness tensor function including linear/non-linear switch
function Delastic(γ_e)
    if linear
        return Delastic_linear
    else
        Delastic_transition = (ε_v_e_transition/ε_v_e_ref)*Delastic_linear
        if ε_v_e(γ_e) <= ε_v_e_transition
            Delastic_val = (ε_v_e(γ_e)/ε_v_e_ref)*Delastic_linear
        else
            Delastic_val = ((ε_v_e(γ_e)/ε_v_e_transition)^(1/2))*Delastic_transition
        end
        return Delastic_val
    end
end


# τ function
τval = zeros(Float64, (ndim, ndim))
@tensor function τ(B, γ_e)
    τval[i, j] = (1-θ_γ*B)*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
    return τval
end


# μ function
μval = zeros(Float64, (ndim, ndim))
@tensor function μ(B, γ_e, κ_e)
    μval[i, j] = (dmax^2)*(1-θ_κ*B)*Delastic(γ_e)[i, j, k, l]*κ_e[k, l]
    return μval
end


# Breakage energy
@tensor function EB(γ_e, κ_e)
        eb = (θ_γ/2)*Celastic(γ_e)[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + (dmax^2)*(θ_κ/2)*Delastic(γ_e)[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    return eb
end


# Isotropic presure
@tensor function p(B, γ_e)
        p = (1/ndim)*τ(B, γ_e)[k, k]
    return p
end


# Isotropic pressure for μ
@tensor function momp(B, γ_e, κ_e)
    momp = (1/ndim)*μ(B, γ_e, κ_e)[k, k]
    return momp
end


# Deviator stress
function s_dev(B, γ_e)
    pmat = p(B, γ_e)*Matrix(1.0I, ndim, ndim)
    s_dev = τ(B, γ_e) - pmat
    return s_dev
end


# μ deviator stress
function m_dev(B, γ_e, κ_e)
    mompmat = momp(B, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    m_dev = μ(B, γ_e, κ_e) - mompmat
    return m_dev
end


# Second deviatoric stress invariant
@tensor function q(B, γ_e, κ_e)
    qsquare = h1*s_dev(B, γ_e)[i, j]*s_dev(B, γ_e)[i, j] + h2*s_dev(B, γ_e)[i, j]*s_dev(B, γ_e)[j, i] + (1/(ell(B))^2)*(h3*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[i, j] + h4*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[j, i])
    q = sqrt(qsquare)
    return q
end


# Porosity energy
function Eφ(B, φ, γ_e)
    Eφ_val = -1.0*p(B, γ_e)/(1 - φ)
    return Eφ_val
end


# "F" function that indicates dilation
function F(B, φ, γ_e, κ_e)
    # Add a switch for when the integration gives unstable negative values of EB
    if EB(γ_e, κ_e) <= 0.0
        F_val = -ζ*χ(B, φ)
    else
        F_val = sqrt(EB(γ_e, κ_e)/Ec)*(1 - B) - ζ*χ(B, φ)
    end
    return F_val
end


# Yield surface
function ymix(B, φ, γ_e, κ_e)
    ymix = (F(B, φ, γ_e, κ_e)^2) + ((q(B, γ_e, κ_e)/(M*p(B, γ_e)))^2) - 1
    return ymix
end


# ω function
function ω(B, φ, γ_e, κ_e)
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, γ_e, κ_e)))
    return ω_val
end


# functions for the flow rules (minus λ), starting with B
function dyΦdEB(B, φ, γ_e, κ_e)
    # A switch for unstable values of EB
    if EB(γ_e, κ_e) <= 0.0
        dyΦdEB = 0.0
    else
        dyΦdEB = 2*mac(F(B, φ, γ_e, κ_e))*((1 - B)*(cos(ω(B, φ, γ_e, κ_e))^2)/sqrt(EB(γ_e, κ_e)*Ec))
    end
    return dyΦdEB
end


# Then φ
function dyΦdEφ(B, φ, γ_e, κ_e)
    # A switch for unstable values of EB
    if EB(γ_e, κ_e) <= 0.0
        dyΦdEφ = 0.0
    else
        dyΦdEφ = 2*F(B, φ, γ_e, κ_e)*((1 - B)/sqrt(EB(γ_e, κ_e)*Ec))*(EB(γ_e, κ_e)/Eφ(B, φ, γ_e))*sin(ω(B, φ, γ_e, κ_e))^2
    end
    return dyΦdEφ
end


# Then γ_ij^p
function dyΦdτ(B, φ, γ_e, κ_e)
    sbit = s_dev(B, γ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, γ_e))^2)
    tracepart = (-1.0*dyΦdEφ(B, φ, γ_e, κ_e)/(1 - φ))*Matrix(1.0I, ndim, ndim)
    dyΦdτ = tracepart + deviatorpart
    return dyΦdτ
end


# And κ_ij^p
dyΦdμval = zeros(Float64, (ndim, ndim))
@tensor function dyΦdμ(B, γ_e, κ_e)
    dyΦdμval[i, j] = (2*(h3*m_dev(B, γ_e, κ_e)[i, j]+h4*m_dev(B, γ_e, κ_e)[j, i]))/((ell(B)*M*p(B, γ_e))^2)
    return dyΦdμval
end


# Now we function a series of helper functions on the way to λ
function dydτ(B, γ_e, κ_e)
    sbit = s_dev(B, γ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, γ_e))^2)
    tracepart = ((-2*(q(B, γ_e, κ_e)^2))/(3*(M^2)*(p(B, γ_e)^3)))*Matrix(1.0I, ndim, ndim)
    dydτ = tracepart + deviatorpart
    return dydτ
end


dydμval = zeros(Float64, (ndim, ndim))
@tensor function dydμ(B, γ_e, κ_e)
    dydμval[i, j] = (2/((ell(B)*M*p(B, γ_e))^2))*(h3*m_dev(B, γ_e, κ_e)[i, j] + h4*m_dev(B, γ_e, κ_e)[j, i])
    return dydμval
end


function dydEB(B, φ, γ_e, κ_e)
    # A switch for unstable values of EB
    if EB(γ_e, κ_e) <= 0.0
        dydEB = 0.0
    else
        dydEB = ((1 - B)/sqrt(EB(γ_e, κ_e)*Ec))*F(B, φ, γ_e, κ_e)
    end
    return dydEB
end


function dydB(B, φ, γ_e, κ_e)
    # A switch for unstable values of EB
    if EB(γ_e, κ_e) <= 0.0
        dydB = 0.0
    else
        dydB = -2*sqrt(EB(γ_e, κ_e)/Ec)*F(B, φ, γ_e, κ_e)
    end
    return dydB
end


function dydχ(B, φ, γ_e, κ_e)
    dydχ = -2*ζ*F(B, φ, γ_e, κ_e)
    return dydχ
end


dCEldγval = zeros(Float64, (ndim, ndim))
function dCEldγ(γ_e)
    kron = Matrix(1.0I, ndim, ndim)
    if linear
        return dCEldγval
    else
        if ε_v_e(γ_e) <= ε_v_e_transition
            @tensor begin
                dCEldγval[i, j] = (1.0/ε_v_e_ref)*Celastic_linear[i, j, k, l]*kron[k, l]
            end
        else
            γ11_t = ε_v_e_transition/3.0
            fake_γ = [γ11_t 0.0 0.0; 0.0 γ11_t 0.0; 0.0 0.0 γ11_t]
            @tensor begin
                dCEldγval[i, j] = (1/(2*ε_v_e_transition))*((ε_v_e(γ_e)/ε_v_e_transition)^(-1/2))*Celastic(fake_γ)[i, j, k, l]*kron[k, l]
            end
        end
        return dCEldγval
    end
end


dDEldγval = zeros(Float64, (ndim, ndim))
function dDEldγ(γ_e)
    kron = Matrix(1.0I, ndim, ndim)
    if linear
        return dDEldγval
    else
        if ε_v_e(γ_e) <= ε_v_e_transition
            @tensor begin
                dDEldγval[i, j] = (1.0/ε_v_e_ref)*Delastic_linear[i, j, k, l]*kron[k, l]
            end
        else
            γ11_t = ε_v_e_transition/3.0
            fake_γ = [γ11_t 0.0 0.0; 0.0 γ11_t 0.0; 0.0 0.0 γ11_t]
            @tensor begin
                dDEldγval[i, j] = (1/(2*ε_v_e_transition))*((ε_v_e(γ_e)/ε_v_e_transition)^(-1/2))*Delastic(fake_γ)[i, j, k, l]*kron[k, l]
            end
        end
        return dDEldγ
    end
end


dτdγval = zeros(Float64, (ndim, ndim, ndim, ndim))
function dτdγ(B, γ_e)
    if linear
        dτdγval = (1 - θ_γ*B)*Celastic(γ_e)
    else
        @tensor begin
            dτdγval[i, j, k, l] = (1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l] + dCEldγ(γ_e)[i, j]*(1 - θ_γ*B)*γ_e[k, l]
        end
    end
    return dτdγval
end


dτdBval = zeros(Float64, (ndim, ndim))
@tensor function dτdB(γ_e)
    dτdBval[i, j] = -θ_γ*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
    return dτdBval
end


dμdγval = zeros(Float64, (ndim, ndim, ndim, ndim))
function dμdγ(B, γ_e, κ_e)
    if linear
        return dμdγval
    else
        @tensor begin
            dμdγval[i, j, k, l] = dDEldγ(γ_e)[i, j]*(dmax^2)*(1 - θ_κ*B)*κ_e[k, l]
        end
        return dμdγval
    end
end


function dμdκ(B, γ_e)
    dμdκ = (dmax^2)*(1-θ_κ*B)*Delastic(γ_e)
    return dμdκ
end


dμdBval = zeros(Float64, (ndim, ndim))
@tensor function dμdB(γ_e, κ_e)
    dμdBval[i, j] = -θ_κ*(dmax^2)*Delastic(γ_e)[i, j, k, l]*κ_e[k, l]
    return dμdBval
end


dEBdγval = zeros(Float64, (ndim, ndim))
function dEBdγ(γ_e, κ_e)
    # Already includes x2 factor, for elastic tensor derivative as well
    if linear
        @tensor begin
            dEBdγval[i, j] = θ_γ*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
        end
    else
        @tensor begin
            dEBdγval[k, l] = θ_γ*dCEldγ(γ_e)[i, j]*γ_e[i, j]*γ_e[k, l] + θ_γ*Celastic(γ_e)[i, j, k, l]*γ_e[i, j] + θ_κ*(dmax^2)*dDEldγ(γ_e)[i, j]*κ_e[i, j]*κ_e[k, l]
        end
    end
    return dEBdγval
end


dEBdκval = zeros(Float64, (ndim, ndim))
@tensor function dEBdκ(γ_e, κ_e)
    # Already include x2 factor
    dEBdκval[i, j] = (dmax^2)*θ_κ*Delastic(γ_e)[i, j, k, l]*κ_e[k, l]
    return dEBdκval
end


function dχdφ(B)
    dχdφ = -1.0/(φmax(B) - φmin(B))
    return dχdφ
end


function dχdB(B, φ)
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    top = φmax(B_use) - φ
    top_dev = -1.0*α_u*u_index*(1 - B_use)^(u_index - 1)
    bottom = φmax(B_use) - φmin(B_use)
    bottom_dev = -1.0*α_u*u_index*(1 - B_use)^(u_index - 1) + α_l*l_index*(1 - B_use)^(l_index - 1)
    dχdB = (top_dev*bottom - top*bottom_dev)/(bottom^2)
    return dχdB
end


function dφedotdεvedot(φ)
    dφedotdεvedot = -((2*ν_g)^(1/φ))*(1 - φ)*Matrix(1.0I, ndim, ndim)
    return dφedotdεvedot
end


# Don't think I actually need this here, leaving just in case
function dqdB(B, γ_e, κ_e)
    dqdB = ((h3*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[i, j] + h4*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[j, i])*dmax*θ_κ)/(2*q(B, γ_e, κ_e)*((1 - θ_κ*B)^2)*dmax^2)
    return dqdB
end


γstresspartval = zeros(Float64, (ndim, ndim))
@tensor function γstresspart(B, γ_e, κ_e)
    γstresspartval[k, l] = dydτ(B, γ_e, κ_e)[i, j]*dτdγ(B, γ_e)[i, j, k, l]
    return γstresspartval
end


γcouplepartval = zeros(Float64, (ndim, ndim))
@tensor function γcouplepart(B, γ_e, κ_e)
    γcouplepartval[k, l] = dydμ(B, γ_e, κ_e)[i, j]*dμdγ(B, γ_e, κ_e)[i, j, k, l]
    return γcouplepartval
end


function γenergypart(B, φ, γ_e, κ_e)
    γenergypart = dydEB(B, φ, γ_e, κ_e)*dEBdγ(γ_e, κ_e)
    return γenergypart
end


function γporositypart(B, φ, γ_e, κ_e)
    γporosity = dydχ(B, φ, γ_e, κ_e)*dχdφ(B)*dφedotdεvedot(φ)
    return γporosity
end


function γpart(B, φ, γ_e, κ_e)
    γpart = γstresspart(B, γ_e, κ_e) + γcouplepart(B, γ_e, κ_e) + γenergypart(B, φ, γ_e, κ_e) + γporositypart(B, φ, γ_e, κ_e)
    return γpart
end


κcouplepartval = zeros(Float64, (ndim, ndim))
@tensor function κcouplepart(B, γ_e, κ_e)
    κcouplepartval[k, l] = dydμ(B, γ_e, κ_e)[i, j]*dμdκ(B, γ_e)[i, j, k, l]
    return κcouplepartval
end


function κenergypart(B, φ, γ_e, κ_e)
    κenergypart = dydEB(B, φ, γ_e, κ_e)*dEBdκ(γ_e, κ_e)
    return κenergypart
end


function κpart(B, φ, γ_e, κ_e)
    κpart = κcouplepart(B, γ_e, κ_e) + κenergypart(B, φ, γ_e, κ_e)
    return κpart
end


AIJval = zeros(Float64, (ndim, ndim))
@tensor function AIJ(B, φ, γ_e, κ_e)
    AIJval[i, j] = dτdγ(B, γ_e)[i, j, k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    return AIJval
end


function BIJ(B, φ, γ_e, κ_e)
    BIJ = dτdB(γ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return BIJ
end


@tensor function stresspart(B, φ, γ_e, κ_e)
    stresspart = dydτ(B, γ_e, κ_e)[i, j]*(AIJ(B, φ, γ_e, κ_e)[i, j] - BIJ(B, φ, γ_e, κ_e)[i, j])
    return stresspart
end


CIJval = zeros(Float64, (ndim, ndim))
@tensor function CIJ(B, φ, γ_e, κ_e)
    CIJval[i, j] = dμdγ(B, γ_e, κ_e)[i, j, k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l] + dμdκ(B, γ_e)[i, j, k, l]*dyΦdμ(B, γ_e, κ_e)[k, l]
    return CIJval
end


function DIJ(B, φ, γ_e, κ_e)
    DIJ = dμdB(γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return DIJ
end


@tensor function couplepart(B, φ, γ_e, κ_e)
    couplepart = dydμ(B, γ_e, κ_e)[i, j]*(CIJ(B, φ, γ_e, κ_e)[i, j] - DIJ(B, φ, γ_e, κ_e)[i, j])
    return couplepart
end


@tensor function EIJ(B, φ, γ_e, κ_e)
    EIJ = dEBdγ(γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    return EIJ
end


@tensor function FIJ(B, φ, γ_e, κ_e)
    FIJ = dEBdκ(γ_e, κ_e)[k, l]*dyΦdμ(B, γ_e, κ_e)[k, l]
    return FIJ
end


function energypart(B, φ, γ_e, κ_e)
    energypart = dydEB(B, φ, γ_e, κ_e)*(EIJ(B, φ, γ_e, κ_e) + FIJ(B, φ, γ_e, κ_e))
    return energypart
end


function breakagepart(B, φ, γ_e, κ_e)
    breakagepart = dydB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return breakagepart
end


@tensor function porositypart(B, φ, γ_e, κ_e)
    contraction_tensor = dφedotdεvedot(φ)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    porositypart = dydχ(B, φ, γ_e, κ_e)*(dχdφ(B)*(contraction_tensor - dyΦdEφ(B, φ, γ_e, κ_e)) - dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e))
    return porositypart
end


function λdenom(B, φ, γ_e, κ_e)
    λdenom = stresspart(B, φ, γ_e, κ_e) + couplepart(B, φ, γ_e, κ_e) + energypart(B, φ, γ_e, κ_e) + porositypart(B, φ, γ_e, κ_e) - breakagepart(B, φ, γ_e, κ_e)
    return λdenom
end


function λγ(B, φ, γ_e, κ_e)
    λγ= γpart(B, φ, γ_e, κ_e)/λdenom(B, φ, γ_e, κ_e)
    return λγ
end


function λκ(B, φ, γ_e, κ_e)
    λκ = κpart(B, φ, γ_e, κ_e)/λdenom(B, φ, γ_e, κ_e)
    return λκ
end


# Finally we function the plastic multiplier λ
@tensor function λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    λfunc = λγ(B, φ, γ_e, κ_e)[i, j]*γtotdot[i, j] + λκ(B, φ, γ_e, κ_e)[i, j]*κtotdot[i, j]
    return λfunc
end


# We can now write the flow rules explicitly
function Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    bdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1+ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)
    return bdot
end


function φpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    φpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1+ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e)
    return φpdot
end


function γpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    γpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1+ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdτ(B, φ, γ_e, κ_e)
    return γpdot
end


function κpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    κpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1+ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdμ(B, γ_e, κ_e)
    return κpdot
end


# Now we write the incremental tensors in h²plasticity form
Eepval = zeros(Float64, (ndim, ndim, ndim, ndim))
@tensor function Eep(B, φ, γ_e, κ_e)
    Eepval[i, j, k, l] = dτdγ(B, γ_e)[i, j, k, l] - ((1+ymix(B, φ, γ_e, κ_e))^ξ)*(AIJ(B, φ, γ_e, κ_e)[i, j] - BIJ(B, φ, γ_e, κ_e)[i, j])*λγ(B, φ, γ_e, κ_e)[k, l]
    return Eepval
end


Fepval = zeros(Float64, (ndim, ndim, ndim, ndim))
@tensor function Fep(B, φ, γ_e, κ_e)
    Fepval[i, j, k, l] = -((1+ymix(B, φ, γ_e, κ_e))^ξ)*(AIJ(B, φ, γ_e, κ_e)[i, j] - BIJ(B, φ, γ_e, κ_e)[i, j])*λκ(B, φ, γ_e, κ_e)[k, l]
    return Fepval
end


Kepval = zeros(Float64, (ndim, ndim, ndim, ndim))
@tensor function Kep(B, φ, γ_e, κ_e)
    Kepval[i, j, k, l] = -((1+ymix(B, φ, γ_e, κ_e))^ξ)*(CIJ(B, φ, γ_e, κ_e)[i, j] - DIJ(B, φ, γ_e, κ_e)[i, j])*λγ(B, φ, γ_e, κ_e)[k, l]
    return Kepval
end


Mepval = zeros(Float64, (ndim, ndim, ndim, ndim))
@tensor function Mep(B, φ, γ_e, κ_e)
    Mepval[i, j, k, l] = dμdκ(B, γ_e)[i, j, k, l] - ((1+ymix(B, φ, γ_e, κ_e))^ξ)*(CIJ(B, φ, γ_e, κ_e)[i, j] - DIJ(B, φ, γ_e, κ_e)[i, j])*λκ(B, φ, γ_e, κ_e)[k, l]
    return Mepval
end


# It is convenient to write the evolution laws for the state variables other than B
function γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    γedot = γtotdot - γpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    return γedot
end


function κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    κedot = κtotdot - κpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    return κedot
end


@tensor function φedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    ε_v_e_dot = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)[k, k]
    φ_e_dot = -((2*ν_g)^(1/φ))*(1 - φ)*ε_v_e_dot
    return φ_e_dot
end


function φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    φdot_tot = φedot(B, φ, γ_e, κ_e, γtotdot, κtotdot) + φpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    return φdot_tot
end


# We write a function returning the rotational moment of inertia
function I_rotational(B, φ)
    I_val = (1 - φ)*(π/60)*(1-θ_I*B)*ρ*(dmax^5)
    return I_val
end


# Write a function that includes the control parameters
function evolution_laws_control!(du, u, control, t)
    # Get the state variables
    B = u[1]
    φ = u[2]
    gam_v = @views u[3:11]
    kap_v = @views u[12:20]
    γ_e = reshape(gam_v, (ndim, ndim))
    κ_e = reshape(kap_v, (ndim, ndim))

    # Get the initial values of the generalised stress and strain rates
    @views generalised_strain_rate = u[21:38]
    @views generalised_stress_rate = u[39:56]

    # Calculate the incremental stiffness as a matrix
    incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]

    #= Get the stiffness relationship between the stress rates and the strain rates
    starting with unknown stress to known strain=#
    Euk = incremental_stiffness[.!control, .!control]
    # The unkown stress to unknown strain
    Euu = incremental_stiffness[.!control, control]
    # The known stress to known strain
    Ekk = incremental_stiffness[control, .!control]
    # The known stress to unknown strain
    Eku = incremental_stiffness[control, control]

    # Calculate the unknown strain rates
    epsilon_u = inv(Eku)*(generalised_stress_rate[control] - Ekk*generalised_strain_rate[.!control])

    # Replace unknown strain rate with calculated result
    j = 1
    for i = 1:size(generalised_strain_rate)[1]
        if control[i] == 1
            generalised_strain_rate[i] = epsilon_u[j]
            j = j + 1
        end
    end
    γtotdot = reshape(generalised_strain_rate[1:ndim^2], (ndim, ndim))
    κtotdot = reshape(generalised_strain_rate[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    gam_e = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    kap_e = κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    res_gam = reshape(gam_e, (ndim^2))
    res_kap = reshape(kap_e, (ndim^2))

    du[1] = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[2] = φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    @views du[3:11] = res_gam
    @views du[12:20] = res_kap
    @views du[21:38] = generalised_strain_rate - u[21:38]
    @views du[39:56] = generalised_stress_rate - u[39:56]
end


# Write a Runge-Kutta 4th order funtion for forward integration
function RK4(B, φ, γ_e, κ_e, γtotdot, κtotdot, dt)
    k1B = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1φ = φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1γ = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1κ = κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)

    k2B = Bdot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2φ = φdot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2γ = γedot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2κ = κedot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)

    k3B = Bdot(B + (dt/2)*k2B, φ + (dt/2)k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3φ = φdot(B + (dt/2)*k2B, φ + (dt/2)k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3γ = γedot(B + (dt/2)*k2B, φ + (dt/2)k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3κ = κedot(B + (dt/2)*k2B, φ + (dt/2)k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)

    k4B = Bdot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4φ = φdot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4γ = γedot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4κ = κedot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)

    B_inc = (dt/6)*(k1B + 2*k2B + 2*k3B + k4B)
    φ_inc = (dt/6)*(k1φ + 2*k2φ + 2*k3φ + k4φ)
    γ_e_inc = (dt/6)*(k1γ + 2*k2γ + 2*k3γ + k4γ)
    κ_e_inc = (dt/6)*(k1κ + 2*k2κ + 2*k3κ + k4κ)
    return [B_inc, φ_inc, γ_e_inc, κ_e_inc]
end


#= Create a function that specifies the strains we want for isotropic confinement
plus shear=#
function γ_func21(γ11, γ21)
    γ_e_return = [γ11 γ21 0; γ21 γ11 0; 0 0 γ11]
    return γ_e_return
end


#= Create a function that specifies the yield surface purely as a function of γ21,
where isotropic γ11, B and φ are given =#
function y_γ21(B, φ, γ11, γ21)
    y_return = ymix(B, φ, γ_func21(γ11, γ21), [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
    return y_return
end


#=  We create a function that specifies the yield surface purely as a function of
isotropic γ11 for given B and φ =#
function y_γ11(B, φ, γ11)
    γ_tensor = [γ11 0.0 0.0; 0.0 γ11 0.0; 0.0 0.0 γ11]
    κ_tensor = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    y_return = ymix(B, φ, γ_tensor, κ_tensor)
    return y_return
end


# Write a function that returns the critical value of γ11 for p_crit
function γ11crit(B, φ)
    if linear
        γ11_return = ((1 + ζ*χ(B, φ))/(1 - B))*sqrt((2*Ec)/(9*K*θ_γ))
    else
        # Start with power half scaling
        γ11_return = ((((1 + ζ*χ(B, φ))/(1 - B))^2)*((2*Ec*ε_v_e_ref)/(27*K*θ_γ)))^(1/3)
        # Check if we exceed the region and correct if so
        if 3*γ11_return > ε_v_e_transition
            γ11_return = ((((1 + ζ*χ(B, φ))/(1 - B))^2)*((2*Ec*ε_v_e_ref)/(9*sqrt(3)*K*θ_γ*sqrt(ε_v_e_transition))))^(2/5)
        end
    end
    return γ11_return
end


# We write a function returning the critical pressure
function p_crit(B, φ)
    γ_crit = γ11crit(B, φ)
    γ_tensor = [γ_crit 0.0 0.0; 0.0 γ_crit 0.0; 0.0 0.0 γ_crit]
    p_crit_val = p(B, γ_tensor)
    return p_crit_val
end


# Create a function that returns the current stiffnesses
KG_vec = zeros(Float64, (2))
function KG_func(B, γ_e)::Array{Float64, 1}
    KG_vec[2] = 0.5*(Celastic(γ_e)[1, 2, 1, 2] + Celastic(γ_e)[1, 2, 2, 1])
    KG_vec[1] = Celastic(γ_e)[1, 1, 1, 1] - (4/3)*KG_vec[2]
    return KG_vec
end


# Function to match γ11crit between linear and nonlinear
function γ11match(B, φ, K_linear)
    # Start with p-1/2 scaling
    Kr = sqrt(((1 - B)*p_ref*sqrt(θ_γ)*(K_linear^(3/2)))/((1 + ζ*χ(B, φ))*sqrt(2*Ec)))
    #= Calculate the critical value of γ11 with it and see if it it's above the
    transition pressure, changing Kr if so =#
    implied_ε_v_e_ref = p_ref/Kr
    γ11critval = ((((1 + ζ*χ(B, φ))/(1 - B))^2)*((2*Ec*implied_ε_v_e_ref)/(27*Kr*θ_γ)))^(1/3)
    implied_ε_v_e_transition = sqrt(p_transition*ε_v_e_ref/Kr)
    if 3*γ11critval > implied_ε_v_e_transition
        Kr = ((sqrt(1 - B)*((9*θ_γ)^(1/4))*(p_ref^(3/4))*(K_linear^(5/4)))/(sqrt(1 + ζ*χ(B, φ))*((2*Ec)^(1/4))*sqrt(3)*(p_transition^(1/4))))^(2/3)
    end
    return Kr
end
