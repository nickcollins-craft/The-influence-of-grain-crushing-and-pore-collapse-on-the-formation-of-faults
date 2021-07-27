# A file to hold the model functions

using Base
using TensorOperations
using LinearAlgebra
using NLsolve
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
function mac(x::Float64)::Float64
    if x >= 0
        y = x
    else
        y = 0
    end
    return y
end


# Heaviside function
function Heaviside(x::Float64)::Float64
    if x >= 0.0
        H_val = 1.0
    else
        H_val = 0.0
    end
    return H_val
end


# Volumetric strain function
@tensor function ε_v_e(γ_e::Array{Float64, 2})::Float64
    ε_v = γ_e[k, k]
    return ε_v
end


# Deviatoric strain function
function e_dev(γ_e::Array{Float64, 2})::Array{Float64, 2}
    ε_v_mat = ε_v_e(γ_e)*Matrix(1.0I, ndim, ndim)
    e_e = γ_e - (1.0/3.0)*ε_v_mat
    return e_e
end


# "Volumetric" curvature function
@tensor function κ_v_e(κ_e::Array{Float64, 2})::Float64
    κ_v = κ_e[k, k]
    return κ_v
end


# Deviatoric curvature function
function k_dev(κ_e::Array{Float64, 2})::Array{Float64, 2}
    k_v_mat = κ_v_e(κ_e)*Matrix(1.0I, ndim, ndim)
    k_e = κ_e - (1.0/3.0)*k_v_mat
    return k_e
end


# Elastic length scale
function ell(B::Float64)::Float64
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
@tensor function γ_inv(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    γ_square = g1*e_dev(γ_e)[i, j]*e_dev(γ_e)[i, j] + g2*e_dev(γ_e)[i, j]*e_dev(γ_e)[j, i] + ((ell(B))^2)*(g3*k_dev(κ_e)[i, j]*k_dev(κ_e)[i, j] + g4*k_dev(κ_e)[i, j]*k_dev(κ_e)[j, i])
    γ_val = sqrt(γ_square)
    return γ_val
end


# Minimum porosity function
function φmin(B::Float64)::Float64
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    φ_min_val = α_l*((1-B_use)^l_index)*exp(-l_index*B)
    return φ_min_val
end


# Maximum porosity function
function φmax(B::Float64)::Float64
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    φ_max_val = α_u*((1-B_use)^u_index)*exp(-u_index*B)
    return φ_max_val
end


# Relative porosity function
function χ(B::Float64, φ::Float64)::Float64
    χ_val = (φmax(B) - φ)/(φmax(B) - φmin(B))
    return χ_val
end


# Fill out the Cosserat linear elastic stiffness tensors
Celastic_linear = zeros(Float64, (ndim, ndim, ndim, ndim))
Celastic_nonlinear = zeros(Float64, (ndim, ndim, ndim, ndim))
Delastic_linear = zeros(Float64, (ndim, ndim, ndim, ndim))
Delastic_nonlinear = zeros(Float64, (ndim, ndim, ndim, ndim))
for l = 1:ndim
    for k = 1:ndim
        for j = 1:ndim
            for i = 1:ndim
                Celastic_linear[i, j, k, l] = (K - 2*G/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Celastic_nonlinear[i, j, k, l] = (3*G_bar/2)*(g1*KroneckerDelta(i, k)*KroneckerDelta(j, l) + g2*KroneckerDelta(i, l)*KroneckerDelta(j, k))
                Delastic_linear[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_nonlinear[i, j, k, l] = - (G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (3*G_bar/2)*(g3*KroneckerDelta(i, k)*KroneckerDelta(j, l) + g4*KroneckerDelta(i, l)*KroneckerDelta(j, k))
            end
        end
    end
end


# State a square matrix
kron = Matrix(1.0I, ndim, ndim)


# Elastic stiffness tensor function
function Celastic()::Array{Float64, 4}
    if linear
        return Celastic_linear
    else
        return Celastic_nonlinear
    end
end


# Elastic couple stiffness tensor function
function Delastic()::Array{Float64, 4}
    if linear
        return Delastic_linear
    else
        return Delastic_nonlinear
    end
end


# τ function
function τ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    τval = zeros(Float64, (ndim, ndim))
    if linear
        @tensor begin
            τval[i, j] = (1 - θ_γ*B)*Celastic()[i, j, k, l]*γ_e[k, l]
        end
    else
        τval = s_dev(B, φ, γ_e, κ_e) + p(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return τval
end


function μ(B::Float64, φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    μval = zeros(Float64, (ndim, ndim))
    if linear
        @tensor begin
            μval[i, j] = (1 - θ_κ*B)*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    else
        @tensor begin
            μval[i, j] = ((1 - φ)^3)*ε_v_e(γ_e)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    end
    return μval
end


# Breakage energy
function EB(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        @tensor begin
            eb = (θ_γ/2)*Celastic()[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + (dmax^2)*(θ_κ/2)*Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
        end
    else
        @tensor begin
            eb1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
            eb2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
            eb = ((1 - φ)^3)*ε_v_e(γ_e)*(θ_γ*((K_bar/6)*(ε_v_e(γ_e)^2) + eb1) + θ_κ*(dmax^2)*eb2)
        end
    end
    return eb
end


# Isotropic presure
function p(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        @tensor begin
            p = (1/ndim)*τ(B, φ, γ_e, κ_e)[k, k]
        end
    else
        @tensor begin
            t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
            t_2 = Delastic()[i, j, k, l]κ_e[i, j]*κ_e[k, l]
            p = ((1 - φ)^3)*((K_bar/2)*(1 - θ_γ*B)*(1 + (1 - χ(B, φ))*ε_v_e(γ_e))*(ε_v_e(γ_e)^2)
                + (1 + (3*(1 - χ(B, φ))*ε_v_e(γ_e)))*((1 - θ_γ*B)*t_1 + (dmax^2)*(1 - θ_κ*B)*t_2))
        end
    end
    return p
end


# Isotropic pressure for μ
@tensor function momp(B::Float64, φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Float64
    momp = (1/ndim)*μ(B, φ, γ_e, κ_e)[k, k]
    return momp
end


# Deviator stress
function s_dev(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        pmat = p(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
        s_dev = τ(B, φ, γ_e, κ_e) - pmat
    else
        s_dev = zeros(Float64, (ndim, ndim))
        @tensor begin
            s_dev[i, j] = ((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic()[i, j, k, l]*e_dev(γ_e)[k, l]
        end
    end
    return s_dev
end


# μ deviator stress
function m_dev(B::Float64, φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    mompmat = momp(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    m_dev = μ(B, φ, γ_e, κ_e) - mompmat
    return m_dev
end


# Second deviatoric stress invariant
@tensor function q(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    qsquare = h1*s_dev(B, φ, γ_e, κ_e)[i, j]*s_dev(B, φ, γ_e, κ_e)[i, j] + h2*s_dev(B, φ, γ_e, κ_e)[i, j]*s_dev(B, φ, γ_e, κ_e)[j, i] + (1/(ell(B))^2)*(h3*m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[i, j] + h4*m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[j, i])
    q = sqrt(qsquare)
    return q
end


# Porosity energy
function Eφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        Eφ_val = -1.0*p(B, φ, γ_e, κ_e)/(1 - φ)
    else
        @tensor begin
            t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
            t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
            Eφ_val = ((1 - φ)^2)*((K_bar/2)*(1 - θ_γ*B)*(χ(B, φ)*ε_v_e(γ_e) - 1)*(ε_v_e(γ_e)^2)
                    + (3*χ(B, φ)*ε_v_e(γ_e) - 1)*((1 - θ_γ*B)*t_1 + (dmax^2)*(1 - θ_κ*B)*t_2))
        end
    end
    return Eφ_val
end


# "F" function that indicates dilation
function F(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    # Add a switch for when the integration gives unstable negative values of EB
    if EB(φ, γ_e, κ_e) <= 0.0
        F_val = -ζ*χ(B, φ)
    else
        F_val = sqrt(EB(φ, γ_e, κ_e)/Ec)*(1 - B) - ζ*χ(B, φ)
    end
    return F_val
end


# Yield surface
function ymix(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    ymix = (F(B, φ, γ_e, κ_e)^2) + ((q(B, φ, γ_e, κ_e)/(M*p(B, φ, γ_e, κ_e)))^2) - 1
    return ymix
end


# ω function
function ω(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    ω_val = (π/2)*(1 - χ(B, φ)*Heaviside(F(B, φ, γ_e, κ_e)))
    return ω_val
end


# functions for the flow rules (minus λ), starting with B
function dyΦdEB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    # A switch for unstable values of EB and ω
    if EB(φ, γ_e, κ_e) <= 0.0
        dyΦdEB = 1.0#NaN
    elseif isinf(ω(B, φ, γ_e, κ_e))
        dyΦdEB = 1.0#NaN
    else
        dyΦdEB = 2*mac(F(B, φ, γ_e, κ_e))*((1 - B)*(cos(ω(B, φ, γ_e, κ_e))^2)/sqrt(EB(φ, γ_e, κ_e)*Ec))
    end
    return dyΦdEB
end


# Then φ
function dyΦdEφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    # A switch for unstable values of EB and ω
    if EB(φ, γ_e, κ_e) <= 0.0
        dyΦdEφ = 1.0#NaN
    elseif isinf(ω(B, φ, γ_e, κ_e))
        dyΦdEφ = 1.0#NaN
    else
        dyΦdEφ = 2*F(B, φ, γ_e, κ_e)*((1 - B)/sqrt(EB(φ, γ_e, κ_e)*Ec))*(EB(φ, γ_e, κ_e)/Eφ(B, φ, γ_e, κ_e))*sin(ω(B, φ, γ_e, κ_e))^2
    end
    return dyΦdEφ
end


# Then γ_ij^p
function dyΦdτ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    sbit = s_dev(B, φ, γ_e, κ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, φ, γ_e, κ_e))^2)
    tracepart = (-1.0/3)*(dyΦdEφ(B, φ, γ_e, κ_e)/(1 - φ))*Matrix(1.0I, ndim, ndim)
    dyΦdτ = tracepart + deviatorpart
    return dyΦdτ
end


# Also include e_ij^p on its own
function dyΦds(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    sbit = s_dev(B, φ, γ_e, κ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, φ, γ_e, κ_e))^2)
    return deviatorpart
end


# And κ_ij^p
@tensor function dyΦdμ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dyΦdμ = zeros(Float64, (ndim, ndim))
    dyΦdμ[i, j] = (2*(h3*m_dev(B, φ, γ_e, κ_e)[i, j]+h4*m_dev(B, φ, γ_e, κ_e)[j, i]))/((ell(B)*M*p(B, φ, γ_e, κ_e))^2)
    return dyΦdμ
end


# Now we function a series of helper functions on the way to λ
function dydτ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    sbit = s_dev(B, φ, γ_e, κ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, φ, γ_e, κ_e))^2)
    tracepart = ((-2*(q(B, φ, γ_e, κ_e)^2))/(3*(M^2)*(p(B, φ, γ_e, κ_e)^3)))*Matrix(1.0I, ndim, ndim)
    dydτ = tracepart + deviatorpart
    return dydτ
end


function dydq(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    qpart = 2*q(B, φ, γ_e, κ_e)/((M*p(B, φ, γ_e, κ_e))^2)
    return qpart
end


function dydp(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    ppart = ((-2*(q(B, φ, γ_e, κ_e)^2))/(3*(M^2)*(p(B, φ, γ_e, κ_e)^3)))
    return ppart
end


@tensor function dydμ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dydμ = zeros(Float64, (ndim, ndim))
    dydμ[i, j] = (2/((ell(B)*M*p(B, φ, γ_e, κ_e))^2))*(h3*m_dev(B, φ, γ_e, κ_e)[i, j] + h4*m_dev(B, φ, γ_e, κ_e)[j, i])
    return dydμ
end


function dydEB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    # A switch for unstable values of EB
    if EB(φ, γ_e, κ_e) <= 0.0
        dydEB = 0.0
    else
        dydEB = ((1 - B)/sqrt(EB(φ, γ_e, κ_e)*Ec))*F(B, φ, γ_e, κ_e)
    end
    return dydEB
end


function dydB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    # A switch for unstable values of EB
    if EB(φ, γ_e, κ_e) <= 0.0
        dydB = 0.0
    else
        dydB = -2*sqrt(EB(φ, γ_e, κ_e)/Ec)*F(B, φ, γ_e, κ_e)
    end
    return dydB
end


function dydχ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    dydχ = -2*ζ*F(B, φ, γ_e, κ_e)
    return dydχ
end


function dτdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2},  κ_e::Array{Float64, 2})::Array{Float64, 4}
    dτdγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        dτdγ = (1 - θ_γ*B)*Celastic()
    else
        dpdedeγ = zeros(Float64, (ndim, ndim))
        dsdedeγ = zeros(Float64, (ndim, ndim, ndim, ndim))
        dedγ = zeros(Float64, (ndim, ndim, ndim, ndim))
        dummy = Matrix(1.0I, ndim, ndim)
        # Have to manually create the higher order identity
        dummy2 = zeros(Float64, (ndim, ndim, ndim, ndim))
        for l in 1:ndim
            for k in 1:ndim
                for j in 1:ndim
                    for i in 1:ndim
                        dummy2[i, j, k, l] = KroneckerDelta(i, j)*KroneckerDelta(j, l)
                    end
                end
            end
        end
        dpdεdεdγ = dpdε(B, φ, γ_e, κ_e)*dummy
        @tensor begin
            # DO I NEED A X2 FACTOR??????
            dedγ[i, j, k, l] = dummy2[i, k, j, l] - (1/ndim)*dummy2[i, j, k, l]
            dpdedeγ[k, l] = dpde(B, φ, γ_e)[i, j]*dedγ[i, j, k, l]
            dsdedeγ[i, j, k, l] = dsde(B, φ, γ_e)[i, j, m, n]*dedγ[m, n, k, l]
            dτdγ[i, j, k, l] = dsdε(B, φ, γ_e)[i, j]*dummy[k, l] + dsdedeγ[i, j, k, l] + dpdεdεdγ[k, l]*dummy[i, j] + dpdedeγ[k, l]*dummy[i, j]
        end
    end
    return dτdγ
end


function dτdκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    dτdκ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        return dτdκ
    else
        @tensor begin
            # Include x2 factor (I THINK THAT THIS IS NECESSARY! FURTHER THOUGH REQUIRED THOUGH!)
            dτdκ[i, j, k, l] = 2*dpdκ(B, φ, γ_e, κ_e)[k, l]*Matrix(1.0I, ndim, ndim)[i, j]
        end
        return dτdκ
    end
end


function dτdB(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dτdB = zeros(Float64, (ndim, ndim))
    if linear
        @tensor begin
            dτdB[i, j] = -θ_γ*Celastic()[i, j, k, l]*γ_e[k, l]
        end
    else
        dτdB = dsdB(φ, γ_e) + dpdB(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return dτdB
end


function dτdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dτdφ = zeros(Float64, (ndim, ndim))
    if linear
        return dτdφ
    else
        dτdφ = dsdφ(B, φ, γ_e) + dpdφ(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
        return dτdφ
    end
end


function dqds(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dqds = (1/q(B, φ, γ_e, κ_e))*(h1*s_dev(B, φ, γ_e, κ_e) + h2*transpose(s_dev(B, φ, γ_e, κ_e)))
    return dqds
end


function dqdμ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dqdμ = (1/q(B, φ, γ_e, κ_e))*(1/((dmax^2)*(1 - θ_κ*B)))*(h3*m_dev(B, φ, γ_e, κ_e) + h4*transpose(m_dev(B, φ, γ_e, κ_e)))
    return dqdμ
end


@tensor function dqdB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    first_contraction = m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[i, j]
    second_contraction = m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[j, i]
    dqdB = (1/(2*q(B, φ, γ_e, κ_e)))*(θ_κ/((dmax^2)*(1 - θ_κ*B)^2))*(h3*first_contraction + h4*second_contraction)
    return dqdB
end


@tensor function dsdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdφ = zeros(Float64, (ndim, ndim))
    dsdφ[i, j] = -3*((1 - φ)^2)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic()[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdφ
end


@tensor function dsdB(φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdB = zeros(Float64, (ndim, ndim))
    dsdB[i, j] = -θ_γ*((1 - φ)^3)*Celastic()[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdB
end


@tensor function dsdε(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdε = zeros(Float64, (ndim, ndim))
    dsdε[i, j] = ((1 - φ)^3)*(1 - θ_γ*B)*Celastic()[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdε
end


function dsde(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 4}
    dsde = ((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic()
    return dsde
end


@tensor function dpdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dpdφ = -3*((1 - φ)^2)*((K_bar/2)*(1 - θ_γ*B)*(1 + (1 - χ(B, φ))*ε_v_e(γ_e))*(ε_v_e(γ_e)^2)
            + (1 + 3*(1 - χ(B, φ))*ε_v_e(γ_e))*((1 - θ_γ*B)*t_1 + (dmax^2)*(1 - θ_κ*B)*t_2))
    return dpdφ
end


@tensor function dpdχ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dpdχ = ((1 - φ)^3)*(-(K_bar/2)*(1 - θ_γ*B)*(ε_v_e(γ_e)^3) - ε_v_e(γ_e)*((1 - θ_γ*B)*t_1 + (dmax^2)*(1 - θ_κ*B)*t_2))
    return dpdχ
end


@tensor function dpdB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dpdB = ((1 - φ)^3)*(-θ_γ*(K_bar/2)*(1 + (1 - χ(B, φ))*ε_v_e(γ_e))*(ε_v_e(γ_e)^2) + (1 + 3*(1 - χ(B, φ))*ε_v_e(γ_e))*(-θ_γ*t_1 - θ_κ*(dmax^2)*t_2))
    return dpdB
end


@tensor function dpdε(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dpdε = ((1 - φ)^3)*((K_bar/2)*(1 - θ_γ*B)*(2 + 3*(1 - χ(B, φ))*ε_v_e(γ_e))*ε_v_e(γ_e)
            + 3*(1 - χ(B, φ))*((1 - θ_γ*B)*t_1 + (dmax^2)*(1 - θ_κ*B)*t_2))
    return dpdε
end


@tensor function dpde(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dpde = zeros(Float64, (ndim, ndim))
    dpde[k, l] = 2*((1 - φ)^3)*(1 + 3*(1 - χ(B, φ))*ε_v_e(γ_e))*(1 - θ_γ*B)*Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]
    return dpde
end


@tensor function dpdκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dpdκ = zeros(Float64, (ndim, ndim))
    dpdκ[k, l] = 2*((1 - φ)^3)*(1 + 3*(1 - χ(B, φ))*ε_v_e(γ_e))*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[i, j]
    return dpdκ
end


function dμdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    dμdγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        return dμdγ
    else
        @tensor begin
            dμdγ[i, j, k, l] = ((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, m, n]*κ_e[m, n]*Matrix(1.0I, ndim, ndim)[k, l]
        end
        return dμdγ
    end
end


@tensor function dμdε(B::Float64, φ::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dμdε = zeros(Float64, (ndim, ndim))
    dμdε[i, j] = ((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
    return dμdε
end


function dμdκ(B::Float64, φ::Float64, γ_e::Array{Float64})::Array{Float64, 4}
    if linear
        dμdκ = (dmax^2)*(1 - θ_κ*B)*Delastic()
    else
        dμdκ = ((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_κ*B)*(dmax^2)*Delastic()
    end
    return dμdκ
end


function dμdB(φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dμdB = zeros(Float64, (ndim, ndim))
    if linear
        @tensor begin
            dμdB[i, j] = -θ_κ*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    else
        @tensor begin
            dμdB[i, j] = -((1 - φ)^3)*ε_v_e(γ_e)*θ_κ*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    end
    return dμdB
end


function dμdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dμdφ = zeros(Float64, (ndim, ndim))
    if linear
        return dμdφ
    else
        @tensor begin
            dμdφ[i, j] = -3*((1 - φ)^2)*ε_v_e(γ_e)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
        return dμdφ
    end
end


@tensor function dEBdγ(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dEBdγ = zeros(Float64, (ndim, ndim))
    # Already includes x2 factor, for elastic tensor derivative as well
    dEBdγ[i, j] = θ_γ*Celastic()[i, j, k, l]*γ_e[k, l]
    return dEBdγ
end


@tensor function dEBdε(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dEBdε = ((1 - φ)^3)*(θ_γ*((K_bar/2)*ε_v_e(γ_e)^2 + t_1) + θ_κ*(dmax^2)*t_2)
    return dEBdε
end


@tensor function dEBde(φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dEBdε = zeros(Float64, (ndim, ndim))
    dEBdε[k, l] = 2*((1 - φ)^3)*θ_γ*ε_v_e(γ_e)*Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]
    return dEBdε
end


function dEBdκ(φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dEBdκ = zeros(Float64, (ndim, ndim))
    # Already include x2 factor
    if linear
        @tensor begin
            dEBdκ[i, j] = (dmax^2)*θ_κ*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    else
        @tensor begin
            dEBdκ[i, j] = 2*((1 - φ)^3)*ε_v_e(γ_e)*θ_κ*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    end
    return dEBdκ
end


function dEBdφ(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        @tensor begin
            d1 = Celastic()[i, j, k, l]*γ_e[i, j]*γ_e[k, l]
            d2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
            dEBdφ = -3*((1 - φ)^2)*ε_v_e(γ_e)*(θ_γ*d1 + θ_κ*(dmax^2)*d2)
        end
    else
        @tensor begin
            t_1 = Celastic()[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
            t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
            dEBdφ = -3*((1 - φ)^2)*ε_v_e(γ_e)*(θ_γ*((K/6)*ε_v_e(γ_e)^2 + t_1) + θ_κ*(dmax^2)*t_2)
        end
    end
    return dEBdφ
end


function dχdφ(B::Float64)::Float64
    dχdφ = -1.0/(φmax(B) - φmin(B))
    return dχdφ
end


function dχdB(B::Float64, φ::Float64)::Float64
    if B < 0.0
        B_use = 0.0
    elseif B > 1.0
        B_use = 1.0
    else
        B_use = B
    end
    top = φmax(B_use) - φ
    top_dev = -α_u*u_index*exp(-u_index*B_use)*((1 - B_use)^(u_index - 1) + (1 - B_use)^u_index)
    bottom = φmax(B_use) - φmin(B_use)
    bottom_dev = -α_u*u_index*exp(-u_index*B_use)*((1 - B_use)^(u_index - 1) + (1 - B_use)^u_index) + α_l*l_index*exp(-l_index*B_use)*((1 - B_use)^(l_index - 1) + (1 - B_use)^l_index)
    dχdB = (top_dev*bottom - top*bottom_dev)/(bottom^2)
    return dχdB
end


function dφedotdεvedot(B::Float64, φ::Float64)::Float64
    dφedotdεvedot = -(1 - χ(B, φ))*(1 - φ)
    return dφedotdεvedot
end


function dφedotdγedot(B::Float64, φ::Float64)::Array{Float64, 2}
    dφedotdγedot = dφedotdεvedot(B, φ)*Matrix(1.0I, ndim, ndim)
    return dφedotdγedot
end


# Write the helper functions "A_x" for the plastic multiplier when we decompose into volumetric and deviatoric
function A_1(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    part_1 = dydEB(B, φ, γ_e, κ_e)*(dEBdφ(φ, γ_e, κ_e)*dφedotdεvedot(B, φ) + dEBdε(φ, γ_e, κ_e))
    part_2 = dydχ(B, φ, γ_e, κ_e)*dχdφ(B)*dφedotdεvedot(B, φ)
    s_ij_collection = dsdφ(B, φ, γ_e)*dφedotdεvedot(B, φ) + dsdε(B, φ, γ_e)
    m_ij_collection = dμdφ(B, φ, γ_e, κ_e)*dφedotdεvedot(B, φ) + dμdε(B, φ, κ_e)
    # We add an if condition for when q = 0, so that we don't NaN
    if q(B, φ, γ_e, κ_e) == 0
        part_3a = (2/((M*p(B, φ, γ_e, κ_e))^2))*(h1*s_dev(B, φ, γ_e, κ_e) + h2*transpose(s_dev(B, φ, γ_e, κ_e)))
        part_3b = (2/((M*p(B, φ, γ_e, κ_e))^2))*((1/((dmax^2)*(1 - θ_κ*B)))*(h3*m_dev(B, φ, γ_e, κ_e) + h4*transpose(m_dev(B, φ, γ_e, κ_e))))
        @tensor begin
            first_contraction = part_3a[i, j]*s_ij_collection[i, j]
            second_contraction = part_3b[i, j]*m_ij_collection[i, j]
        end
        part_3 = first_contraction + second_contraction
    else
        @tensor begin
            first_contraction = dqds(B, φ, γ_e, κ_e)[i, j]*s_ij_collection[i, j]
            second_contraction = dqdμ(B, φ, γ_e, κ_e)[i, j]*m_ij_collection[i, j]
        end
        part_3 = dydq(B, φ, γ_e, κ_e)*(first_contraction + second_contraction)
    end
    part_4 = dydp(B, φ, γ_e, κ_e)*(dφedotdεvedot(B, φ)*(dpdφ(B, φ, γ_e, κ_e) + dpdχ(B, φ, γ_e, κ_e)*dχdφ(B)) + dpdε(B, φ, γ_e, κ_e))
    A_1 = part_1 + part_2 + part_3 + part_4
    return A_1
end


@tensor function A_2(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    A_2 = zeros(Float64, (ndim, ndim))
    A_2[k, l] = dydEB(B, φ, γ_e, κ_e)*dEBde(φ, γ_e)[k, l] + dydq(B, φ, γ_e, κ_e)*dqds(B, φ, γ_e, κ_e)[i, j]*dsde(B, φ, γ_e)[i, j, k, l] + dydp(B, φ, γ_e, κ_e)*dpde(B, φ, γ_e)[k, l]
    return A_2
end


@tensor function A_3(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    A_3 = zeros(Float64, (ndim, ndim))
    A_3[k, l] = dydEB(B, φ, γ_e, κ_e)*dEBdκ(φ, γ_e, κ_e)[k, l] + dydq(B, φ, γ_e, κ_e)*dqdμ(B, φ, γ_e, κ_e)[i, j]*dμdκ(B, φ, γ_e)[i, j, k, l] + dydp(B, φ, γ_e, κ_e)*dpdκ(B, φ, γ_e, κ_e)[k, l]
    return A_3
end


@tensor function A_4(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = dEBde(φ, γ_e)[k, l]*dyΦds(B, φ, γ_e, κ_e)[k, l]
    t_2 = dEBdκ(φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    A_4 = dydEB(B, φ, γ_e, κ_e)*(-dEBdφ(φ, γ_e, κ_e)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e)) - (1/(1 - φ))*dEBdε(φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
        + t_1 + t_2)
    return A_4
end


function A_5(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = zeros(Float64, (ndim, ndim))
    t_2 = zeros(Float64, (ndim, ndim))
    @tensor begin
        t_1[i, j] = dsde(B, φ, γ_e)[i, j, k, l]*dyΦds(B, φ, γ_e, κ_e)[k, l]
        t_2[i, j] = dμdκ(B, φ, γ_e)[i, j, k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    end
    s_ij_collection = -1.0*dsdφ(B, φ, γ_e)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e))
                    - (1/(1 - φ))*dsdε(B, φ, γ_e)*dyΦdEφ(B, φ, γ_e, κ_e) - dsdB(φ, γ_e)*dyΦdEB(B, φ, γ_e, κ_e) + t_1
    m_ij_collection = -1.0*dμdφ(B, φ, γ_e, κ_e)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e))
                    - (1/(1 - φ))*dμdε(B, φ, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e) - dμdB(φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e) + t_2
    # These lines are dydq*dqds and dydq*dqdμ, written out so we don't NaN at q == 0
    part_1a = (2/((M*p(B, φ, γ_e, κ_e))^2))*(h1*s_dev(B, φ, γ_e, κ_e) + h2*transpose(s_dev(B, φ, γ_e, κ_e)))
    part_1b = (2/((M*p(B, φ, γ_e, κ_e))^2))*((1/((dmax^2)*(1 - θ_κ*B)))*(h3*m_dev(B, φ, γ_e, κ_e) + h4*transpose(m_dev(B, φ, γ_e, κ_e))))
    @tensor begin
        first_contraction = part_1a[i, j]*s_ij_collection[i, j]
        second_contraction = part_1b[i, j]*m_ij_collection[i, j]
    end
    part_1 = first_contraction + second_contraction
    # Now writing out dydq*dqdB, again to avoid the NaNs
    @tensor begin
        third_contraction = m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[i, j]
        fourth_contraction = m_dev(B, φ, γ_e, κ_e)[i, j]*m_dev(B, φ, γ_e, κ_e)[j, i]
    end
    part_2 = (1/((M*p(B, φ, γ_e, κ_e))^2))*(θ_κ/((dmax^2)*(1 - θ_κ*B)^2))*(h3*third_contraction + h4*fourth_contraction)
    # First contraction and second contraction already contain dydq multiplies,
    # so we ignore the brackets in A_5 as written and just apply it to the last
    # (breakage-related) term
    A_5 = first_contraction + second_contraction - part_2*dyΦdEB(B, φ, γ_e, κ_e)
    return A_5
end


@tensor function A_6(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    first_contraction = dpde(B, φ, γ_e)[k, l]*dyΦds(B, φ, γ_e, κ_e)[k, l]
    second_contraction = dpdκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    A_6 = dydp(B, φ, γ_e, κ_e)*(-dpdφ(B, φ, γ_e, κ_e)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e)) - (1/(1 - φ))*dpdε(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
        - dpdB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e) - dpdχ(B, φ, γ_e, κ_e)*(dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e) + dχdφ(B)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e)))
        + first_contraction + second_contraction)
    return A_6
end


function A_7(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    A_7 = dydB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return A_7
end


function A_8(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    A_8 = dydχ(B, φ, γ_e, κ_e)*(dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e) + dχdφ(B)*((1/(1 - φ))*dφedotdεvedot(B, φ)*dyΦdEφ(B, φ, γ_e, κ_e) + dyΦdEφ(B, φ, γ_e, κ_e)))
    return A_8
end


@tensor function γstresspart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γstresspart = zeros(Float64, (ndim, ndim))
    γstresspart[k, l] = dydτ(B, φ, γ_e, κ_e)[i, j]*(dτdγ(B, φ, γ_e, κ_e)[i, j, k, l] + dτdφ(B, φ, γ_e, κ_e)[i, j]*dφedotdγedot(B, φ)[k, l])
    return γstresspart
end


@tensor function γcouplepart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γcouplepart = zeros(Float64, (ndim, ndim))
    γcouplepart[k, l] = dydμ(B, φ, γ_e, κ_e)[i, j]*(dμdγ(B, φ, γ_e, κ_e)[i, j, k, l] + dμdφ(B, φ, γ_e, κ_e)[i, j]*dφedotdγedot(B, φ)[k, l])
    return γcouplepart
end


function γenergypart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γenergypart = dydEB(B, φ, γ_e, κ_e)*(dEBdγ(φ, γ_e, κ_e) + dEBdφ(φ, γ_e, κ_e)*dφedotdγedot(B, φ))
    return γenergypart
end


function γporositypart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γporosity = dydχ(B, φ, γ_e, κ_e)*dχdφ(B)*dφedotdγedot(B, φ)
    return γporosity
end


function γpart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        γpart = γstresspart(B, φ, γ_e, κ_e) + γenergypart(B, φ, γ_e, κ_e) + γporositypart(B, φ, γ_e, κ_e)
    else
        dummy = Matrix(1.0I, ndim, ndim)
        @tensor begin
            tensor_product = A_2(B, φ, γ_e, κ_e)[k, l]*dummy[k, l]
        end
        A_w = A_1(B, φ, γ_e, κ_e) - (1/ndim)*tensor_product
        γpart = A_w*Matrix(1.0I, ndim, ndim) + A_2(B, φ, γ_e, κ_e)
    end
    return γpart
end


@tensor function κstresspart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κstresspart = zeros(Float64, (ndim, ndim))
    κstresspart[k ,l] = dydτ(B, φ, γ_e, κ_e)[i, j]*dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]
    return κstresspart
end


@tensor function κcouplepart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κcouplepart = zeros(Float64, (ndim, ndim))
    κcouplepart[k, l] = dydμ(B, φ, γ_e, κ_e)[i, j]*dμdκ(B, φ, γ_e)[i, j, k, l]
    return κcouplepart
end


function κenergypart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κenergypart = dydEB(B, φ, γ_e, κ_e)*dEBdκ(φ, γ_e, κ_e)
    return κenergypart
end


function κpart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        κpart = κcouplepart(B, φ, γ_e, κ_e) + κenergypart(B, φ, γ_e, κ_e)
    else
        κpart = A_3(B, φ, γ_e, κ_e)
    end
    return κpart
end


function AIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    AIJ = zeros(Float64, (ndim, ndim))
    part_1 = zeros(Float64, (ndim, ndim))
    part_2 = zeros(Float64, (ndim, ndim))
    part_3 = zeros(Float64, (ndim, ndim))
    @tensor begin
        contraction_tensor1 = dφedotdγedot(B, φ)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        part_1[i, j] = dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        part_2[i, j] = dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        part_3[i, j] = dτdφ(B, φ, γ_e, κ_e)[i, j]*(contraction_tensor1 - dyΦdEφ(B, φ, γ_e, κ_e))
    end
    AIJ = part_1 + part_2 + part_3
    return AIJ
end


function BIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    BIJ = dτdB(φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return BIJ
end


@tensor function stresspart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    stresspart = dydτ(B, φ, γ_e, κ_e)[i, j]*(AIJ(B, φ, γ_e, κ_e)[i, j] - BIJ(B, φ, γ_e, κ_e)[i, j])
    return stresspart
end


function CIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    CIJ = zeros(Float64, (ndim, ndim))
    CIJ1 = zeros(Float64, (ndim, ndim))
    CIJ2 = zeros(Float64, (ndim, ndim))
    CIJ3 = zeros(Float64, (ndim, ndim))
    @tensor begin
        contraction_tensor2 = dφedotdγedot(B, φ)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        CIJ1[i, j] = dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        CIJ2[i, j] = dμdκ(B, φ, γ_e)[i, j, k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        CIJ3[i, j] = dμdφ(B, φ, γ_e, κ_e)[i, j]*(contraction_tensor2 - dyΦdEφ(B, φ, γ_e, κ_e))
    end
    CIJ = CIJ1 + CIJ2 +CIJ3
    return CIJ
end


function DIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    DIJ = dμdB(φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return DIJ
end


@tensor function couplepart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    couplepart = dydμ(B, φ, γ_e, κ_e)[i, j]*(CIJ(B, φ, γ_e, κ_e)[i, j] - DIJ(B, φ, γ_e, κ_e)[i, j])
    return couplepart
end


@tensor function EIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    EIJ = dEBdγ(φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    return EIJ
end


@tensor function FIJ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    FIJ1 = dEBdκ(φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    FIJ2 = dEBdφ(φ, γ_e, κ_e)*dφedotdγedot(B, φ)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    FIJ3 = - dEBdφ(φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    FIJ = FIJ1 + FIJ2 + FIJ3
    return FIJ
end


function energypart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    energypart = dydEB(B, φ, γ_e, κ_e)*(EIJ(B, φ, γ_e, κ_e) + FIJ(B, φ, γ_e, κ_e))
    return energypart
end


function breakagepart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    breakagepart = dydB(B, φ, γ_e, κ_e)*dyΦdEB(B, φ, γ_e, κ_e)
    return breakagepart
end


@tensor function porositypart(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    contraction_tensor = dφedotdγedot(B, φ)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    porositypart = dydχ(B, φ, γ_e, κ_e)*(dχdφ(B)*(contraction_tensor - dyΦdEφ(B, φ, γ_e, κ_e)) - dχdB(B, φ)*dyΦdEB(B, φ, γ_e, κ_e))
    return porositypart
end


function λdenom(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        λdenom = stresspart(B, φ, γ_e, κ_e) + couplepart(B, φ, γ_e, κ_e) + energypart(B, φ, γ_e, κ_e) + porositypart(B, φ, γ_e, κ_e) - breakagepart(B, φ, γ_e, κ_e)
    else
        λdenom = A_4(B, φ, γ_e, κ_e) + A_5(B, φ, γ_e, κ_e) + A_6(B, φ, γ_e, κ_e) - A_7(B, φ, γ_e, κ_e) - A_8(B, φ, γ_e, κ_e)
    end
    return λdenom
end


function λγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    λγ = γpart(B, φ, γ_e, κ_e)/λdenom(B, φ, γ_e, κ_e)
    return λγ
end


function λκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    λκ = κpart(B, φ, γ_e, κ_e)/λdenom(B, φ, γ_e, κ_e)
    return λκ
end


# Finally we function the plastic multiplier λ
@tensor function λfunc(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    λfunc = λγ(B, φ, γ_e, κ_e)[i, j]*γtotdot[i, j] + λκ(B, φ, γ_e, κ_e)[i, j]*κtotdot[i, j]
    return λfunc
end


# We can now write the flow rules explicitly
function Bdot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    bdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)
    return bdot
end


function φpdot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    φpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e)
    return φpdot
end


function γpdot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    γpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdτ(B, φ, γ_e, κ_e)
    return γpdot
end


function κpdot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    κpdot = mac(λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdμ(B, φ, γ_e, κ_e)
    return κpdot
end


# Now we write the incremental tensors in h²plasticity form
function Eep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Eep = zeros(Float64, (ndim, ndim, ndim, ndim))
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = 1 - third_contraction_a
    end
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e)*λγ(B, φ, γ_e, κ_e)
    @tensor begin
        Eep[i, j, k, l] = dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        Eep[i, j, k, l] = Eep[i, j, k, l] + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)*dτdB(φ, γ_e, κ_e)[i, j]*λγ(B, φ, γ_e, κ_e)[k, l] + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return Eep
end


function Fep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Fep = zeros(Float64, (ndim, ndim, ndim, ndim))
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    end
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        Fep[i, j, k, l] = dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        Fep[i, j, k, l] = Fep[i, j, k, l] + dτdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return Fep
end


function Kep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Kep = zeros(Float64, (ndim, ndim, ndim, ndim))
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = 1 - third_contraction_a
    end
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        Kep[i, j, k, l] = dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dμdκ(B, φ, γ_e)[i, j, k, l]*second_contraction
        Kep[i, j, k, l] = Kep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return Kep
end


function Mep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Mep = zeros(Float64, (ndim, ndim, ndim, ndim))
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    end
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        Mep[i, j, k, l] = dμdκ(B, φ, γ_e)[i, j, k, l]*first_contraction - dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        Mep[i, j, k, l] = Mep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return Mep
end


# It is convenient to write the evolution laws for the state variables other than B
function γedot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    γedot = γtotdot - γpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    return γedot
end


function κedot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    κedot = κtotdot - κpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    return κedot
end


@tensor function φedot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    ε_v_e_dot = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)[k, k]
    φ_e_dot = -(1 - χ(B, φ))*(1 - φ)*ε_v_e_dot
    return φ_e_dot
end


function φdot(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    if linear
        φdot_tot = φpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    else
        φdot_tot = φedot(B, φ, γ_e, κ_e, γtotdot, κtotdot) + φpdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    end
    return φdot_tot
end


# We write a function returning the rotational moment of inertia
function I_rotational(B::Float64, φ::Float64)::Float64
    I_val = (1 - φ)*(π/60)*(1-θ_I*B)*ρ*(dmax^5)
    return I_val
end


#= We also write the multiplier λ determined by the "updated consistency
condition" per Einav, Puzrin & Houlsby (2003). We will put the δ_A with the part
of λ that goes with the strains=#
function λγ_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 2}
    λγ = γpart(B, φ, γ_e, κ_e)/λdenom(B, φ, γ_e, κ_e)
    return λγ
end


@tensor function λfunc_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Float64
    λfunc = λγ_updated(B, φ, γ_e, κ_e, δ_A)[i, j]*γtotdot[i, j] + λκ(B, φ, γ_e, κ_e)[i, j]*κtotdot[i, j]
    λfunc = λfunc + δ_A/λdenom(B, φ, γ_e, κ_e)
    return λfunc
end


# We can now write the flow rules explicitly
function Bdot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Float64
    bdot = mac(λfunc_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)
    return bdot
end


function φpdot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Float64
    φpdot = mac(λfunc_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e)
    return φpdot
end


function γpdot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 2}
    γpdot = mac(λfunc_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdτ(B, φ, γ_e, κ_e)
    return γpdot
end


function κpdot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 2}
    κpdot = mac(λfunc_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A))*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdμ(B, φ, γ_e, κ_e)
    return κpdot
end


# Now we write the incremental tensors in h²plasticity form
@tensor function Eep_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 4}
    Eep = zeros(Float64, (ndim, ndim, ndim, ndim))
    first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    first_contraction = 1 - first_contraction_a
    second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    third_contraction = 1 - third_contraction_a
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)*dyΦdEφ(B, φ, γ_e, κ_e)
    Eep[i, j, k, l] = dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
    Eep[i, j, k, l] = Eep[i, j, k, l] + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)*dτdB(φ, γ_e, κ_e)[i, j]*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l] + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    return Eep
end


@tensor function Fep_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Fep = zeros(Float64, (ndim, ndim, ndim, ndim))
    first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    first_contraction = 1 - first_contraction_a
    second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    Fep[i, j, k, l] = dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
    Fep[i, j, k, l] = Fep[i, j, k, l] + dτdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    return Fep
end


@tensor function Kep_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 4}
    Kep = zeros(Float64, (ndim, ndim, ndim, ndim))
    first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    first_contraction = 1 - first_contraction_a
    second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    third_contraction = 1 - third_contraction_a
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    Kep[i, j, k, l] = dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dμdκ(B, φ, γ_e)[i, j, k, l]*second_contraction
    Kep[i, j, k, l] = Kep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ_updated(B, φ, γ_e, κ_e, δ_A)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    return Kep
end


@tensor function Mep_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Mep = zeros(Float64, (ndim, ndim, ndim, ndim))
    first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
    first_contraction = 1 - first_contraction_a
    second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    Mep[i, j, k, l] = dμdκ(B, φ, γ_e)[i, j, k, l]*first_contraction - dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
    Mep[i, j, k, l] = Mep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    return Mep
end


# It is convenient to write the evolution laws for the state variables other than B
function γedot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 2}
    γedot = γtotdot - γpdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    return γedot
end


function κedot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Array{Float64, 2}
    κedot = κtotdot - κpdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    return κedot
end


@tensor function φedot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Float64
    ε_v_e_dot = γedot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)[k, k]
    φ_e_dot = -(1- χ(B, φ))*(1 - φ)*ε_v_e_dot
    return φ_e_dot
end


function φdot_updated(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2}, δ_A::Float64)::Float64
    if linear
        φdot_tot = φpdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    else
        φdot_tot = φedot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A) + φpdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    end
    return φdot_tot
end



# We write a function that returns the matrix between the known stress rates and known strain rates
function Ekk_func(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, control)::Array{Float64, 2}
    # Get the incremental stiffness
    incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]
    Ekk = incremental_stiffness[control, .!control]
    return Ekk
end


# We write a function that returns the inverse of the matrix between the known stress rates and the unknown strain rates
function Eku_inv_func(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, control)::Array{Float64, 2}
    incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]
    Eku = inv(incremental_stiffness[control, control])
    return Eku
end


# We write a function that returns the matrix between the known stress rates and the unknown strain rates
function Eku_func(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, control)::Array{Float64, 2}
    incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]
    Eku = incremental_stiffness[control, control]
    return Eku
end


# We write a function that returns the residual vector for non-linear stress control
function stress_rate_residual!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, ε_u, ε_k, stress_rates, control, dt)::Array{Float64, 1}
    σ_k = stress_rates[control]
    ε_dot = zeros(Float64, (18))
    ε_dot[control] = ε_u
    ε_dot[.!control] = ε_k
    γdot = reshape(ε_dot[1:9], (ndim, ndim))
    κdot = reshape(ε_dot[10:18], (ndim, ndim))
    # Project forward
    state_inc = RK4(B, φ, γ_e, κ_e, γdot, κdot, dt)
    B_guess = B + state_inc[1]
    φ_guess = φ + state_inc[2]
    γ_e_guess = γ_e + state_inc[3]
    κ_e_guess = κ_e + state_inc[4]
    # Calculate the incremental stiffness matrix given the forward projection
    incremental_stiffness = [[reshape(Eep(B_guess, φ_guess, γ_e_guess, κ_e_guess), (ndim^2, ndim^2)) reshape(Fep(B_guess, φ_guess, γ_e_guess, κ_e_guess), (ndim^2, ndim^2))]; [reshape(Kep(B_guess, φ_guess, γ_e_guess, κ_e_guess), (ndim^2, ndim^2)) reshape(Mep(B_guess, φ_guess, γ_e_guess, κ_e_guess), (ndim^2, ndim^2))]]
    # Calculate the incremental stress rate given the incremental strain rate
    σ_dot_guess = incremental_stiffness*ε_dot
    # σ_guess = vcat(reshape(τ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)), reshape(μ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)))
    # σ_current = vcat(reshape(τ(B, φ, γ_e, κ_e), (9)), reshape(μ(B, φ, γ_e, κ_e), (9)))
    # linearised_stress_rates = (σ_guess[control] - σ_current[control])/dt
    residual = σ_dot_guess[control] - σ_k
    #residual = Ekk_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_k + Eku_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_u - linearised_stress_rates
    #residual = Ekk_func(B, φ, γ_e, κ_e, control)*ε_k + Eku_func(B, φ, γ_e, κ_e, control)*ε_u - linearised_stress_rates
    #residual = ε_u - Eku_inv_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*(σ_k - Ekk_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_k)
end


function stress_rate_residual_updated!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, δ_A, ε_u, ε_k, stress_rates, control, dt)::Array{Float64, 1}
    σ_k = stress_rates[control]
    ε_dot = zeros(Float64, (18))
    ε_dot[control] = ε_u
    ε_dot[.!control] = ε_k
    γdot = reshape(ε_dot[1:9], (ndim, ndim))
    κdot = reshape(ε_dot[10:18], (ndim, ndim))
    state_inc = RK4_updated(B, φ, γ_e, κ_e, γdot, κdot, δ_A, dt)
    B_guess = B + state_inc[1]
    φ_guess = φ + state_inc[2]
    γ_e_guess = γ_e + state_inc[3]
    κ_e_guess = κ_e + state_inc[4]
    σ_guess = vcat(reshape(τ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)), reshape(μ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)))
    σ_current = vcat(reshape(τ(B, φ, γ_e, κ_e), (9)), reshape(μ(B, φ, γ_e, κ_e), (9)))
    linearised_stress_rates = (σ_guess[control] - σ_current[control])/dt
    residual = linearised_stress_rates - σ_k
    #residual = Ekk_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_k + Eku_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_u - linearised_stress_rates
    #residual = Ekk_func(B, φ, γ_e, κ_e, control)*ε_k + Eku_func(B, φ, γ_e, κ_e, control)*ε_u - linearised_stress_rates
    #residual = ε_u - Eku_inv_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*(σ_k - Ekk_func(B_guess, φ_guess, γ_e_guess, κ_e_guess, control)*ε_k)
end


function stress_rate_yield_residual!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, ε_u_extended, ε_k, stress_rates, control, dt)::Array{Float64, 1}
    σ_k = stress_rates[control]
    ε_u = ε_u_extended[1:end-1]
    ε_dot = zeros(Float64, (18))
    ε_dot[control] = ε_u
    ε_dot[.!control] = ε_k
    γdot = reshape(ε_dot[1:9], (ndim, ndim))
    κdot = reshape(ε_dot[10:18], (ndim, ndim))
    state_inc = RK4(B, φ, γ_e, κ_e, γdot, κdot, dt)
    B_guess = B + state_inc[1]
    φ_guess = φ + state_inc[2]
    γ_e_guess = γ_e + state_inc[3]
    κ_e_guess = κ_e + state_inc[4]
    σ_guess = vcat(reshape(τ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)), reshape(μ(B_guess, φ_guess, γ_e_guess, κ_e_guess), (9)))
    σ_current = vcat(reshape(τ(B, φ, γ_e, κ_e), (9)), reshape(μ(B, φ, γ_e, κ_e), (9)))
    linearised_stress_rates = (σ_guess[control] - σ_current[control])/dt
    stress_residual = linearised_stress_rates - σ_k
    y_guess = ymix(B_guess, φ_guess, γ_e_guess, κ_e_guess)
    y_current = ymix(B, φ, γ_e, κ_e)
    yield_residual = y_guess - y_current
    residual = vcat(stress_residual, yield_residual)
end


# Write a function that includes the control parameters
function evolution_laws_control!(du, u, control, t)
    # Get the state variables
    B = u[1]
    φ = u[2]
    γ_e = reshape(u[3:11], (ndim, ndim))
    κ_e = reshape(u[12:20], (ndim, ndim))

    # Get the initial values of the generalised stress and strain rates
    @views ε_dot = u[21:38]
    @views σ_dot = u[39:56]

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
    ε_u_guess = inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control])

    #= Now implement the non-linear solve to try and get behaviour that respects
    the stress rate loading conditions =#
    #residual = zeros(Float64, size(ε_u_guess))
    #nlsolution = nlsolve(ε_u_sol -> stress_rate_residual!(residual, B, φ, γ_e, κ_e, ε_u_sol, ε_dot[.!control], σ_dot, control), ε_u_guess, iterations = 30)
    # Extract the zero vector
    ε_u = ε_u_guess # nlsolution.zero

    # Replace unknown strain rate with calculated result
    j = 1
    for i = 1:size(ε_dot)[1]
        if control[i] == 1
            ε_dot[i] = ε_u[j]
            j = j + 1
        end
    end
    γtotdot = reshape(ε_dot[1:ndim^2], (ndim, ndim))
    κtotdot = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    du[1] = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[2] = φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[3:11] = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[12:20] = κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    du[21:38] = ε_dot - u[21:38]
    du[39:56] = σ_dot - u[39:56]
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

    k3B = Bdot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3φ = φdot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3γ = γedot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3κ = κedot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)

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


function RK4_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A, dt)
    k1B = Bdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    k1φ = φdot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    k1γ = γedot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)
    k1κ = κedot_updated(B, φ, γ_e, κ_e, γtotdot, κtotdot, δ_A)

    k2B = Bdot_updated(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot, δ_A)
    k2φ = φdot_updated(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot, δ_A)
    k2γ = γedot_updated(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot, δ_A)
    k2κ = κedot_updated(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot, δ_A)

    k3B = Bdot_updated(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot, δ_A)
    k3φ = φdot_updated(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot, δ_A)
    k3γ = γedot_updated(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot, δ_A)
    k3κ = κedot_updated(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot, δ_A)

    k4B = Bdot_updated(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot, δ_A)
    k4φ = φdot_updated(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot, δ_A)
    k4γ = γedot_updated(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot, δ_A)
    k4κ = κedot_updated(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot, δ_A)

    B_inc = (dt/6)*(k1B + 2*k2B + 2*k3B + k4B)
    φ_inc = (dt/6)*(k1φ + 2*k2φ + 2*k3φ + k4φ)
    γ_e_inc = (dt/6)*(k1γ + 2*k2γ + 2*k3γ + k4γ)
    κ_e_inc = (dt/6)*(k1κ + 2*k2κ + 2*k3κ + k4κ)
    return [B_inc, φ_inc, γ_e_inc, κ_e_inc]
end


# Write an implicit version that returns the state variables as a vector
function RK4implicit(state_and_controlled_rate_vector, rate_vector, control, dt)
    # Get the state
    B = state_and_controlled_rate_vector[1]
    φ = state_and_controlled_rate_vector[2]
    γ_e = reshape(state_and_controlled_rate_vector[3:11], (ndim, ndim))
    κ_e = reshape(state_and_controlled_rate_vector[12:20], (ndim, ndim))
    # Get the rates
    ε_dot = rate_vector
    #σ_dot = rate_vector[19:36]
    # Replace the generalised strain rates for the stress-controlled entry with
    # the values from the "state_and_rate" vector
    ε_dot[control] = state_and_controlled_rate_vector[21:length(state_and_controlled_rate_vector)]

    # Calculate the incremental stiffness as a matrix
    #incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]

    #= Get the stiffness relationship between the stress rates and the strain rates
    starting with unknown stress to known strain=#
    #Euk = incremental_stiffness[.!control, .!control]
    # The unkown stress to unknown strain
    #Euu = incremental_stiffness[.!control, control]
    # The known stress to known strain
    #Ekk = incremental_stiffness[control, .!control]
    # The known stress to unknown strain
    #Eku = incremental_stiffness[control, control]

    # Calculate the unknown strain rates
    #ε_u = inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control])

    # Replace unknown strain rate with calculated result
    #j = 1
    #for i = 1:size(ε_dot)[1]
    #    if control[i] == 1
    #        ε_dot[i] = ε_u[j]
    #        j = j + 1
    #    end
    #end
    γtotdot = reshape(ε_dot[1:ndim^2], (ndim, ndim))
    κtotdot = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    k1B = Bdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1φ = φdot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1γ = γedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)
    k1κ = κedot(B, φ, γ_e, κ_e, γtotdot, κtotdot)

    k2B = Bdot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2φ = φdot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2γ = γedot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)
    k2κ = κedot(B + (dt/2)*k1B, φ + (dt/2)*k1φ, γ_e + (dt/2)*k1γ, κ_e + (dt/2)*k1κ, γtotdot, κtotdot)

    k3B = Bdot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3φ = φdot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3γ = γedot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)
    k3κ = κedot(B + (dt/2)*k2B, φ + (dt/2)*k2φ, γ_e + (dt/2)*k2γ, κ_e + (dt/2)*k2κ, γtotdot, κtotdot)

    k4B = Bdot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4φ = φdot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4γ = γedot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)
    k4κ = κedot(B + dt*k3B, φ + dt*k3φ, γ_e + dt*k3γ, κ_e + dt*k3κ, γtotdot, κtotdot)

    B_inc = (dt/6)*(k1B + 2*k2B + 2*k3B + k4B)
    φ_inc = (dt/6)*(k1φ + 2*k2φ + 2*k3φ + k4φ)
    γ_e_inc = (dt/6)*(k1γ + 2*k2γ + 2*k3γ + k4γ)
    κ_e_inc = (dt/6)*(k1κ + 2*k2κ + 2*k3κ + k4κ)
    state_rate_vector = vcat(B_inc, φ_inc, reshape(γ_e_inc, (ndim^2)), reshape(κ_e_inc, (ndim^2)))
    return state_rate_vector
end


# Write a backwards Euler function for implicit integration
function backwardsEuler(current_state_vector, rate, dt)
    # Get the state
    B = current_state_vector[1]
    φ = current_state_vector[2]
    γ_e = reshape(current_state_vector[3:11], (ndim, ndim))
    κ_e = reshape(current_state_vector[12:20], (ndim, ndim))
    γ_dot = reshape(rate[1:9], (ndim, ndim))
    κ_dot = reshape(rate[10:18], (ndim, ndim))

    # Get the increments
    B_inc = dt*Bdot(B, φ, γ_e, κ_e, γ_dot, κ_dot)
    φ_inc = dt*φdot(B, φ, γ_e, κ_e, γ_dot, κ_dot)
    γ_e_inc = dt*γedot(B, φ, γ_e, κ_e, γ_dot, κ_dot)
    κ_e_inc = dt*κedot(B, φ, γ_e, κ_e, γ_dot, κ_dot)
    state_return_vector = vcat(B_inc, φ_inc, reshape(γ_e_inc, (9)), reshape(κ_e_inc, (9)))
    return state_return_vector
end


# Write a function for the residual that we can do a non-linear solve on
function residual_state_vector!(state_residual, new_state_and_controlled_rate_vector, current_state, rate, control, dt)
    # We only care about the residual on the state variables (i.e. we don't care
    # about the residual between different guesses for the strain rates)
    new_state = new_state_and_controlled_rate_vector[1:20]
    #wooby = RK4implicit(new_state_and_controlled_rate_vector, rate, control, dt)
    #resi = new_state - current_state - RK4implicit(new_state_and_controlled_rate_vector, rate, control, dt)
    #println("state_residual = ", resi)
    #println("new_state = ", new_state)
    #println("current_state = ", current_state)
    #println("RK_4_inc = ", wooby)
    state_residual = current_state + RK4implicit(new_state_and_controlled_rate_vector, rate, control, dt) - new_state
end


#= Create a function that specifies the strains we want for isotropic confinement
plus shear=#
function γ_func21(γ11::Float64, γ21::Float64)::Array{Float64, 2}
    γ_e_return = [γ11 γ21 0; γ21 γ11 0; 0 0 γ11]
    return γ_e_return
end


#= Create a function that specifies the strains we want for triaxial loading =#
function γ_func11(γ11::Float64, γ22::Float64)::Array{Float64, 2}
    γ_e_return = [γ11 0.0 0.0; 0.0 γ22 0.0; 0.0 0.0 γ22]
    return γ_e_return
end


#= Create a function that specifies the yield surface purely as a function of γ21,
where isotropic γ11, B and φ are given =#
function y_γ21(B::Float64, φ::Float64, γ11::Float64, γ21::Float64)::Float64
    y_return = ymix(B, φ, γ_func21(γ11, γ21), [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
    return y_return
end


#= Create a function that specifies the yield surface purely as a function of γ11,
where γ22 = γ33, B and φ are given =#
function y_γ11_γ22(B::Float64, φ::Float64, γ11::Float64, γ22::Float64)::Float64
    y_return = ymix(B, φ, γ_func11(γ11, γ22), [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
    return y_return
end


#=  We create a function that specifies the yield surface purely as a function of
isotropic γ11 for given B and φ =#
function y_γ11(B::Float64, φ::Float64, γ11::Float64)::Float64
    γ_tensor = [γ11 0.0 0.0; 0.0 γ11 0.0; 0.0 0.0 γ11]
    κ_tensor = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    y_return = ymix(B, φ, γ_tensor, κ_tensor)
    return y_return
end


# Write a function that returns the critical value of γ11 for p_crit
function γ11crit(B::Float64, φ::Float64)::Float64
    if linear
        γ11_return = ((1 + ζ*χ(B, φ))/(1 - B))*sqrt((2*Ec)/(9*K*θ_γ*(1 - φ)^3))
    else
        γ11_return = ((((1 + ζ*χ(B, φ))/(1 - B))^2)*(2*Ec/(9*K_bar*θ_γ*(1 - φ)^3)))^(1/3)
    end
    return γ11_return
end


# We write a function returning the critical pressure
function p_crit(B::Float64, φ::Float64)::Float64
    γ_crit = γ11crit(B, φ)
    γ_tensor = [γ_crit 0.0 0.0; 0.0 γ_crit 0.0; 0.0 0.0 γ_crit]
    κ_tensor = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    p_crit_val = p(B, φ, γ_tensor, κ_tensor)
    return p_crit_val
end


# Function to match γ11crit between linear and nonlinear
#function γ11match(B::Float64, φ::Float64, K_linear)::Float64
#    K_bar_val = ((1 - B)/(1 + ζ*χ(B, φ)))*(3/sqrt(2))*(sqrt(θ_γ)*((1 - φ)^(3/2))*K_linear^(3/2))/sqrt(Ec)
#    return K_bar_val
#end


function Kmatch(B::Float64, φ::Float64, K_linear)::Float64
    K_bar_val = (((2^(1/3))/((3^(5/3))*(1 - φ)))*(sqrt(K)*(((1 + ζ*χ(B, φ))/(1 - B))^(-1/3))*((2*θ_γ^(1/6))/(Ec^(1/6))) - ((3*(1 - χ(B, φ))*Ec^(1/3))/(θ_γ^(1/3)))*(((1 + ζ*χ(B, φ))/(1 - B))^(2/3))))^3
    return K_bar_val
end


function Φ_func(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64}, B_dot::Float64, φ_p_dot::Float64, γ_p_dot::Array{Float64, 2}, κ_p_dot::Array{Float64, 2})::Float64
    γ_p_inv = γ_inv(B, γ_p_dot, κ_p_dot)
    Φ = Eφ(B, φ, γ_e, κ_e)*φ_p_dot + EB(φ, γ_e, κ_e)*B_dot + q(B, φ, γ_e, κ_e)*γ_p_inv
    return Φ
end
