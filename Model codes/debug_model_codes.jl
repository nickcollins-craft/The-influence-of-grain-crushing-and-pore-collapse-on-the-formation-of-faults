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
    φ_min_val = α_l*((1 - B_use)^l_index)*exp(-l_index*B)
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
    φ_max_val = α_u*((1 - B_use)^u_index)*exp(-u_index*B)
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
Celastic_nonlinear_alt = zeros(Float64, (ndim, ndim, ndim, ndim))
for l = 1:ndim
    for k = 1:ndim
        for j = 1:ndim
            for i = 1:ndim
                Celastic_linear[i, j, k, l] = (K - 2*G/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Celastic_nonlinear[i, j, k, l] = (3*G_bar/2)*(g1*KroneckerDelta(i, k)*KroneckerDelta(j, l) + g2*KroneckerDelta(i, l)*KroneckerDelta(j, k))
                Delastic_linear[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_nonlinear[i, j, k, l] = - (G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (3*G_bar/2)*(g3*KroneckerDelta(i, k)*KroneckerDelta(j, l) + g4*KroneckerDelta(i, l)*KroneckerDelta(j, k))
                Celastic_nonlinear_alt[i, j, k, l] = (K_bar - 2*G_bar/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G_bar + Gc_bar)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G_bar - Gc_bar)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end


# State a square matrix
kron = Matrix(1.0I, ndim, ndim)


# Elastic stiffness tensor function
function Celastic(γ_e)::Array{Float64, 4}
    if linear
        return Celastic_linear
    else
        if alt
            return ε_v_e(γ_e)*Celastic_nonlinear_alt
        else
            return Celastic_nonlinear
        end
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
    if !@isdefined(τval)
        τval = zeros(Float64, (ndim, ndim))
    end
    if linear
        @tensor begin
            τval[i, j] = (1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
        end
    else
        τval = s_dev(B, φ, γ_e, κ_e) + p(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return τval
end



function μ(B::Float64, φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if !@isdefined(μval)
        μval = zeros(Float64, (ndim, ndim))
    end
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
            eb = (θ_γ/2)*Celastic(γ_e)[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + (dmax^2)*(θ_κ/2)*Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
        end
    else
        @tensor begin
            eb1 = Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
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
            t_1 = Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
            t_2 = Delastic()[i, j, k, l]κ_e[i, j]*κ_e[k, l]
            #p = ((1 - φ)^3)*((1 - θ_γ*B)*((K_bar/2)*(ε_v_e(γ_e)^2) + t_1) + (dmax^2)*(1 - θ_κ*B)*t_2)
            p = ((1 - θ_γ*B)*((K_bar/2)*(ε_v_e(γ_e)^2) + t_1) + (dmax^2)*(1 - θ_κ*B)*t_2)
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
            s_dev[i, j] = ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]  #((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]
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
    Eφ_val = -1.0*p(B, φ, γ_e, κ_e)/(1 - φ)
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


# And κ_ij^p
function dyΦdμ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    mbit = m_dev(B, φ, γ_e, κ_e)
    mbit_T = transpose(mbit)
    dyΦ_dμ = (2*(h3*mbit + h4*mbit_T))/((ell(B)*M*p(B, φ, γ_e, κ_e))^2)
    return dyΦ_dμ
end


function dτdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2},  κ_e::Array{Float64, 2})::Array{Float64, 4}
    if !@isdefined(dτ_dγ)
        dτ_dγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    end
    if linear
        dτ_dγ = (1 - θ_γ*B)*Celastic(γ_e)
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
            dτ_dγ[i, j, k, l] = dsdε(B, φ, γ_e)[i, j]*dummy[k, l] + dsdedeγ[i, j, k, l] + dpdεdεdγ[k, l]*dummy[i, j] + dpdedeγ[k, l]*dummy[i, j]
        end
    end
    return dτ_dγ
end


function dτdκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    if !@isdefined(dτ_dκ)
        dτ_dκ = zeros(Float64, (ndim, ndim, ndim, ndim))
    end
    if linear
        return dτ_dκ
    else
        @tensor begin
            # Include x2 factor (I THINK THAT THIS IS NECESSARY! FURTHER THOUGH REQUIRED THOUGH!)
            dτ_dκ[i, j, k, l] = 2*dpdκ(B, φ, γ_e, κ_e)[k, l]*Matrix(1.0I, ndim, ndim)[i, j]
        end
        return dτ_dκ
    end
end


function dτdB(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if !@isdefined(dτ_dB)
        dτ_dB = zeros(Float64, (ndim, ndim))
    end
    if linear
        @tensor begin
            dτ_dB[i, j] = -θ_γ*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
        end
    else
        dτ_dB = dsdB(φ, γ_e) + dpdB(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return dτ_dB
end


function dμdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    if !@isdefined(dμ_dγ)
        dμ_dγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    end
    if linear
        return dμ_dγ
    else
        @tensor begin
            dμ_dγ[i, j, k, l] = ((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, m, n]*κ_e[m, n]*Matrix(1.0I, ndim, ndim)[k, l]
        end
        return dμ_dγ
    end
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
    if !@isdefined(dμ_dB)
        dμ_dB = zeros(Float64, (ndim, ndim))
    end
    if linear
        @tensor begin
            dμ_dB[i, j] = -θ_κ*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    else
        @tensor begin
            dμ_dB[i, j] = -((1 - φ)^3)*ε_v_e(γ_e)*θ_κ*(dmax^2)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
    end
    return dμ_dB
end


@tensor function dsdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdφ = zeros(Float64, (ndim, ndim))
    dsdφ[i, j] = -3*((1 - φ)^2)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdφ
end


@tensor function dsdB(φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdB = zeros(Float64, (ndim, ndim))
    dsdB[i, j] = -θ_γ*((1 - φ)^3)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdB
end


@tensor function dsdε(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dsdε = zeros(Float64, (ndim, ndim))
    dsdε[i, j] = ((1 - φ)^3)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]
    return dsdε
end


function dsde(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 4}
    dsde = ((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic(γ_e)
    return dsde
end


@tensor function dpdB(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    t_1 = Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
    t_2 = Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    dpdB = ((1 - φ)^3)*(-θ_γ*(K_bar/2)*(ε_v_e(γ_e)^2) - θ_γ*t_1 - θ_κ*(dmax^2)*t_2)
    return dpdB
end


function dpdε(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    dpdε = ((1 - φ)^3)*K_bar*(1 - θ_γ*B)*ε_v_e(γ_e)
    return dpdε
end


@tensor function dpde(B::Float64, φ::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    dpde = zeros(Float64, (ndim, ndim))
    dpde[k, l] = 2*((1 - φ)^3)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[i, j]
    return dpde
end


@tensor function dpdκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dpdκ = zeros(Float64, (ndim, ndim))
    dpdκ[k, l] = 2*((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[i, j]
    return dpdκ
end


function λγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    λγ = (mac(ymix(B, φ, γ_e, κ_e))/η)*ones(Float64, (ndim, ndim))
    return λγ
end


function λκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    λκ = (mac(ymix(B, φ, γ_e, κ_e))/η)*ones(Float64, (ndim, ndim))
    return λκ
end


# Finally we function the plastic multiplier λ
@tensor function λfunc(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    λfunc = mac(ymix(B, φ, γ_e, κ_e))/η #λγ(B, φ, γ_e, κ_e)[i, j]*γtotdot[i, j] + λκ(B, φ, γ_e, κ_e)[i, j]*κtotdot[i, j]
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


function incremental_stiffness_function(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    incremental_stiffness = [[reshape(dτdγ(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(dτdκ(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(dμdγ(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(dμdκ(B, φ, γ_e), (ndim^2, ndim^2))]]
    return incremental_stiffness
end


function τ_dot_p(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    if !@isdefined(M_ep)
        τdotp = zeros(Float64, (ndim, ndim))
    end
    @tensor begin
        τdotp[i, j] = λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot)*(-dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l] + dτdB(φ, γ_e, κ_e)[i, j]*dyΦdEB(B, φ, γ_e, κ_e))
    end
    return τdotp
end


function μ_dot_p(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    if !@isdefined(M_ep)
        μdotp = zeros(Float64, (ndim, ndim))
    end
    @tensor begin
        μdotp[i, j] = λfunc(B, φ, γ_e, κ_e, γtotdot, κtotdot)*(-dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l] + dμdB(φ, γ_e, κ_e)[i, j]*dyΦdEB(B, φ, γ_e, κ_e))
    end
    return μdotp
end


function incremental_plasticity_stresses(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 1}
    incremental_plasticity = [reshape(τ_dot_p(B, φ, γ_e, κ_e, γtotdot, κtotdot), (ndim^2)); reshape(μ_dot_p(B, φ, γ_e, κ_e, γtotdot, κtotdot), (ndim^2))]
    return incremental_plasticity
end


# We write a function that returns the residual vector for non-linear stress control
function stress_rate_residual!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, ε_u, ε_k, stress_rates, control)::Array{Float64, 1}
    ε_dot = zeros(Float64, (18))
    ε_dot[control] = ε_u
    ε_dot[.!control] = ε_k
    γdot = reshape(ε_dot[1:9], (ndim, ndim))
    κdot = reshape(ε_dot[10:18], (ndim, ndim))
    # Calculate the current stresses
    τ_current = τ(B, φ, γ_e, κ_e)
    μ_current = μ(B, φ, γ_e, κ_e)
    σ_current = [reshape(τ_current, (ndim^2)); reshape(μ_current, (ndim^2))]
    # Calculate the implied values of the state variables with a forward Euler
    B_trial = B + dt_max*Bdot(B, φ, γ_e, κ_e, γdot, κdot)
    φ_trial = φ + dt_max*φdot(B, φ, γ_e, κ_e, γdot, κdot)
    γ_e_trial = γ_e + dt_max*γedot(B, φ, γ_e, κ_e, γdot, κdot)
    κ_e_trial = κ_e + dt_max*κedot(B, φ, γ_e, κ_e, γdot, κdot)
    # Calculate the implied stresses
    τ_trial = τ(B_trial, φ_trial, γ_e_trial, κ_e_trial)
    μ_trial = μ(B_trial, φ_trial, γ_e_trial, κ_e_trial)
    σ_trial = [reshape(τ_trial, (ndim^2)); reshape(μ_trial, (ndim^2))]
    # Calculate the implied stress rate
    σ_dot_implied = (σ_trial - σ_current)/dt_max
    # Calculate the incremental stiffness behaviour
    #incremental_stiffness = incremental_stiffness_function(B_trial, φ_trial, γ_e_trial, κ_e_trial)
    #incremental_plasticity = incremental_plasticity_stresses(B_trial, φ_trial, γ_e_trial, κ_e_trial, γdot, κdot)
    #σ_dot_guess = incremental_stiffness*ε_dot + incremental_plasticity
    #residual = 0
    #for i in 1:sum(control)
    #    residual = residual + σ_dot_guess[control]/stress_rates[control]
    residual = σ_dot_implied[control] - stress_rates[control]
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

    # Reshape the strain rate
    #γtotdot_old = reshape(ε_dot[1:ndim^2], (ndim, ndim))
    #κtotdot_old = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    #incremental_stiffness = incremental_stiffness_function(B, φ, γ_e, κ_e)
    #incremental_plasticity = incremental_plasticity_stresses(B, φ, γ_e, κ_e, γtotdot_old, κtotdot_old)

    #= Get the stiffness relationship between the stress rates and the strain rates
    starting with unknown stress to known strain=#
    #Euk = incremental_stiffness[.!control, .!control]
    # The unkown stress to unknown strain
    #Euu = incremental_stiffness[.!control, control]
    # The known stress to known strain
    #Ekk = incremental_stiffness[control, .!control]
    # The known stress to unknown strain
    #Eku = incremental_stiffness[control, control]

    # The unknown plasticity stress rates
    #σ_dot_p_u = incremental_plasticity[.!control]
    # The known plasticity stress rates
    #σ_dot_p_k = incremental_plasticity[control]

    # Calculate the unknown strain rates
    ε_u = ε_dot[control] #inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control] - σ_dot_p_k)

    # Implement non-linear solve in the stress-controlled non-linear case
    if !linear && sum(control) > 0
        residual = zeros(Float64, size(ε_u))
        nlsolution = nlsolve(ε_u_sol -> stress_rate_residual!(residual, B, φ, γ_e, κ_e, ε_u_sol, ε_dot[.!control], generalised_stress_rate, control), ε_u, iterations=3)
        ε_u = nlsolution.zero
    end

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


function τ_simple(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    s_val = zeros(Float64, (ndim, ndim))
    @tensor begin
        s_val[i, j] = ε_v_e(γ_e)*(1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[k, l]
        p_1 = (1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*e_dev(γ_e)[i, j]*e_dev(γ_e)[k, l]
        p_2 = (dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    end
    p_3 = (1 - θ_γ*B)*(K/2)*ε_v_e(γ_e)^2
    τ_val = s_val + (p_1 + p_2 + p_3)*Matrix(1.0I, ndim, ndim)
    return τ_val
end


function μ_simple(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    μ_val = zeros(Float64, (ndim, ndim))
    @tensor begin
        μ_val[i, j] = ε_v_e(γ_e)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
    end
    return μ_val
end


function stress_rate_simple!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, ε_u, ε_k, stress_rates, control)::Array{Float64, 1}
    ε_dot = zeros(Float64, (18))
    ε_dot[control] = ε_u
    ε_dot[.!control] = ε_k
    γdot = reshape(ε_dot[1:9], (ndim, ndim))
    κdot = reshape(ε_dot[10:18], (ndim, ndim))
    # Calculate the current stresses
    τ_current = τ_simple(B, γ_e, κ_e)
    μ_current = μ_simple(B, γ_e, κ_e)
    σ_current = [reshape(τ_current, (ndim^2)); reshape(μ_current, (ndim^2))]
    # Calculate the implied values of the state variables with a forward Euler
    B_trial = B
    φ_trial = φ
    γ_e_trial = γ_e + dt_max*γdot
    κ_e_trial = κ_e + dt_max*κdot
    # Calculate the implied stresses
    τ_trial = τ_simple(B_trial, γ_e_trial, κ_e_trial)
    μ_trial = μ_simple(B_trial, γ_e_trial, κ_e_trial)
    σ_trial = [reshape(τ_trial, (ndim^2)); reshape(μ_trial, (ndim^2))]
    # Calculate the implied stress rate
    σ_dot_implied = (σ_trial - σ_current)/dt_max
    # Calculate the incremental stiffness behaviour
    #incremental_stiffness = incremental_stiffness_function(B_trial, φ_trial, γ_e_trial, κ_e_trial)
    #incremental_plasticity = incremental_plasticity_stresses(B_trial, φ_trial, γ_e_trial, κ_e_trial, γdot, κdot)
    #σ_dot_guess = incremental_stiffness*ε_dot + incremental_plasticity
    #residual = 0
    #for i in 1:sum(control)
    #    residual = residual + σ_dot_guess[control]/stress_rates[control]
    residual_squared = [0.0]
    for i = 1:size(control)[1]
        if control[i]
            residual_squared[1] = residual_squared[1] + (σ_dot_implied[i] - stress_rates[i])^2
        end
    end
    residual = [sqrt(residual_squared[1])]
end


function evolution_laws_alt!(du, u, control, t)
    # Get the state variables
    B = u[1]
    φ = u[2]
    γ_e = reshape(u[3:11], (ndim, ndim))
    κ_e = reshape(u[12:20], (ndim, ndim))

    # Get the initial values of the generalised stress and strain rates
    @views ε_dot = u[21:38]
    @views σ_dot = u[39:56]

    C_dash = zeros(Float64, (ndim, ndim))
    @tensor begin
        C_dash[i, j] = Celastic(γ_e)[i, j, k, l]*Matrix(1.0I, (ndim, ndim))[k, l]
    end

    # Stiffness matrix effective
    E_eff = zeros(Float64, (ndim, ndim, ndim, ndim))
    @tensor begin
        E_eff[i, j, k, l] = C_dash[i, j]*γ_e[k, l] + ε_v_e(γ_e)*Celastic(γ_e)[i, j, k, l]
    end
    # Reshape to 2D
    E_eff_2D = reshape(E_eff, (ndim^2, ndim^2))

    # Get the stress parts of the control
    stress_control_part = control[1:(ndim^2)]

    # Reshape the strain rate
    #γtotdot_old = reshape(ε_dot[1:ndim^2], (ndim, ndim))
    #κtotdot_old = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    #incremental_stiffness = incremental_stiffness_function(B, φ, γ_e, κ_e)
    #incremental_plasticity = incremental_plasticity_stresses(B, φ, γ_e, κ_e, γtotdot_old, κtotdot_old)

    #= Get the stiffness relationship between the stress rates and the strain rates
    starting with unknown stress to known strain=#
    Euk = E_eff_2D[.!stress_control_part, .!stress_control_part]
    # The unkown stress to unknown strain
    Euu = E_eff_2D[.!stress_control_part, stress_control_part]
    # The known stress to known strain
    Ekk = E_eff_2D[stress_control_part, .!stress_control_part]
    # The known stress to unknown strain
    Eku = E_eff_2D[stress_control_part, stress_control_part]

    # The unknown plasticity stress rates
    #σ_dot_p_u = incremental_plasticity[.!control]
    # The known plasticity stress rates
    #σ_dot_p_k = incremental_plasticity[control]

    # Calculate the unknown strain rates
    σ_dot_stress = σ_dot[1:ndim^2]
    ε_dot_strain = ε_dot[1:ndim^2]
    ε_u = inv(Eku)*(σ_dot_stress[stress_control_part] - Ekk*ε_dot_strain[.!stress_control_part])

    # Implement non-linear solve in the stress-controlled non-linear case
    #=if !linear && sum(control) > 0
        residual = zeros(Float64, size(ε_u))
        nlsolution = nlsolve(ε_u_sol -> stress_rate_simple!(residual, B, φ, γ_e, κ_e, ε_u_sol, ε_dot[.!control], generalised_stress_rate, control), ε_u, iterations=5)
        ε_u = nlsolution.zero
    end=#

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

    du[1] = 0.0
    du[2] = 0.0
    du[3:11] = γtotdot
    du[12:20] = κtotdot
    du[21:38] = ε_dot - u[21:38]
    du[39:56] = σ_dot - u[39:56]
end


function evolution_laws_simple!(du, u, control, t)
    # Get the state variables
    B = u[1]
    φ = u[2]
    γ_e = reshape(u[3:11], (ndim, ndim))
    κ_e = reshape(u[12:20], (ndim, ndim))

    # Get the initial values of the generalised stress and strain rates
    @views ε_dot = u[21:38]
    @views σ_dot = u[39:56]

    # Reshape the strain rate
    #γtotdot_old = reshape(ε_dot[1:ndim^2], (ndim, ndim))
    #κtotdot_old = reshape(ε_dot[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    #incremental_stiffness = incremental_stiffness_function(B, φ, γ_e, κ_e)
    #incremental_plasticity = incremental_plasticity_stresses(B, φ, γ_e, κ_e, γtotdot_old, κtotdot_old)

    #= Get the stiffness relationship between the stress rates and the strain rates
    starting with unknown stress to known strain=#
    #Euk = incremental_stiffness[.!control, .!control]
    # The unkown stress to unknown strain
    #Euu = incremental_stiffness[.!control, control]
    # The known stress to known strain
    #Ekk = incremental_stiffness[control, .!control]
    # The known stress to unknown strain
    #Eku = incremental_stiffness[control, control]

    # The unknown plasticity stress rates
    #σ_dot_p_u = incremental_plasticity[.!control]
    # The known plasticity stress rates
    #σ_dot_p_k = incremental_plasticity[control]

    # Calculate the unknown strain rates
    ε_u = ε_dot[control] #inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control] - σ_dot_p_k)

    # Implement non-linear solve in the stress-controlled non-linear case
    if !linear && sum(control) > 0
        residual = zeros(Float64, size(ε_u))
        nlsolution = nlsolve(ε_u_sol -> stress_rate_simple!(residual, B, φ, γ_e, κ_e, ε_u_sol, ε_dot[.!control], generalised_stress_rate, control), ε_u, iterations=5)
        ε_u = nlsolution.zero
    end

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

    du[1] = 0.0
    du[2] = 0.0
    du[3:11] = γtotdot
    du[12:20] = κtotdot
    du[21:38] = ε_dot - u[21:38]
    du[39:56] = σ_dot - u[39:56]
end


function stress_rate_not_in_place(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γdot, κdot, stress_rates, control)::Array{Float64, 1}
    # Calculate the current stresses
    τ_current = τ_simple(B, γ_e, κ_e)
    μ_current = μ_simple(B, γ_e, κ_e)
    σ_current = [reshape(τ_current, (ndim^2)); reshape(μ_current, (ndim^2))]
    # Calculate the implied values of the state variables with a forward Euler
    B_trial = B
    φ_trial = φ
    γ_e_trial = γ_e + dt_max*γdot
    κ_e_trial = κ_e + dt_max*κdot
    # Calculate the implied stresses
    τ_trial = τ_simple(B_trial, γ_e_trial, κ_e_trial)
    μ_trial = μ_simple(B_trial, γ_e_trial, κ_e_trial)
    σ_trial = [reshape(τ_trial, (ndim^2)); reshape(μ_trial, (ndim^2))]
    # Calculate the implied stress rate
    σ_dot_implied = (σ_trial - σ_current)/dt_max
    # Calculate the incremental stiffness behaviour
    #incremental_stiffness = incremental_stiffness_function(B_trial, φ_trial, γ_e_trial, κ_e_trial)
    #incremental_plasticity = incremental_plasticity_stresses(B_trial, φ_trial, γ_e_trial, κ_e_trial, γdot, κdot)
    #σ_dot_guess = incremental_stiffness*ε_dot + incremental_plasticity
    #residual = 0
    #for i in 1:sum(control)
    #    residual = residual + σ_dot_guess[control]/stress_rates[control]
    #residual = abs(σ_dot_implied[control] - stress_rates[control])
    residual_squared = [0.0]
    for i = 1:size(control)[1]
        if control[i]
            residual_squared[1] = residual_squared[1] + (σ_dot_implied[i] - stress_rates[i])^2
        end
    end
    residual = [sqrt(residual_squared[1])]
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
