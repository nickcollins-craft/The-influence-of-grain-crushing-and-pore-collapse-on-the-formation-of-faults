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
τval = zeros(Float64, (ndim, ndim))
function τ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        for l in 1:ndim
            for k in 1:ndim
                for j in 1:ndim
                    for i in 1:ndim
                        τval[i, j] = (1 - θ_γ*B)*Celastic()[i, j, k, l]*γ_e[k, l]
                    end
                end
            end
        end
        #@tensor begin
        #    τval[i, j] = (1 - θ_γ*B)*Celastic()[i, j, k, l]*γ_e[k, l]
        #end
    else
        τval = s_dev(B, φ, γ_e, κ_e) + p(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return τval
end


μval = zeros(Float64, (ndim, ndim))
function μ(B::Float64, φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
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
function dyΦdμ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    mbit = m_dev(B, φ, γ_e, κ_e)
    mbit_T = transpose(sbit)
    dyΦ_dμ[i, j] = (2*(h3*mbit + h4*mbit_T))/((ell(B)*M*p(B, φ, γ_e, κ_e))^2)
    return dyΦ_dμ
end


# Helpers
function dφedotdεvedot(B::Float64, φ::Float64)::Float64
    dφedotdεvedot = -(1 - χ(B, φ))*(1 - φ)
    return dφedotdεvedot
end


function dφedotdγedot(B::Float64, φ::Float64)::Array{Float64, 2}
    dφedotdγedot = dφedotdεvedot(B, φ)*Matrix(1.0I, ndim, ndim)
    return dφedotdγedot
end


dτ_dγ = zeros(Float64, (ndim, ndim, ndim, ndim))
function dτdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2},  κ_e::Array{Float64, 2})::Array{Float64, 4}
    if linear
        dτ_dγ = (1 - θ_γ*B)*Celastic()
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


dτ_dκ = zeros(Float64, (ndim, ndim, ndim, ndim))
function dτdκ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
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


dτ_dB = zeros(Float64, (ndim, ndim))
function dτdB(φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        @tensor begin
            dτ_dB[i, j] = -θ_γ*Celastic()[i, j, k, l]*γ_e[k, l]
        end
    else
        dτ_dB = dsdB(φ, γ_e) + dpdB(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    end
    return dτ_dB
end


dτ_dφ = zeros(Float64, (ndim, ndim))
function dτdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        return dτ_dφ
    else
        dτ_dφ = dsdφ(B, φ, γ_e) + dpdφ(B, φ, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
        return dτ_dφ
    end
end

dμ_dγ = zeros(Float64, (ndim, ndim, ndim, ndim))
function dμdγ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    if linear
        return dμ_dγ
    else
        @tensor begin
            dμ_dγ[i, j, k, l] = ((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, m, n]*κ_e[m, n]*Matrix(1.0I, ndim, ndim)[k, l]
        end
        return dμ_dγ
    end
end


dμ_dε = zeros(Float64, (ndim, ndim))
@tensor function dμdε(B::Float64, φ::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dμ_dε[i, j] = ((1 - φ)^3)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
    return dμ_dε
end


function dμdκ(B::Float64, φ::Float64, γ_e::Array{Float64})::Array{Float64, 4}
    if linear
        dμdκ = (dmax^2)*(1 - θ_κ*B)*Delastic()
    else
        dμdκ = ((1 - φ)^3)*ε_v_e(γ_e)*(1 - θ_κ*B)*(dmax^2)*Delastic()
    end
    return dμdκ
end


dμ_dB = zeros(Float64, (ndim, ndim))
function dμdB(φ::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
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


dμ_dφ = zeros(Float64, (ndim, ndim))
function dμdφ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    if linear
        return dμ_dφ
    else
        @tensor begin
            dμ_dφ[i, j] = -3*((1 - φ)^2)*ε_v_e(γ_e)*(dmax^2)*(1 - θ_κ*B)*Delastic()[i, j, k, l]*κ_e[k, l]
        end
        return dμ_dφ
    end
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


E_ep = zeros(Float64, (ndim, ndim, ndim, ndim))
# Now we write the incremental tensors in h²plasticity form
function Eep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = 1 - third_contraction_a
    end
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEφ(B, φ, γ_e, κ_e)*λγ(B, φ, γ_e, κ_e)
    @tensor begin
        E_ep[i, j, k, l] = dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        E_ep[i, j, k, l] = E_ep[i, j, k, l] + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*dyΦdEB(B, φ, γ_e, κ_e)*dτdB(φ, γ_e, κ_e)[i, j]*λγ(B, φ, γ_e, κ_e)[k, l] + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return E_ep
end


F_ep = zeros(Float64, (ndim, ndim, ndim, ndim))
function Fep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    end
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        F_ep[i, j, k, l] = dτdκ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dτdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        F_ep[i, j, k, l] = F_ep[i, j, k, l] + dτdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dτdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return F_ep
end


K_ep = zeros(Float64, (ndim, ndim, ndim, ndim))
function Kep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        third_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = 1 - third_contraction_a
    end
    fourth_contraction = dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        K_ep[i, j, k, l] = dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*first_contraction - dμdκ(B, φ, γ_e)[i, j, k, l]*second_contraction
        K_ep[i, j, k, l] = K_ep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λγ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return Kep
end


M_ep = zeros(Float64, (ndim, ndim, ndim, ndim))
function Mep(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    @tensor begin
        first_contraction_a = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdμ(B, φ, γ_e, κ_e)[k, l]
        first_contraction = 1 - first_contraction_a
        second_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
        third_contraction = ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdτ(B, φ, γ_e, κ_e)[k, l]
    end
    fourth_contraction = -dφedotdγedot(B, φ)*third_contraction + ((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)*dyΦdEφ(B, φ, γ_e, κ_e)
    @tensor begin
        M_ep[i, j, k, l] = dμdκ(B, φ, γ_e)[i, j, k, l]*first_contraction - dμdγ(B, φ, γ_e, κ_e)[i, j, k, l]*second_contraction
        M_ep[i, j, k, l] = M_ep[i, j, k, l] + dμdB(φ, γ_e, κ_e)[i, j]*((1 + ymix(B, φ, γ_e, κ_e))^ξ)*λκ(B, φ, γ_e, κ_e)[k, l]*dyΦdEB(B, φ, γ_e, κ_e) + dμdφ(B, φ, γ_e, κ_e)[i, j]*fourth_contraction[k, l]
    end
    return M_ep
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


function I_rotational(B::Float64, φ::Float64)::Float64
    I_val = (1 - φ)*(π/60)*(1-θ_I*B)*ρ*(dmax^5)
    return I_val
end


function incremental_stiffness_function(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    incremental_stiffness = [[reshape(Eep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, φ, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, φ, γ_e, κ_e), (ndim^2, ndim^2))]]
    return incremental_stiffness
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

    incremental_stiffness = incremental_stiffness_function(B, φ, γ_e, κ_e)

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
    ε_u = inv(Eku)*(σ_dot[control] - Ekk*ε_dot[.!control])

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
