# A file to hold the model functions

using Base
using LinearAlgebra
include("CBM_original_material_parameters.jl")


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


# Fill out the elastic stiffness tensors
Celastic = zeros(Float64, (ndim, ndim, ndim, ndim))
Delastic = zeros(Float64, (ndim, ndim, ndim, ndim))
for i = 1:ndim
    for j = 1:ndim
        for k = 1:ndim
            for l = 1:ndim
                Celastic[i, j, k, l] = (K - 2*G/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end


# τ function
function τ(B::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    τval = zeros(Float64, (ndim, ndim))
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    τval[i, j] = τval[i, j] + (1 - θ_γ*B)*Celastic[i, j, k, l]*γ_e[k, l]
                end
            end
        end
    end
    return τval
end


# μ function
function μ(B::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    μval = zeros(Float64, (ndim, ndim))
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    μval[i, j] = μval[i, j] + (x_r^2)*(1 - θ_κ*B)*Delastic[i, j, k, l]*κ_e[k, l]
                end
            end
        end
    end
    return μval
end


# Breakage energy
function EB(γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    eb = 0
    for i = 1:ndim
        for j = 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    eb = eb + (θ_γ/2)*Celastic[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + (x_r^2)*(θ_κ/2)*Delastic[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
                end
            end
        end
    end
    return eb
end


# Elastic length scale
function ell(B::Float64)::Float64
    # For the sake of convenience, check positive B here
    if B < 0.0
        B_use = 0.0
    else
        B_use = B
    end
    ell = x_r*sqrt(1 - θ_κ*B_use)
    return ell
end


# Isotropic presure
function p(B::Float64, γ_e::Array{Float64, 2})::Float64
    p = (1/ndim)*(τ(B, γ_e)[1, 1] + τ(B, γ_e)[2, 2] + τ(B, γ_e)[3, 3])
    return p
end


# Isotropic pressure for μ
function momp(B::Float64, κ_e::Array{Float64, 2})::Float64
    momp = (1/ndim)*(μ(B, κ_e)[1, 1] + μ(B, κ_e)[2, 2] + μ(B, κ_e)[3, 3])
    return momp
end


# Deviator stress
function s_dev(B::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    pmat = p(B, γ_e)*Matrix(1.0I, ndim, ndim)
    s_dev = τ(B, γ_e) - pmat
    return s_dev
end


# μ deviator stress
function m_dev(B::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    mompmat = momp(B, κ_e)*Matrix(1.0I, ndim, ndim)
    m_dev = μ(B, κ_e) - mompmat
    return m_dev
end


# Second deviatoric stress invariant
function q(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    qsquare = 0.0
    for i = 1:ndim
        for j = 1:ndim
            qsquare = qsquare + h1*s_dev(B, γ_e)[i, j]*s_dev(B, γ_e)[i, j] + h2*s_dev(B, γ_e)[i, j]*s_dev(B, γ_e)[j, i] + (1/(ell(B))^2)*(h3*m_dev(B, κ_e)[i, j]*m_dev(B, κ_e)[i, j] + h4*m_dev(B, κ_e)[i, j]*m_dev(B, κ_e)[j, i])
        end
    end
    q = sqrt(qsquare)
    return q
end


# Yield surface
function ymix(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    ymix = ((EB(γ_e, κ_e)*((1 - B)^2))/Ec) + ((q(B, γ_e, κ_e)/(M*p(B, γ_e)))^2) - 1
    return ymix
end


# functions for the flow rules (minus λ)
function dyΦdτ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    sbit = s_dev(B, γ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, γ_e))^2)
    tracepart = ((2*EB(γ_e, κ_e)*((1 - B)^2)*(sind(ω))^2)/(3*p(B, γ_e)*Ec))*Matrix(1.0I, ndim, ndim)
    dyΦdτ = tracepart + deviatorpart
    return dyΦdτ
end


function dyΦdμ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dyΦdμ = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            dyΦdμ[i, j] = (2*(h3*m_dev(B, κ_e)[i, j] + h4*m_dev(B, κ_e)[j, i]))/((ell(B)*M*p(B, γ_e))^2)
        end
    end
    return dyΦdμ
end


function dyΦdEB(B::Float64)::Float64
    dyΦdEB = (2*((1 - B)^2)*(cosd(ω))^2)/Ec
    return dyΦdEB
end


# Now we function a series of helper functions on the way to λ
function dydτ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    sbit = s_dev(B, γ_e)
    sbit_T = transpose(sbit)
    deviatorpart = 2*(h1*sbit + h2*sbit_T)/((M*p(B, γ_e))^2)
    tracepart = ((-2*(q(B, γ_e, κ_e)^2))/(3*(M^2)*(p(B, γ_e)^3)))*Matrix(1.0I, ndim, ndim)
    dydτ = tracepart + deviatorpart
    return dydτ
end


function dydμ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    dydμ = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            dydμ[i, j] = (2/((ell(B)*M*p(B, γ_e))^2))*(h3*m_dev(B, κ_e)[i, j] + h4*m_dev(B, κ_e)[j, i])
        end
    end
    return dydμ
end


function dydEB(B::Float64)::Float64
    dydEB = ((1 - B)^2)/Ec
    return dydEB
end


function dydB(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    dydB = (-2*(1 - B)*EB(γ_e, κ_e))/Ec
    return dydB
end


function dτdγ(B::Float64)::Array{Float64, 4}
    dτdγ = (1 - θ_γ*B)*Celastic
    return dτdγ
end


function dτdB(γ_e::Array{Float64, 2})::Array{Float64, 2}
    dτdB = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    dτdB[i, j] = dτdB[i, j] + -θ_γ*Celastic[i, j, k, l]*γ_e[k, l]
                end
            end
        end
    end
    return dτdB
end


function dμdκ(B::Float64)::Array{Float64, 4}
    dμdκ = (x_r^2)*(1 - θ_κ*B)*Delastic
    return dμdκ
end


function dμdB(κ_e::Array{Float64, 2})::Array{Float64, 2}
    dμdB = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    dμdB[i, j] = dμdB[i, j] + -θ_κ*(x_r^2)*Delastic[i, j, k, l]*κ_e[k, l]
                end
            end
        end
    end
    return dμdB
end


function dEBdγ(γ_e::Array{Float64, 2})::Array{Float64, 2}
    dEBdγ = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    dEBdγ[i, j] = dEBdγ[i, j] + θ_γ*Celastic[i, j, k, l]*γ_e[k, l]
                end
            end
        end
    end
    return dEBdγ
end


function dEBdκ(κ_e::Array{Float64, 2})::Array{Float64, 2}
    dEBdκ = zeros(Float64, (ndim, ndim))
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    dEBdκ[i, j] = dEBdκ[i, j] + (x_r^2)*θ_κ*Delastic[i, j, k, l]*κ_e[k, l]
                end
            end
        end
    end
    return dEBdκ
end


function γstresspart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γstresspart = zeros(Float64, (ndim, ndim))
    for k in 1:3
        for l in 1:3
            for i in 1:3
                for j in 1:3
                    γstresspart[k, l] = γstresspart[k, l] + dydτ(B, γ_e, κ_e)[i, j]*dτdγ(B)[i, j, k, l]
                end
            end
        end
    end
    return γstresspart
end


function γenergypart(B::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    γenergypart = zeros(Float64, (ndim, ndim))
    for k in 1:3
        for l in 1:3
            γenergypart[k, l] = dydEB(B)*dEBdγ(γ_e)[k, l]
        end
    end
    return γenergypart
end


function γpart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    γpart = γstresspart(B, γ_e, κ_e) + γenergypart(B, γ_e)
    return γpart
end


function κcouplepart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κcouplepart = zeros(Float64, (ndim, ndim))
    for k in 1:3
        for l in 1:3
            for i in 1:3
                for j in 1:3
                    κcouplepart[k, l] = κcouplepart[k, l] + dydμ(B, γ_e, κ_e)[i, j]*dμdκ(B)[i, j, k, l]
                end
            end
        end
    end
    return κcouplepart
end


function κenergypart(B::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κenergypart = dydEB(B)*dEBdκ(κ_e)
    return κenergypart
end


function κpart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    κpart = κcouplepart(B, γ_e, κ_e) + κenergypart(B, κ_e)
    return κpart
end


function AIJ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    println("Start of AIJ")
    AIJ = zeros(Float64, (ndim, ndim))
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    AIJ[i, j] = AIJ[i, j] + dτdγ(B)[i, j, k, l]*dyΦdτ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    println("End of AIJ")
    return AIJ
end


function BIJ(B::Float64, γ_e::Array{Float64, 2})::Array{Float64, 2}
    println("Start of BIJ")
    BIJ = dτdB(γ_e)*dyΦdEB(B)
    println("End of BIJ")
    return BIJ
end


function stresspart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of stresspart")
    stresspart = 0
    for i in 1:3
        for j in 1:3
            stresspart = stresspart + dydτ(B, γ_e, κ_e)[i, j]*(AIJ(B, γ_e, κ_e)[i, j] - BIJ(B, γ_e)[i, j])
        end
    end
    println("End of stresspart")
    return stresspart
end


function CIJ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    println("Start of CIJ")
    CIJ = zeros(Float64, (ndim, ndim))
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    CIJ[i, j] = CIJ[i, j] + dμdκ(B)[i, j, k, l]*dyΦdμ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    println("End of CIJ")
    return CIJ
end


function DIJ(B::Float64, κ_e::Array{Float64, 2})::Array{Float64, 2}
    println("Start of DIJ")
    DIJ = dμdB(κ_e)*dyΦdEB(B)
    println("End of DIJ")
    return DIJ
end


function couplepart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of couplepart")
    couplepart = 0
    for i in 1:3
        for j in 1:3
            couplepart = couplepart + dydμ(B, γ_e, κ_e)[i, j]*(CIJ(B, γ_e, κ_e)[i, j] - DIJ(B, κ_e)[i, j])
        end
    end
    println("End of couplepart")
    return couplepart
end


function EIJ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of EIJ")
    EIJ = 0
    for i in 1:ndim
        for j in 1:ndim
            EIJ = EIJ + dEBdγ(γ_e)[i, j]*dyΦdτ(B, γ_e, κ_e)[i, j]
        end
    end
    println("End of EIJ")
    return EIJ
end


function FIJ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of FIJ")
    FIJ = 0
    for i in 1:ndim
        for j in 1:ndim
            FIJ = FIJ + dEBdκ(κ_e)[i, j]*dyΦdμ(B, γ_e, κ_e)[i, j]
        end
    end
    println("End of FIJ")
    return FIJ
end


function energypart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of energypart")
    energypart = dydEB(B)*(EIJ(B, γ_e, κ_e)+FIJ(B, γ_e, κ_e))
    println("End of energypart")
    return energypart
end


function breakagepart(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of breakagepart")
    breakagepart = dydB(B, γ_e, κ_e)*dyΦdEB(B)
    println("End of breakagepart")
    return breakagepart
end


function λdenom(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    println("Start of λdenom")
    λdenom = stresspart(B, γ_e, κ_e) + couplepart(B, γ_e, κ_e) + energypart(B, γ_e, κ_e) - breakagepart(B, γ_e, κ_e)
    println("End of λdenom")
    return λdenom
end


function λγ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    println("Start of λγ")
    λγ = γpart(B, γ_e, κ_e)/λdenom(B, γ_e, κ_e)
    println("End of λγ")
    return λγ
end


function λκ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    λκ = κpart(B, γ_e, κ_e)/λdenom(B, γ_e, κ_e)
    return λκ
end


# Finally we function the plastic multiplier λ
function λfunc(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    println("Start of λfunc")
    λfunc = 0
    for i in 1:ndim
        for j in 1:ndim
            λfunc = λfunc + λγ(B, γ_e, κ_e)[i, j]*γtotdot[i, j] + λκ(B, γ_e, κ_e)[i, j]*κtotdot[i, j]
        end
    end
    println("End of λfunc")
    return λfunc
end


# We can now write the flow rules explicitly
function Bdot(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Float64
    println("Start of Bdot")
    bdot = mac(λfunc(B, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, γ_e, κ_e))^ξ)*dyΦdEB(B)
    println("End of Bdot")
    return bdot
end


function γpdot(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    γpdot = mac(λfunc(B, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, γ_e, κ_e))^ξ)*dyΦdτ(B, γ_e, κ_e)
    return γpdot
end


function κpdot(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    κpdot = mac(λfunc(B, γ_e, κ_e, γtotdot, κtotdot))*((1 + ymix(B, γ_e, κ_e))^ξ)*dyΦdμ(B, γ_e, κ_e)
    return κpdot
end


# Now we write the incremental tensors in h²plasticity form
function Eep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Eep = zeros(Float64, (ndim, ndim, ndim, ndim))
    for l in 1:ndim
        for k in 1:ndim
            for j in 1:ndim
                for i in 1:ndim
                    Eep[i, j, k, l] = dτdγ(B)[i, j, k, l] - ((1 + ymix(B, γ_e, κ_e))^ξ)*(AIJ(B, γ_e, κ_e)[i, j] - BIJ(B, γ_e)[i, j])*λγ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    return Eep
end


function Fep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Fep = zeros(Float64, (ndim, ndim, ndim, ndim))
    for l in 1:ndim
        for k in 1:ndim
            for j in 1:ndim
                for i in 1:ndim
                    Fep[i, j, k, l] = -((1 + ymix(B, γ_e, κ_e))^ξ)*(AIJ(B, γ_e, κ_e)[i, j] - BIJ(B, γ_e)[i, j])*λκ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    return Fep
end


function Kep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Kep = zeros(Float64, (ndim, ndim, ndim, ndim))
    for l in 1:ndim
        for k in 1:ndim
            for j in 1:ndim
                for i in 1:ndim
                    Kep[i, j, k, l] = -((1 + ymix(B, γ_e, κ_e))^ξ)*(CIJ(B, γ_e, κ_e)[i, j] - DIJ(B, κ_e)[i, j])*λγ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    return Kep
end


function Mep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Mep = zeros(Float64, (ndim, ndim, ndim, ndim))
    for l in 1:ndim
        for k in 1:ndim
            for j in 1:ndim
                for i in 1:ndim
                    Mep[i, j, k, l] = dμdκ(B)[i, j, k, l] - ((1 + ymix(B, γ_e, κ_e))^ξ)*(CIJ(B, γ_e, κ_e)[i, j] - DIJ(B, κ_e)[i, j])*λκ(B, γ_e, κ_e)[k, l]
                end
            end
        end
    end
    return Mep
end


# It is convenient to write the evolution laws for the state variables other than B
function γedot(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    println("Start of γedot")
    γedot = γtotdot - γpdot(B, γ_e, κ_e, γtotdot, κtotdot)
    println("End of γedot")
    return γedot
end


function κedot(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γtotdot::Array{Float64, 2}, κtotdot::Array{Float64, 2})::Array{Float64, 2}
    println("Start of κedot")
    κedot = κtotdot - κpdot(B, γ_e, κ_e, γtotdot, κtotdot)
    println("End of κedot")
    return κedot
end


# We write a function returning the rotational moment of inertia
function I_rotational(B::Float64)::Float64
    I_val = (π/60)*(1 - θ_I*B)*ρ*(x_r^5)
    return I_val
end


# Write a 4th order explicit Runge-Kutta function to do the integration in time
function RK4(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, γ_dot::Array{Float64, 2}, κ_dot::Array{Float64, 2}, dt)
    B_1 = Bdot(B, γ_e, κ_e, γ_dot, κ_dot)
    γ_e_1 = γedot(B, γ_e, κ_e, γ_dot, κ_dot)
    κ_e_1 = κedot(B, γ_e, κ_e, γ_dot, κ_dot)
    B_2 = Bdot(B + 0.5*dt*B_1, γ_e + 0.5*dt*γ_e_1, κ_e + 0.5*dt*κ_e_1, γ_dot, κ_dot)
    γ_e_2 = γedot(B + 0.5*dt*B_1, γ_e + 0.5*dt*γ_e_1, κ_e + 0.5*dt*κ_e_1, γ_dot, κ_dot)
    κ_e_2 = κedot(B + 0.5*dt*B_1, γ_e + 0.5*dt*γ_e_1, κ_e + 0.5*dt*κ_e_1, γ_dot, κ_dot)
    B_3 = Bdot(B + 0.5*dt*B_2, γ_e + 0.5*dt*γ_e_2, κ_e + 0.5*dt*κ_e_2, γ_dot, κ_dot)
    γ_e_3 = γedot(B + 0.5*dt*B_2, γ_e + 0.5*dt*γ_e_2, κ_e + 0.5*dt*κ_e_2, γ_dot, κ_dot)
    κ_e_3 = κedot(B + 0.5*dt*B_2, γ_e + 0.5*dt*γ_e_2, κ_e + 0.5*dt*κ_e_2, γ_dot, κ_dot)
    B_4 = Bdot(B + dt*B_3, γ_e + dt*γ_e_3, κ_e + dt*κ_e_3, γ_dot, κ_dot)
    γ_e_4 = γedot(B + dt*B_3, γ_e + dt*γ_e_3, κ_e + dt*κ_e_3, γ_dot, κ_dot)
    κ_e_4 = κedot(B + dt*B_3, γ_e + dt*γ_e_3, κ_e + dt*κ_e_3, γ_dot, κ_dot)
    B = B + (dt/6)*(B_1 + 2*B_2 + 2*B_3 + B_4)
    γ_e = γ_e + (dt/6)*(γ_e_1 + 2*γ_e_2 + 2*γ_e_3 + γ_e_4)
    κ_e = κ_e + (dt/6)*(κ_e_1 + 2*κ_e_2 + 2*κ_e_3 + κ_e_4)
    return B, γ_e, κ_e
end


# Write a function that includes the control parameters
function evolution_laws_control!(du, u, control, t)
    # Get the state variables
    B = u[1]
    γ_e = reshape(u[2:10], (ndim, ndim))
    κ_e = reshape(u[11:19], (ndim, ndim))

    # Get the initial values of the generalised stress and strain rates
    @views generalised_strain_rate = u[20:37]
    @views generalised_stress_rate = u[38:55]

    # Calculate the incremental stiffness as a matrix
    incremental_stiffness = [[reshape(Eep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, γ_e, κ_e), (ndim^2, ndim^2))]]

    # Get the stiffness relationship between the stress rates and the strain rates
    if sum(control) > 0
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
    end
    γtotdot = reshape(generalised_strain_rate[1:ndim^2], (ndim, ndim))
    κtotdot = reshape(generalised_strain_rate[(ndim^2 + 1):(2*ndim^2)], (ndim, ndim))

    du[1] = Bdot(B, γ_e, κ_e, γtotdot, κtotdot)
    du[2:10] = γedot(B, γ_e, κ_e, γtotdot, κtotdot)
    du[11:19] = κedot(B, γ_e, κ_e, γtotdot, κtotdot)
    du[20:37] = generalised_strain_rate - u[20:37]
    du[38:55] = generalised_stress_rate - u[38:55]
end
