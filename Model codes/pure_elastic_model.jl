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
    if x >= 0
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
    φ_min_val = α_l*(1-B_use)^l_index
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
    φ_max_val = α_u*(1-B_use)^u_index
    return φ_max_val
end


# Relative porosity function
function χ(B::Float64, φ::Float64)::Float64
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
                #Celastic_linear[i, j, k, l] = (K - 2*G/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Celastic_linear[i, j, k, l] = ((K/6) - (2*G/(9*K)))*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (G + Gc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (G - Gc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
                Delastic_linear[i, j, k, l] = (L - 2*H/3)*KroneckerDelta(i, j)*KroneckerDelta(k, l) + (H + Hc)*KroneckerDelta(i, k)*KroneckerDelta(j, l) + (H - Hc)*KroneckerDelta(i, l)*KroneckerDelta(j, k)
            end
        end
    end
end


# State a square matrix
kron = Matrix(1.0I, ndim, ndim)


# Energy time!
function A(γ_e)
    A_val = (K/2)*ε_v_e(γ_e) + 1
    return A_val
end


function Ψ_inv(B, γ_e, κ_e)
    Ψ = (1 - θ_γ*B)*p_ref*((2/(3*K))*(A(γ_e)^3) + (3/2)*G*A(γ_e)*(γ_inv(B, γ_e, κ_e)^2))
    return Ψ
end


@tensor function Ψ_tensor(B, γ_e)
    stiffness = zeros(Float64, (ndim, ndim, ndim, ndim))
    stiffness[i, j, k, l] = ((K/6) - (2*G/(9*K)))*kron[i, j]*kron[k, l] + (3*G/2)*(g1*kron[i, k]*kron[j, l] + g2*kron[i, l]*kron[j, k])
    Ψ_1 = (1 - θ_γ*B)*p_ref*A(γ_e)*stiffness[i, j, k, l]*γ_e[i, j]*γ_e[k, l]
    Ψ_2 = (1 - θ_γ*B)*p_ref*A(γ_e)*(2/3)*γ_e[i, j]*kron[i, j]
    Ψ_3 = (1 - θ_γ*B)*p_ref*A(γ_e)*(2/(3*K))
    Ψ = Ψ_1 + Ψ_2 + Ψ_3
    return Ψ
end


# Elastic stiffness tensor function including linear/non-linear switch
function Celastic(γ_e::Array{Float64, 2})::Array{Float64, 4}
    if linear
        return Celastic_linear
    else
        Celastic_val = ((ε_v_e(γ_e)/ε_v_e_ref)^(1/2))*Celastic_linear
        return Celastic_val
    end
end


# Elastic couple stiffness tensor function including linear/non-linear switch
function Delastic(γ_e::Array{Float64, 2})::Array{Float64, 4}
    if linear
        return Delastic_linear
    else
        Delastic_val = ((ε_v_e(γ_e)/ε_v_e_ref)^(1/2))*Delastic_linear
        return Delastic_val
    end
end


@tensor function C_dash(#=γ_e::Array{Float64, 2}=#)::Array{Float64, 2}
    Cdash = zeros(Float64, (ndim, ndim))
    #=# If statement for dealing with bad behaviour
    if ε_v_e(γ_e) <= 0.0
        vol_strain = ε_v_e_ref
    else
        vol_strain = ε_v_e(γ_e)
    end
    Cdash[k, l] = (1/(2*sqrt(ε_v_e_ref*vol_strain)))*Celastic_linear[i, j, k, l]*kron[i, j]=#
    Cdash[k, l] = Celastic_linear[i, j, k, l]*kron[i, j]
    return Cdash
end


@tensor function D_dash(#=γ_e::Array{Float64, 2}=#)::Array{Float64, 2}
    Ddash = zeros(Float64, (ndim, ndim))# If statement for dealing with bad behaviour
    #=if ε_v_e(γ_e) <= 0.0
        vol_strain = ε_v_e_ref
    else
        vol_strain = ε_v_e(γ_e)
    end
    Ddash[k, l] = (1/(2*sqrt(ε_v_e_ref*vol_strain)))*Delastic_linear[i, j, k, l]*kron[i, j]=#
    Ddash[k, l] = Delastic_linear[i, j, k, l]*kron[i, j]
    return Ddash
end


# τ function
function τ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    τval = zeros(Float64, (ndim, ndim))
    if linear
        @tensor begin
            τval[i, j] = (1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l]*γ_e[k, l]
        end
    else
        @tensor begin
            #τval[i, j] = (1-θ_γ*B)*Celastic(γ_e)[i, j, k, l]*γ_e[k, l] + ((1 - θ_γ*B)/2)*γ_e[i, j]*γ_e[k, l]*C_dash(γ_e)[k, l] + ((1 - θ_κ*B)/2)*κ_e[i, j]*κ_e[k, l]*D_dash(γ_e)[k, l]
            τval[i, j] = (1 - θ_γ*B)*p_ref*A(γ_e)*Celastic_linear[i, j, k, l]*γ_e[k, l]
            τval[i, j] = τval[i, j] + (1 - θ_γ*B)*p_ref*(K/2)*C_dash()[k, l]*γ_e[k, l]*γ_e[i, j]
            τval[i, j] = τval[i, j] + (K/2)*p_ref*(1 - θ_κ*B)*(dmax^2)*D_dash()[k, l]*κ_e[i, j]*κ_e[k, l]
        end
    end
    return τval
end


# μ function
@tensor function μ(B::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    μval = zeros(Float64, (ndim, ndim))
    if linear
        μval[i, j] = (1 - θ_κ*B)*(dmax^2)*Delastic_linear[i, j, k, l]*κ_e[k, l]
    else
        μval[i, j] = A(γ_e)*p_ref*(1 - θ_κ*B)*(dmax^2)*Delastic_linear[i, j, k, l]*κ_e[k, l]
    end
    return μval
end


# Breakage energy
@tensor function EB(γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    if linear
        eb = (θ_γ/2)*Celastic(γ_e)[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + (dmax^2)*(θ_κ/2)*Delastic(γ_e)[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    else
        eb = θ_γ*p_ref*A(γ_e)*Celastic_linear[i, j, k, l]*γ_e[i, j]*γ_e[k, l] + θ_κ*p_ref*A(γ_e)*(damx^2)*Delastic_linear[i, j, k, l]*κ_e[i, j]*κ_e[k, l]
    end
    return eb
end


# Isotropic presure
@tensor function p(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
        p = (1/ndim)*τ(B, γ_e, κ_e)[k, k]
    return p
end


# Isotropic pressure for μ
@tensor function momp(B::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Float64
    momp = (1/ndim)*μ(B, γ_e, κ_e)[k, k]
    return momp
end


# Deviator stress
function s_dev(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    pmat = p(B, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    s_dev = τ(B, γ_e, κ_e) - pmat
    return s_dev
end


# μ deviator stress
function m_dev(B::Float64, γ_e::Array{Float64}, κ_e::Array{Float64, 2})::Array{Float64, 2}
    mompmat = momp(B, γ_e, κ_e)*Matrix(1.0I, ndim, ndim)
    m_dev = μ(B, γ_e, κ_e) - mompmat
    return m_dev
end


# Second deviatoric stress invariant
@tensor function q(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Float64
    qsquare = h1*s_dev(B, γ_e, κ_e)[i, j]*s_dev(B, γ_e, κ_e)[i, j] + h2*s_dev(B, γ_e, κ_e)[i, j]*s_dev(B, γ_e, κ_e)[j, i] + (1/(ell(B))^2)*(h3*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[i, j] + h4*m_dev(B, γ_e, κ_e)[i, j]*m_dev(B, γ_e, κ_e)[j, i])
    q = sqrt(qsquare)
    return q
end


function dτdγ(B::Float64, γ_e::Array{Float64, 2},  κ_e::Array{Float64, 2})::Array{Float64, 4}
    dτdγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        dτdγ = (1 - θ_γ*B)*Celastic(γ_e)
    else
        dτdγ = (1 - θ_γ*B)*p_ref*A(γ_e)*Celastic_linear
        @tensor begin
            # Include x2 factor to begin with so we don't have derivatives w.r.t. γ_e[i, j]
            #=dτdγ[i, j, k, l] = (1 - θ_γ*B)*Celastic(γ_e)[i, j, k, l] + (1 - θ_γ*B)*(γ_e[i, j]*C_dash(γ_e)[k, l] + γ_e[i, j]*γ_e[k, l]*C_dashdash(γ_e))
            dτdγ[i, j, k, l] = dτdγ[i, j, k, l] + (1 - θ_κ*B)*(dmax^2)*κ_e[i, j]*D_dash(γ_e)[k, l]
            dτdγ[i, j, k, l] = dτdγ[i, j, k, l] + κ_e[i, j]*κ_e[k, l]*D_dashdash(γ_e)=#
            dτdγ[i, j, k, l] = dτdγ[i, j, k, l] + (1 - θ_γ*B)*p_ref*(K/2)*C_dash()[i, j]*γ_e[k, l]
            dτdγ[i, j, k, l] = dτdγ[i, j, k, l] + (1 - θ_γ*B)*p_ref*K*C_dash()[k, l]*γ_e[i, j]
        end
    end
    return dτdγ
end


function dτdκ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    dτdκ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        return dτdκ
    else
        @tensor begin
            # Include x2 factor
            #dτdκ[i, j, k, l] = (1 - θ_κ*B)*(dmax^2)*κ_e[i, j]*D_dash(γ_e)[k, l]
            dτdκ[i, j, k, l] = K*p_ref*(1 - θ_κ*B)*(dmax^2)*D_dash()[k, l]*κ_e[i, j]
        end
        return dτdκ
    end
end


function dμdγ(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    dμdγ = zeros(Float64, (ndim, ndim, ndim, ndim))
    if linear
        return dμdγ
    else
        @tensor begin
            #dμdγ[i, j, k, l] = D_dash(γ_e)[i, j]*(dmax^2)*(1 - θ_κ*B)*κ_e[k, l]
            dμdγ[i, j, k, l] = (K/2)*p_ref*(1 - θ_κ*B)*D_dash()[i, j]*κ_e[k, l]
        end
        return dμdγ
    end
end


function dμdκ(B::Float64, γ_e::Array{Float64})::Array{Float64, 4}
    if linear
        dμdκ = (dmax^2)*(1 - θ_κ*B)*Delastic()
    else
        dμdκ = A(γ_e)*p_ref*(1 - θ_κ*B)*(dmax^2)*Delastic()
    end
    return dμdκ
end


function dφedotdεvedot(φ::Float64)::Array{Float64, 2}
    dφedotdεvedot = -((2*ν_g)^(1/φ))*(1 - φ)*Matrix(1.0I, ndim, ndim)
    return dφedotdεvedot
end


# Now we write the incremental tensors in pure elasticity
@tensor function Eep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Eep = zeros(Float64, (ndim, ndim, ndim, ndim))
    Eep[i, j, k, l] = dτdγ(B, γ_e, κ_e)[i, j, k, l]
    return Eep
end


@tensor function Fep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Fep = zeros(Float64, (ndim, ndim, ndim, ndim))
    Fep[i, j, k, l] = dτdκ(B, γ_e, κ_e)[i, j, k, l]
    return Fep
end


@tensor function Kep(B::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})::Array{Float64, 4}
    Kep = zeros(Float64, (ndim, ndim, ndim, ndim))
    Kep[i, j, k, l] = dμdγ(B, γ_e, κ_e)[i, j, k, l]
    return Kep
end


@tensor function Mep(B::Float64, γ_e::Array{Float64, 2})::Array{Float64, 4}
    Mep = zeros(Float64, (ndim, ndim, ndim, ndim))
    Mep[i, j, k, l] = dμdκ(B, γ_e)[i, j, k, l]
    return Mep
end


# It is convenient to write the evolution laws for the state variables other than B
function γedot(γtotdot::Array{Float64, 2})::Array{Float64, 2}
    γedot = γtotdot
    return γedot
end


function κedot(κtotdot::Array{Float64, 2})::Array{Float64, 2}
    κedot = κtotdot
    return κedot
end


@tensor function φedot(φ::Float64, γtotdot::Array{Float64, 2})::Float64
    ε_v_e_dot = γedot(γtotdot)[k, k]
    φ_e_dot = -((2*ν_g)^(1/φ))*(1 - φ)*ε_v_e_dot
    return φ_e_dot
end


# We write a function returning the rotational moment of inertia
function I_rotational(B::Float64, φ::Float64)::Float64
    I_val = (1 - φ)*(π/60)*(1-θ_I*B)*ρ*(dmax^5)
    return I_val
end


# We write a function that returns the matrix between the known stresses and known strain rates
function Ekk_func(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, control)::Array{Float64, 2}
    # Get the incremental stiffness
    incremental_stiffness = [[reshape(Eep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(), (ndim^2, ndim^2))]; [reshape(Kep(), (ndim^2, ndim^2)) reshape(Mep(B, γ_e), (ndim^2, ndim^2))]]
    Ekk = incremental_stiffness[control, .!control]
    return Ekk
end


# We write a function that returns the residual vector for non-linear stress control
function stress_rate_residual!(residual, B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, ε_dot, stress_rates, control)::Array{Float64, 1}
    σ_k = stress_rates[control]
    ε_k = ε_dot[.!control]
    residual = Ekk_func(B, φ, γ_e, κ_e, control)*ε_k + Matrix(1.0I, sum(control), sum(control))*(σ_k - Ekk_func(B, φ, γ_e, κ_e, control)*ε_k) - σ_k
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
    incremental_stiffness = [[reshape(Eep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(B, γ_e, κ_e), (ndim^2, ndim^2))]; [reshape(Kep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Mep(B, γ_e), (ndim^2, ndim^2))]]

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

    du[1] = 0.0
    du[2] = φedot(φ, γtotdot)
    du[3:11] = γedot(γtotdot)
    du[12:20] = κedot(κtotdot)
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


# Write an implicit version that returns the state variables as a vector
function RK4implicit(current_state_vector, rate, control, dt)
    # Get the state
    B = current_state_vector[1]
    φ = current_state_vector[2]
    γ_e = reshape(current_state_vector[3:11], (ndim, ndim))
    κ_e = reshape(current_state_vector[12:20], (ndim, ndim))

    # Get the rates (treated numericall as state variables for our purpose)
    ε_dot = rate[1:18]
    σ_dot = rate[19:36]

    # Calculate the incremental stiffness as a matrix
    incremental_stiffness = [[reshape(Eep(B, γ_e, κ_e), (ndim^2, ndim^2)) reshape(Fep(), (ndim^2, ndim^2))]; [reshape(Kep(), (ndim^2, ndim^2)) reshape(Mep(B, γ_e), (ndim^2, ndim^2))]]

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


# Write a function that returns the critical value of γ11 for p_crit
function γ11crit(B::Float64, φ::Float64)::Float64
    if linear
        γ11_return = ((1 + ζ*χ(B, φ))/(1 - B))*sqrt((2*Ec)/(9*K*θ_γ))
    else
        γ11_return = ((((1 + ζ*χ(B, φ))/(1 - B))^2)*((2*Ec*sqrt(p_ref))/(9*sqrt(3)*(K^(3/2))*θ_γ)))^(2/5)
    end
    return γ11_return
end


# We write a function returning the critical pressure
function p_crit(B::Float64, φ::Float64)::Float64
    γ_crit = γ11crit(B, φ)
    γ_tensor = [γ_crit 0.0 0.0; 0.0 γ_crit 0.0; 0.0 0.0 γ_crit]
    κ_tensor = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    p_crit_val = p(B, γ_tensor, κ_tensor)
    return p_crit_val
end
