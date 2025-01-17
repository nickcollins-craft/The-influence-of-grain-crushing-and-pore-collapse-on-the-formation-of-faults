#= This file hols functions that are used in the linear stability analysis of the model, and not for temporal integration =#
using ForwardDiff
using LinearAlgebra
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


# Similarly, allocating versions of φmin, φmax, χ and l_e
function φmin(state_variables)
    φmin_val = 1 - α_lower*((1 - state_variables[1])^l_index)*exp(-l_index*state_variables[1])
    return φmin_val
end


function φmax(state_variables)
    φmax_val = 1 - α_upper*((1 - state_variables[1])^u_index)*exp(-u_index*state_variables[1])
    return φmax_val
end


function χ_allocating_LSA(state_variables)
    χ_val = (state_variables[2] - φmin(state_variables))/(φmax(state_variables) - φmin(state_variables))
    return χ_val
end


function l_e(state_variables)
    l_e_val = dmax*sqrt(1 - θ_κ*state_variables[1])
    return l_e_val
end


# Differentiate χ with respect to the state variables
function dχ(state_variables)
    dχ_val = ForwardDiff.gradient(χ_allocating_LSA, state_variables)
    return dχ_val
end


# Get the breakage energy
function EBfunc(state_variables)
    EB_val = -1*dΨ(state_variables)[1]
    return EB_val
end


# Get the stress
function τfunc(state_variables)
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ_allocating_LSA(state_variables))*dΨ(state_variables)[2]*vectorised_I()
    return τ_val
end


# Mean stress
function pfunc(state_variables)
    p_val = (τfunc(state_variables)[1] + τfunc(state_variables)[5] + τfunc(state_variables)[9])/3
    return p_val
end


# Deviatoric stress
function sfunc(state_variables)
    sfunc_val = τfunc(state_variables) - pfunc(state_variables)*vectorised_I()
    return sfunc_val
end


# Couple stress
function μfunc(state_variables)
    μ_val = dΨ(state_variables)[12:20]
    return μ_val
end


# Mean couple stress
function μpfunc(state_variables)
    μp_val = (μfunc(state_variables)[1] + μfunc(state_variables)[5] + μfunc(state_variables)[9])/3
    return μp_val
end


# Deviatoric couple stress
function mfunc(state_variables)
    mfunc_val = μfunc(state_variables) - μpfunc(state_variables)*vectorised_I()
    return mfunc_val
end


# Deviatoric stress invariant
function qfunc(state_variables)
    q_val = sqrt(h1*dot(sfunc(state_variables), sfunc(state_variables)) + h2*dot(sfunc(state_variables), sfunc(state_variables)[transpose_9x1]) + (1/(l_e(state_variables)^2))*(h3*dot(mfunc(state_variables), mfunc(state_variables)) + h4*dot(mfunc(state_variables), mfunc(state_variables)[transpose_9x1])))
    return q_val
end


# F function
function Ffunc(state_variables)
    F_val = (sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ_allocating_LSA(state_variables))
    return F_val
end


# ω function
function ωfunc(state_variables)
    ωfunc_val = (π/2)*(1 - χ_allocating_LSA(state_variables)*Heaviside(Ffunc(state_variables)))
    return ωfunc_val
end


# Yield function
function yfunc(state_variables)
    yfunc_val = (Ffunc(state_variables)^2) - ((qfunc(state_variables)/(M*pfunc(state_variables)))^2) - 1
    return yfunc_val
end


# Now, differentiate the stress with respect to the state variables
function dτ(state_variables)
    dτ_val = ForwardDiff.jacobian(τfunc, state_variables)
    return dτ_val
end


# Now write some helper functions to make our life easier that follow directly from the autoderivatives
function dτdB(state_variables)
    dτdB_val = dτ(state_variables)[:, 1]
    return dτdB_val
end


function dτdφ(state_variables)
    dτdφ_val = dτ(state_variables)[:, 2]
    return dτdφ_val
end


function dτdγ(state_variables)
    dτdγ_val = dτ(state_variables)[:, 3:11]
    return dτdγ_val
end


function dτdκ(state_variables)
    dτdκ_val = dτ(state_variables)[:, 12:20]
    return dτdκ_val
end


function dμdB(state_variables)
    dμdB_val = d²Ψ(state_variables)[12:20, 1]
    return dμdB_val
end


function dμdφ(state_variables)
    dμdφ_val = d²Ψ(state_variables)[12:20, 2]
    return dμdφ_val
end


function dμdγ(state_variables)
    dμdγ_val = d²Ψ(state_variables)[12:20, 3:11]
    return dμdγ_val
end


function dμdκ(state_variables)
    dμdκ_val = d²Ψ(state_variables)[12:20, 12:20]
    return dμdκ_val
end


function dEBdφ(state_variables)
    dEBdφ_val = -1*d²Ψ(state_variables)[1, 2]
    return dEBdφ_val
end


function dEBdγ(state_variables)
    dEBdγ_val = -1*d²Ψ(state_variables)[1, 3:11]
    return dEBdγ_val
end


function dEBdκ(state_variables)
    dEBdκ_val = -1*d²Ψ(state_variables)[1, 12:20]
    return dEBdκ_val
end


function dχdB(state_variables)
    dχdB_val = dχ(state_variables)[1]
    return dχdB_val
end


function dχdφ(state_variables)
    dχdφ_val = dχ(state_variables)[2]
    return dχdφ_val
end


# Now we (manually) write the derivatives with respect to the yield surface in mixed space
function dydEB(state_variables)
    dymixdEB_val = ((1 - state_variables[1])/sqrt(Ec*EBfunc(state_variables)))*Ffunc(state_variables)
    return dymixdEB_val
end


function dydB(state_variables)
    dymixdB_val = -2*sqrt(EBfunc(state_variables)/Ec)*Ffunc(state_variables)
    return dymixdB_val
end


function dydχ(state_variables)
    dymixdχ_val = -2*ζ*Ffunc(state_variables)
    return dymixdχ_val
end


function dydτ(state_variables)
    deviatorpart = 2*(h1*sfunc(state_variables) + h2*sfunc(state_variables)[transpose_9x1])/((M*pfunc(state_variables))^2)
    tracepart = ((-2*(qfunc(state_variables)^2))/(3*(M^2)*(pfunc(state_variables)^3)))*vectorised_I()
    dydτ_val = tracepart + deviatorpart
    return dydτ_val
end


function dydμ(state_variables)
    dydμ_val = (2/((l_e(state_variables)*M*pfunc(state_variables))^2))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
    return dydμ_val
end


function dydq(state_variables)
    dydq_val = 2*qfunc(state_variables)/((M*pfunc(state_variables))^2)
    return dydq_val
end


# Manually get dpdτ
function dpdτ(state_variables)
    dpdτ_val = (1/3)*vectorised_I()
    return dpdτ_val
end


# Get the derivatives of q with respect to the state variables
function dq(state_variables)
    dq_val = ForwardDiff.gradient(qfunc, state_variables)
    return dq_val
end


function dqdB(state_variables)
    dqdB_val = dq(state_variables)[1]
    return dqdB_val
end


# Get the terms that act on the solid fraction rates
function dφedotdεvedot(state_variables)
    dφedotdεvedot = state_variables[2]*(1 - χ_allocating_LSA(state_variables))
    return dφedotdεvedot
end


function dεvedotdγedot(state_variables)
    dεvedotdγedot_val = vectorised_I()
    return dεvedotdγedot_val
end


function dφpdotdεvpdot(state_variables)
    dφpdotdεvpdot = state_variables[2]
    return dφpdotdεvpdot
end


function dεvpdotdγpdot(state_variables)
    dεvpdotdγpdot_val = vectorised_I()
    return dεvpdotdγpdot_val
end


# Get the (non λ) parts of the flow rules
function dyΦdEBfunc(state_variables)
    dyΦdEBfunc_val = Mac(Ffunc(state_variables))*((2*(1 - state_variables[1])/(sqrt(EBfunc(state_variables)*Ec))))*cos(ωfunc(state_variables))^2
    return dyΦdEBfunc_val
end


function dyΦdτfunc(state_variables)
    dyΦdτfunc_val = Ffunc(state_variables)*((2*(1 - state_variables[1]))/(3*pfunc(state_variables)))*sqrt(EBfunc(state_variables)/Ec)*(sin(ωfunc(state_variables))^2)*vectorised_I() + (2/((M*pfunc(state_variables))^2))*(h1*sfunc(state_variables) + h2*sfunc(state_variables)[transpose_9x1])
    return dyΦdτfunc_val
end


function dyΦdμfunc(state_variables)
    dyΦdμfunc_val = (2/((l_e(state_variables)*M*pfunc(state_variables))^2))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
    return dyΦdμfunc_val
end


# Now write helper terms for the denominator of λ
function λ_den_EB_part(state_variables)
    λ_den_EB_val = dydEB(state_variables)*(transpose(dEBdφ(state_variables)*(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dEBdγ(state_variables))*dyΦdτfunc(state_variables) + transpose(dEBdκ(state_variables))*dyΦdμfunc(state_variables))
    return λ_den_EB_val
end


function λ_den_B_part(state_variables)
    λ_den_B_val = -1*(dydB(state_variables) + dydq(state_variables)*dqdB(state_variables))*dyΦdEBfunc(state_variables)
    return λ_den_B_val
end


function λ_den_χ_part(state_variables)
    λ_den_χ_val = dydχ(state_variables)*(dχdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables))*dyΦdτfunc(state_variables) - dχdB(state_variables)*dyΦdEBfunc(state_variables))
    return λ_den_χ_val
end


function λ_den_τ_part(state_variables)
    λ_den_τ_val = transpose(dydτ(state_variables))*((dτdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dτdγ(state_variables))*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))
    return λ_den_τ_val
end


function λ_den_μ_part(state_variables)
    λ_den_μ_val = transpose(dydμ(state_variables))*((dμdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dμdγ(state_variables))*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))
    return λ_den_μ_val
end


# Now we can get the denominator of λ
function λ_denom(state_variables)
    λ_denom_val = λ_den_EB_part(state_variables) + λ_den_B_part(state_variables) + λ_den_χ_part(state_variables) + λ_den_τ_part(state_variables) + λ_den_μ_part(state_variables)
    return λ_denom_val
end


# Now we write some helper functions to help with the numerator of λ
function λ_γ_EB_part(state_variables)
    λ_γ_EB_val = dydEB(state_variables)*(dEBdγ(state_variables) + dEBdφ(state_variables)*dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables))
    return λ_γ_EB_val
end


function λ_γ_χ_part(state_variables)
    λ_γ_χ_val = dydχ(state_variables)*dχdφ(state_variables)*dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables)
    return λ_γ_χ_val
end


function λ_γ_τ_part(state_variables)
    λ_γ_τ_val = transpose(dydτ(state_variables))*(dτdγ(state_variables) + dτdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables)))
    return λ_γ_τ_val[:]
end


function λ_γ_μ_part(state_variables)
    λ_γ_μ_val = transpose(dydμ(state_variables))*(dμdγ(state_variables) + dμdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables)))
    return λ_γ_μ_val[:]
end


function λ_κ_EB_part(state_variables)
    λ_κ_EB_val = dydEB(state_variables)*dEBdκ(state_variables)
    return λ_κ_EB_val
end


function λ_κ_τ_part(state_variables)
    λ_κ_τ_val = transpose(dydτ(state_variables))*dτdκ(state_variables)
    return λ_κ_τ_val[:]
end


function λ_κ_μ_part(state_variables)
    λ_κ_μ_val = transpose(dydμ(state_variables))*dμdκ(state_variables)
    return λ_κ_μ_val[:]
end


# Now get the λ_γ and λ_κ tensors
function λ_γ_numerator(state_variables)
    λ_γ_val = λ_γ_EB_part(state_variables)[:] + λ_γ_χ_part(state_variables)[:] + λ_γ_τ_part(state_variables) + λ_γ_μ_part(state_variables)
    return λ_γ_val
end


function λ_κ_numerator(state_variables)
    λ_κ_val = λ_κ_EB_part(state_variables) + λ_κ_τ_part(state_variables) + λ_κ_μ_part(state_variables)
    return λ_κ_val
end


function λ_γ(state_variables)
    λ_γ_val = λ_γ_numerator(state_variables)/λ_denom(state_variables)
    return λ_γ_val
end


function λ_κ(state_variables)
    λ_κ_val = λ_κ_numerator(state_variables)/λ_denom(state_variables)
    return λ_κ_val
end


# Get λ for the sake of completeness
function λfunc(state_variables, γ_t_dot, κ_t_dot)
    λ_val = transpose(λ_γ(state_variables))*γ_t_dot + transpose(λ_κ(state_variables))*κ_t_dot
    return λ_val
end


# Now write some functions giving us the components of the bifurcation matrix
function Eepfunc(state_variables)
    elastic_part = dτdγ(state_variables) + dτdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables))
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Eep_val = elastic_part - ((dτdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dτdγ(state_variables))*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Eep_val = elastic_part
    end
    return Eep_val
end


function Fepfunc(state_variables)
    elastic_part = dτdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Fep_val = elastic_part - (dτdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables))*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Fep_val = elastic_part
    end
    return Fep_val
end


function Kepfunc(state_variables)
    elastic_part = dμdγ(state_variables) + dμdφ(state_variables)*dφedotdεvedot(state_variables)*transpose(dεvedotdγedot(state_variables))
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Kep_val = elastic_part - ((dμdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dμdγ(state_variables))*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Kep_val = elastic_part
    end
    return Kep_val
end


function Mepfunc(state_variables)
    elastic_part = dμdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        Mep_val = elastic_part - ((dμdφ(state_variables)*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables)) + dμdγ(state_variables))*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Mep_val = elastic_part
    end
    return Mep_val
end