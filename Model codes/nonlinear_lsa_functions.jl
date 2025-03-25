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


function χ(state_variables)
    χ_val = (state_variables[2] - φmin(state_variables))/(φmax(state_variables) - φmin(state_variables))
    return χ_val
end


function l_e(state_variables)
    l_e_val = dmax*sqrt(1 - θ_κ*state_variables[1])
    return l_e_val
end


# Get the breakage energy
function EBfunc(state_variables)
    EB_val = -1*dΨ(state_variables)[1]
    return EB_val
end


# Get the stress
function τfunc(state_variables)
    τ_val = dΨ(state_variables)[3:11] + state_variables[2]*(1 - χ(state_variables))*dΨ(state_variables)[2]*vectorised_I()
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
    if c == 0
        F_val = sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables)
    else
        F_val = sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]) - ζ*χ(state_variables) - Heaviside(-1*pfunc(state_variables))*(pfunc(state_variables)/(state_variables[2]*(1 - state_variables[1])*c))
    end
    return F_val
end


# ω function
function ωfunc(state_variables)
    ωfunc_val = (π/2)*(1 - χ(state_variables)*Heaviside(Ffunc(state_variables)))
    return ωfunc_val
end


# Yield function
function yfunc(state_variables)
    yfunc_val = (Ffunc(state_variables)^2) + ((EBfunc(state_variables)/Ec)*((1 - state_variables[1])*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2])^2 - 2*Ffunc(state_variables)*sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1]*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2]))*(sin(ωfunc(state_variables))^2) + ((qfunc(state_variables)/(M*pfunc(state_variables) + state_variables[2]*(1 - state_variables[1])*c))^2) - 1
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


# Get the derivatives of y with respect to the state variables
function dy(state_variables)
    dy_val = ForwardDiff.gradient(yfunc, state_variables)
    return dy_val
end


# Get the terms that act on the solid fraction rates
function dφedotdεvedot(state_variables)
    dφedotdεvedot = state_variables[2]*(1 - χ(state_variables))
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
    println("In dyΦdτfunc")
    println("Ffunc(state_variables) = ", Ffunc(state_variables))
    println("EBfunc(state_variables) = ", EBfunc(state_variables))
    println("pfunc(state_variables) = ", pfunc(state_variables))
    println("dΨ(state_variables)[2] = ", dΨ(state_variables)[2])
    println("ωfunc(state_variables) = ", ωfunc(state_variables))
    println("sfunc(state_variables) = ", sfunc(state_variables))
    readline()
    dyΦdτfunc_val = (Ffunc(state_variables) - sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[1])*(state_variables[2]/pfunc(state_variables))*dΨ(state_variables)[2])*((2*(1 - state_variables[1]))/(3*pfunc(state_variables)))*sqrt(EBfunc(state_variables)/Ec)*(sin(ωfunc(state_variables))^2)*vectorised_I() + (2/((M*pfunc(state_variables) + state_variables[2]*(1 - state_variables[1])*c)^2))*(h1*sfunc(state_variables) + h2*sfunc(state_variables)[transpose_9x1])
    return dyΦdτfunc_val
end


function dyΦdμfunc(state_variables)
    dyΦdμfunc_val = (2/(((l_e(state_variables)*M*pfunc(state_variables) + state_variables[2]*(1 - state_variables[1])*c)^2)))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
    return dyΦdμfunc_val
end


# Now write the helper functions we need to get the expression for λ
function λ_den_γ_part(state_variables)
    λ_den_γ_val = transpose(dy(state_variables)[3:11])*dyΦdτfunc(state_variables)
    return λ_den_γ_val
end


function λ_den_κ_part(state_variables)
    λ_den_κ_val = transpose(dy(state_variables)[12:20])*dyΦdμfunc(state_variables)
    return λ_den_κ_val
end


function λ_den_φ_part(state_variables)
    λ_den_φ_val = dy(state_variables)[2]*transpose(dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables) - dφpdotdεvpdot(state_variables)*dεvpdotdγpdot(state_variables))*dyΦdτfunc(state_variables)
    return λ_den_φ_val
end


function λ_den_B_part(state_variables)
    λ_den_B_val = dy(state_variables)[1]*dyΦdEBfunc(state_variables)
    return λ_den_B_val
end


function λ_den(state_variables)
    λ_den_val = λ_den_γ_part(state_variables) + λ_den_κ_part(state_variables) + λ_den_φ_part(state_variables) - λ_den_B_part(state_variables)
    return λ_den_val
end


function λ_γ_numerator(state_variables)
    λ_γ_val = dy(state_variables)[3:11] + dy(state_variables)[2]*dφedotdεvedot(state_variables)*dεvedotdγedot(state_variables)
    return λ_γ_val
end


function λ_κ_numerator(state_variables)
    λ_κ_val = dy(state_variables)[12:20]
    return λ_κ_val
end


function λ_γ(state_variables)
    λ_γ_val = λ_γ_numerator(state_variables)/λ_den(state_variables)
    return λ_γ_val
end


function λ_κ(state_variables)
    λ_κ_val = λ_κ_numerator(state_variables)/λ_den(state_variables)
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
    println("elastic_part = ", elastic_part)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[21] > 0.0
        println("plasticity triggered")
        println("dτdφ(state_variables) = ", dτdφ(state_variables))
        println("dφedotdεvedot(state_variables) = ", dφedotdεvedot(state_variables))
        println("dεvedotdγedot(state_variables) = ", dεvedotdγedot(state_variables))
        println("dφpdotdεvpdot(state_variables) = ", dφpdotdεvpdot(state_variables))
        println("dεvpdotdγpdot(state_variables) = ", dεvpdotdγpdot(state_variables))
        println("dyΦdτfunc(state_variables) = ", dyΦdτfunc(state_variables))
        println("dτdκ(state_variables) = ", dτdκ(state_variables))
        println("dyΦdμfunc(state_variables) = ", dyΦdμfunc(state_variables))
        println("dτdB(state_variables) = ", dτdB(state_variables))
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