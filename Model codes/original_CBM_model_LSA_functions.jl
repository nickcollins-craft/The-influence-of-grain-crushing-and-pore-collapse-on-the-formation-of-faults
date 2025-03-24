#= This file hols functions that are used in the linear stability analysis of the model, and not for temporal integration =#
using ForwardDiff
using LinearAlgebra
include("original_CBM_material_parameters.jl")
include("original_CBM_model_functions.jl")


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


# Get an allocating version of l_e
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
    τ_val = dΨ(state_variables)[2:10]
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
    μ_val = dΨ(state_variables)[11:19]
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


# Yield function
function yfunc(state_variables)
    yfunc_val = (EBfunc(state_variables)/Ec)*((1 - state_variables[1])^2) + (qfunc(state_variables)/(M*pfunc(state_variables)))^2 - 1
    return yfunc_val
end


# Now write some helper functions to make our life easier that follow directly from the autoderivatives
function dτdB(state_variables)
    dτdB_val = d²Ψ(state_variables)[2:10, 1]
    return dτdB_val
end


function dτdγ(state_variables)
    dτdγ_val = d²Ψ(state_variables)[2:10, 2:10]
    return dτdγ_val
end


function dτdκ(state_variables)
    dτdκ_val = d²Ψ(state_variables)[2:10, 11:19]
    return dτdκ_val
end


function dμdB(state_variables)
    dμdB_val = d²Ψ(state_variables)[11:19, 1]
    return dμdB_val
end


function dμdγ(state_variables)
    dμdγ_val = d²Ψ(state_variables)[11:19, 2:10]
    return dμdγ_val
end


function dμdκ(state_variables)
    dμdκ_val = d²Ψ(state_variables)[11:19, 11:19]
    return dμdκ_val
end


# Get the derivatives of y with respect to the state variables
function dy(state_variables)
    dy_val = ForwardDiff.gradient(yfunc, state_variables)
    return dy_val
end


# Get the (non λ) parts of the flow rules
function dyΦdEBfunc(state_variables)
    dyΦdEBfunc_val = 2*((1 - state_variables[1])^2)*(cosd(ω)^2)/Ec
    return dyΦdEBfunc_val
end


function dyΦdτfunc(state_variables)
    dyΦdτfunc_val = (2*EBfunc(state_variables)*((1 - state_variables[1])^2)*(sind(ω)^2))/(3*pfunc(state_variables)*Ec)*vectorised_I() + (2/((M*pfunc(state_variables))^2))*(h1*sfunc(state_variables) + h2*sfunc(state_variables)[transpose_9x1])
    return dyΦdτfunc_val
end


function dyΦdμfunc(state_variables)
    dyΦdμfunc_val = (2/((l_e(state_variables)*M*pfunc(state_variables))^2))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
    return dyΦdμfunc_val
end


# Now write the helper functions we need to get the expression for λ
function λ_den_γ_part(state_variables)
    λ_den_γ_val = transpose(dy(state_variables)[2:10])*dyΦdτfunc(state_variables)
    return λ_den_γ_val
end


function λ_den_κ_part(state_variables)
    λ_den_κ_val = transpose(dy(state_variables)[11:19])*dyΦdμfunc(state_variables)
    return λ_den_κ_val
end


function λ_den_B_part(state_variables)
    λ_den_B_val = dy(state_variables)[1]*dyΦdEBfunc(state_variables)
    return λ_den_B_val
end


function λ_den(state_variables)
    λ_den_val = λ_den_γ_part(state_variables) + λ_den_κ_part(state_variables) - λ_den_B_part(state_variables)
    return λ_den_val
end


function λ_γ_numerator(state_variables)
    λ_γ_val = dy(state_variables)[2:10]
    return λ_γ_val
end


function λ_κ_numerator(state_variables)
    λ_κ_val = dy(state_variables)[11:19]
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
    elastic_part = dτdγ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[20] > 0.0
        Eep_val = elastic_part - (dτdγ(state_variables)*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Eep_val = elastic_part
    end
    return Eep_val
end


function Fepfunc(state_variables)
    elastic_part = dτdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[20] > 0.0
        Fep_val = elastic_part - (dτdγ(state_variables)*dyΦdτfunc(state_variables) + dτdκ(state_variables)*dyΦdμfunc(state_variables) - dτdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Fep_val = elastic_part
    end
    return Fep_val
end


function Kepfunc(state_variables)
    elastic_part = dμdγ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[20] > 0.0
        Kep_val = elastic_part - (dμdγ(state_variables)*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_γ(state_variables))
    else
        Kep_val = elastic_part
    end
    return Kep_val
end


function Mepfunc(state_variables)
    elastic_part = dμdκ(state_variables)
    # Use the (numerical) value of λ to check plasticity
    if state_variables[20] > 0.0
        Mep_val = elastic_part - (dμdγ(state_variables)*dyΦdτfunc(state_variables) + dμdκ(state_variables)*dyΦdμfunc(state_variables) - dμdB(state_variables)*dyΦdEBfunc(state_variables))*transpose(λ_κ(state_variables))
    else
        Mep_val = elastic_part
    end
    return Mep_val
end