#= This file hols functions that are used in the linear stability analysis of the model, and not for temporal integration =#
using ForwardDiff
using LinearAlgebra
include("nonlinear_material_parameters_2.jl")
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


# Get τ from the energy potential
function τ_efunc(state_variables)
   τ_efunc_val = dΨ(state_variables)[1:9]
   return τ_efunc_val
end


# Get μ from the energy potential
function μfunc(state_variables)
    μfunc_val = dΨ(state_variables)[10:18]
    return μfunc_val
end


# Get η from the energy potential
function ηfunc(state_variables)
    ηfunc_val = dΨ(state_variables)[19]
    return ηfunc_val
end

# Get the thermodynamic pressure from the energy potential
function p_tfunc(state_variables)
    p_tfuncval = state_variables[19]*ηfunc(state_variables) - Ψ(state_variables)
    return p_tfuncval
end


# Get the breakage energy from the energy potential
function EBfunc(state_variables)
    EBfuncval = -1*dΨ(state_variables)[21]
    # Put protection against nonsensical values
    if EBfuncval < 0.0
        EBfuncval = 0.0
    elseif EBfuncval == NaN
        EBfuncval = 0.0
    end
    return EBfuncval
end


# Get the total stress
function τfunc(state_variables)
    τfuncvals = τ_efunc(state_variables) + p_tfunc(state_variables)*vectorised_I()
    return τfuncvals
end


# Get the elastic mean stress
function p_efunc(state_variables)
    p_efuncval = (1/3)*(τ_efunc(state_variables)[1] + τ_efunc(state_variables)[5] + τ_efunc(state_variables)[9])
    return p_efuncval
end


# Get the elastic deviatoric stress
function s_efunc(state_variables)
    s_efuncvals = τ_efunc(state_variables) - p_efunc(state_variables)*vectorised_I()
    return s_efuncvals
end


# Get the mean couple stress
function μ_pfunc(state_variables)
    μ_pfuncval = (1/3)*(μfunc(state_variables)[1] + μfunc(state_variables)[5] + μfunc(state_variables)[9])
    return μ_pfuncval
end


# Get the deviatoric couple-stress
function mfunc(state_variables)
    mfuncval = μfunc(state_variables) - μ_pfunc(state_variables)*vectorised_I()
    return mfuncval
end


# Internal length scale function
function l_efunc(state_variables)
    l_efuncval = dmax*NaNMath.sqrt(1 - θ_κ*state_variables[21])
    return l_efuncval
end


function q_efunc(state_variables)
    q_efuncval = NaNMath.sqrt(h1*dot(s_efunc(state_variables), s_efunc(state_variables)) + h2*dot(s_efunc(state_variables), s_efunc(state_variables)[transpose_9x1]) + (1/l_efunc(state_variables)^2)*(h3*dot(mfunc(state_variables), mfunc(state_variables)) + h4*dot(mfunc(state_variables), mfunc(state_variables)[transpose_9x1])))
    return q_efuncval
end


# Minimum solid fraction
function φminfunc(state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    φminfuncval = 1 - α_lower*((1 - state_variables[21])^l_index)*exp(-l_index*state_variables[21])
    return φminfuncval
end


# Maximum solid fraction
function φMaxfunc(state_variables)
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    φMaxfuncval = 1 - α_upper*((1 - state_variables[21])^u_index)*exp(-u_index*state_variables[21])
    return φMaxfuncval
end


# Relative solid fraction
function χfunc(state_variables)
    # Protect the case of B = 1 from causing a divide by zero
    if state_variables[21] == 1.0
        # In this case, the solid fraction is 1, so we should not be able to compact anymore, but can still dilate, so we want χ = 1
        χfuncval = 1
    else
        χfuncval = (state_variables[20] - φminfunc(state_variables))/(φminfunc(state_variables) - φminfunc(state_variables))
    end
    # Also protect against nonsensical values that may arise from accumulation of numerical errors
    if χfuncval < 0.0
        χfuncval = 0.0
    elseif χfuncval > 1.0
        χfuncval = 1.0
    end
    return χfuncval
end


# State locator function
function Ffunc(state_variables)
    # Protect from nonsenical B values
    if state_variables[21] < 0.0
        state_variables[21] = 0.0
    elseif state_variables[21] > 1.0
        state_variables[21] = 1.0
    elseif state_variables[21] == NaN
        state_variables[21] = 0.0
    end
    Ffuncval = NaNMath.sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[21]) - ζ*χfunc(state_variables)
    return Ffuncval
end


# Critical state χ function
function χ_csfunc(state_variables)
    # If ζ = 0, we can never actually achieve the critical state and we just take χ_cs to be equal to 1 to avoid numerical blow υ
    if ζ == 0.0
        χ_csfuncval = 1.0
    else
        χ_csfuncval = (1/ζ)*NaNMath.sqrt(EBfunc(state_variables)/Ec)*(1 - state_variables[21])
    end
    return χ_csfuncval
end


# Lode angle function
function β_Lodefunc(state_variables)
    # We need to protect against the case where q is (very close to) zero, in which case we set the Lode angle to zero
    if q_efunc(state_variables) <= 1E-10
        β_Lodefuncval = 0.0
    # We also protect against the ratio being <-1 or >1
    elseif (-27/2)*det(reshape(s_efunc(state_variables), (3, 3)))/((q_efunc(state_variables)^3)) < -1
        β_Lodefuncval = (1/3)*asin(-1)
    elseif ((-27/2)*det(reshape(s_efunc(state_variables), (3, 3)))/((q_efunc(state_variables)^3))) > 1
        β_Lodefuncval = (1/3)*asin(1)
    else
        # We can then calculate the Lode angle
        β_Lodefuncval = (1/3)*asin((-27/2)*det(reshape(s_efunc(state_variables), (3, 3)))/((q_efunc(state_variables)^3)))
    end
    return β_Lodefuncval
end


# Now we get the stress ratio that depends on the Lode angle
function M_0func(state_variables)
    M_0funcval = 3*sin(varφ)/(sqrt(3)*cos(varφ) - sin(β_Lodefunc(state_variables)*sin(varφ)))
    return M_0funcval
end


# Now the stress ratio that depends on position relative to the critical state
function Mfunc(state_variables)
    Mfuncval = M_0func(state_variables)*(1 + ζ*(χfunc(state_variables) - χ_csfunc(state_variables)))
    return Mfuncval
end


# Yield surface
function yfunc(state_variables)
    yfuncval = Ffunc(state_variables)^2 + (q_efunc(state_variables)/(Mfunc(state_variables)*p_efunc(state_variables) + state_variables[20]*(1 - state_variables[21])*c))^2 - 1
    return yfuncval
end


# Coupling angle
function ωfunc(state_variables)
    ωfuncval = (π/2)*(1 - χfunc(state_variables)*Heaviside(Ffunc(state_variables)))
    return ωfuncval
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


# Deviatoric plastic strain rate flow rule
function dyΦdsfunc(kinetic_variables, state_variables)
    kinetic_variables[63:71] = (2/((Mfunc(state_variables)*p_efunc(state_variables) + state_variables[20]*(1 - state_variables[21])*c)^2))*(h1*s_efunc(state_variables) + h2*s_efunc(state_variables)[transpose_9x1])
end


# Plastic curvature rate flow rule
function dyΦdμfunc(kinetic_variables, state_variables)
    kinetic_variables[72:80] = (2/((l_efunc(state_variables)*(Mfunc(state_variables)*p_efunc(state_variables) + state_variables[20]*(1 - state_variables[21])*c))^2))*(h3*mfunc(state_variables) + h4*mfunc(state_variables)[transpose_9x1])
end


# Plastic solid fraction flow rule
function dyΦdpφfunc(kinetic_variables, state_variables)
    kinetic_variables[81] = Ffunc(state_variables)*(2*state_variables[20]*(1 - state_variables[21])/p_efunc(state_variables))*NaNMath.sqrt(EBfunc(state_variables)/Ec)*(sin(ωfunc(state_variables))^2)
end


# Breakage flow rule
function dyΦdEBfunc(kinetic_variables, state_variables)
    kinetic_variables[82] = Mac(Ffunc(state_variables))*(2*(1 - state_variables[21])/NaNMath.sqrt(EBfunc(state_variables)*Ec))*(cos(ωfunc(state_variables))^2)
end


# Full plastic flow rule
function dyΦdτefunc(kinetic_variables, state_variables)
    # The shear part is identically the same as the deviatoric plastic strain rate flow rule, the volumetric part is the solid fraction flow rule divided by (3*φ) and acting on the 11, 22 and 33 components
    kinetic_variables[83:91] = kinetic_variables[63:71] + (1/(3*state_variables[20]))*kinetic_variables[81]*vectorised_I()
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