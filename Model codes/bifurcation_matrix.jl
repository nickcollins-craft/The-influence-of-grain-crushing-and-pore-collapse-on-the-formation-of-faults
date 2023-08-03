# This is a code to create the bifurcation matrix of a Cosserat continuum model in three dimensions.

#using SymEngine
using Symbolics

Base.Complex{T}(r::Number, i::Complex) where {T<:Real} = r + im*i
Base.Complex{T}(r::Complex, i::Number) where {T<:Real} = r + im*i
Base.Complex{T}(r::Complex, i::Complex) where {T<:Real} = r + im*i
TermInterface.metadata(s::ComplexTerm) = s.re.metadata

#include("dilation_material_parameters.jl")
#include("CBM_original_material_parameters.jl")

# Define the true symbolic variabls for manipulation
@variables (x::Real)[1:3], (n::Real)[1:3], t::Real, s::Complex{Real}, Λ::Real, Irot::Real, ρval::Real, (U::Real)[1:3], (Ω_c::Real)[1:3],
 (Eepsym::Real)[1:3, 1:3, 1:3, 1:3], (Fepsym::Real)[1:3, 1:3, 1:3, 1:3], (Kepsym::Real)[1:3, 1:3, 1:3, 1:3], (Mepsym::Real)[1:3, 1:3, 1:3, 1:3]
# We need to define two fake variables so that later we can eliminate the exponentials
@variables fake_s, fake_Λ


# Levi-Civita symbol (for order 3 permutations)
function LeviCivita(i, j, k)::Int
    if (i, j, k) == (1, 2, 3) || (i, j, k) == (2, 3, 1) || (i, j, k) == (3, 1, 2)
        return 1
    elseif (i, j, k) == (3, 2, 1) || (i, j, k) == (1, 3, 2) || (i, j, k) == (2, 1, 3)
        return -1
    else
        return 0
    end
end


# Solution rules with fake variables so we can cancel the exponentials
u_sol = U*exp(s*t + (2*π*im/Λ)*(x[1]*n[1] + x[2]*n[2] + x[3]*n[3]) + fake_s + fake_Λ)
ω_c_sol = Ω_c*exp(s*t + (2*π*im/Λ)*(x[1]*n[1] + x[2]*n[2] + x[3]*n[3]) + fake_s + fake_Λ)

println(typeof(u_sol[1]))
readline()
substitute.(u_sol[1], (Dict(fake_s => 0),))
println("u_sol = ", u_sol)
readline()

# Establish the differential operators with respect to space and time (doing the x individually for hacky reasons)
Dt = Differential(t)
Dx_1 = Differential(x[1])
Dx_2 = Differential(x[2])
Dx_3 = Differential(x[3])

#Here we write some supplementary tensors to declare symbolic variables and to aid in making the operations more readable
@variables mombalance[1:3], angmombalance[1:3]
# Manually specify the derivative tensors
dudx = [Dx_1(u_sol[1]) Dx_2(u_sol[1]) Dx_3(u_sol[1])
        Dx_1(u_sol[2]) Dx_2(u_sol[2]) Dx_3(u_sol[2])
        Dx_1(u_sol[3]) Dx_2(u_sol[3]) Dx_3(u_sol[3])]
ddudxdx = [[Dx_1(dudx[1, 1]) Dx_2(dudx[1, 1]) Dx_3(dudx[1, 1])
            Dx_1(dudx[1, 2]) Dx_2(dudx[1, 2]) Dx_3(dudx[1, 2])
            Dx_1(dudx[1, 3]) Dx_2(dudx[1, 3]) Dx_3(dudx[1, 3])]
           [Dx_1(dudx[2, 1]) Dx_2(dudx[2, 1]) Dx_3(dudx[2, 1])
            Dx_1(dudx[2, 2]) Dx_2(dudx[2, 2]) Dx_3(dudx[2, 2])
            Dx_1(dudx[2, 3]) Dx_2(dudx[2, 3]) Dx_3(dudx[2, 3])]
           [Dx_1(dudx[3, 1]) Dx_2(dudx[3, 1]) Dx_3(dudx[3, 1])
            Dx_1(dudx[3, 2]) Dx_2(dudx[3, 2]) Dx_3(dudx[3, 2])
            Dx_1(dudx[3, 3]) Dx_2(dudx[3, 3]) Dx_3(dudx[3, 3])]]
dωdx = [Dx_1(ω_c_sol[1]) Dx_2(ω_c_sol[1]) Dx_3(ω_c_sol[1])
        Dx_1(ω_c_sol[2]) Dx_2(ω_c_sol[2]) Dx_3(ω_c_sol[2])
        Dx_1(ω_c_sol[3]) Dx_2(ω_c_sol[3]) Dx_3(ω_c_sol[3])]
ddωdxdx = [[Dx_1(dωdx[1, 1]) Dx_2(dωdx[1, 1]) Dx_3(dωdx[1, 1])
            Dx_1(dωdx[1, 2]) Dx_2(dωdx[1, 2]) Dx_3(dωdx[1, 2])
            Dx_1(dωdx[1, 3]) Dx_2(dωdx[1, 3]) Dx_3(dωdx[1, 3])]
           [Dx_1(dωdx[2, 1]) Dx_2(dωdx[2, 1]) Dx_3(dωdx[2, 1])
            Dx_1(dωdx[2, 2]) Dx_2(dωdx[2, 2]) Dx_3(dωdx[2, 2])
            Dx_1(dωdx[2, 3]) Dx_2(dωdx[2, 3]) Dx_3(dωdx[2, 3])]
           [Dx_1(dωdx[3, 1]) Dx_2(dωdx[3, 1]) Dx_3(dωdx[3, 1])
            Dx_1(dωdx[3, 2]) Dx_2(dωdx[3, 2]) Dx_3(dωdx[3, 2])
            Dx_1(dωdx[3, 3]) Dx_2(dωdx[3, 3]) Dx_3(dωdx[3, 3])]]
# Reshape the second derivative tensors to make them have the right dimensions
ddudxdx = reshape(ddudxdx, 3, 3, 3)
ddωdxdx = reshape(ddωdxdx, 3, 3, 3)
# Get the time derivatives
ddudtdt = [Dt(Dt(u_sol[1])) Dt(Dt(u_sol[2])) Dt(Dt(u_sol[3]))]#Dt(Dt(u_sol))
ddωdtdt = [Dt(Dt(ω_c_sol[1])) Dt(Dt(ω_c_sol[2])) Dt(Dt(ω_c_sol[3]))]#Dt(Dt(ω_c_sol))

# Now, we start by getting the strain and the strain derivative
γ = dudx
dγdx = ddudxdx
Eep_strain_derivative_product = [s s s]
for i in 1:3
    for j in 1:3
        for k in 1:3
            γ[i, j] = γ[i, j] .+ LeviCivita(i, j, k).*ω_c_sol[k]
            for l in 1:3
                dγdx[i, j, k] = dγdx[i, j, k] .+ LeviCivita(i, j, l).*dωdx[l, k]
            end
        end
    end
end

#= First, we have to do some hacky stuff to get the symbolic variables to work (otherwise it won't access and write the index of the array), 
using the complex variable s to make the following complex matrices =#
Eep_strain_derivative_product = [s s s]
Fep_curvature_derivative_product = [s s s]
Kep_strain_derivative_product = [s s s]
Mep_curvature_derivative_product = [s s s]
Eep_strain_product = [s s s
                      s s s
                      s s s]
Fep_curvature_product = [s s s
                         s s s
                         s s s]
stress_rotation_product = [s s s]
solved_sans_exps = [s s s s s s]
#= Now we loop through and get the product of the elasto-plastic stiffness tensor and the derivative of the strain and curvature
(which is just ω_second_derivative), and the product of the elasto-plastic stiffness tensor with the strain and curvature, which
lets us get the stress that is multiplied by the Levi-Civita symbol. =#
for i in 1:3
    # We get rid of the dummy values we inserted that allowed us to declare these as symbolic variables
    Eep_strain_derivative_product[i] = Eep_strain_derivative_product[i] - Eep_strain_derivative_product[i]
    Fep_curvature_derivative_product[i] = Fep_curvature_derivative_product[i] - Fep_curvature_derivative_product[i]
    Kep_strain_derivative_product[i] = Kep_strain_derivative_product[i] - Kep_strain_derivative_product[i]
    Mep_curvature_derivative_product[i] = Mep_curvature_derivative_product[i] - Mep_curvature_derivative_product[i]
    stress_rotation_product[i] = stress_rotation_product[i] - stress_rotation_product[i]
    for j in 1:3
        for k in 1:3
            Eep_strain_product[j, k] = Eep_strain_product[j, k] - Eep_strain_product[j, k]
            Fep_curvature_product[j, k] = Fep_curvature_product[j, k] - Fep_curvature_product[j, k]
            for l in 1:3
                Eep_strain_derivative_product[i] = Eep_strain_derivative_product[i] .+ Eepsym[i, j, k, l].*dγdx[j, k, l]
                Fep_curvature_derivative_product[i] = Fep_curvature_derivative_product[i] .+ Fepsym[i, j, k, l].*ddωdxdx[j, k, l]
                Kep_strain_derivative_product[i] = Kep_strain_derivative_product[i] .+ Kepsym[i, j, k, l].*dγdx[j, k, l]
                Mep_curvature_derivative_product[i] = Mep_curvature_derivative_product[i] .+ Mepsym[i, j, k, l].*ddωdxdx[j, k, l]
                for m in 1:3
                    Eep_strain_product[j, k] = Eep_strain_product[j, k] .+ Eepsym[j, k, l, m].*γ[l, m]
                    Fep_curvature_product[j, k] = Fep_curvature_product[j, k] .+ Fepsym[j, k, l, m].*dωdx[l, m]
                end
            end
            stress_rotation_product[i] = stress_rotation_product[i] .+ LeviCivita(i, j, k).*(Eep_strain_product[j, k] .+ Fep_curvature_product[j, k])
        end
    end
end 


# Now we get the momentum balance and the angular momentum balance, and concatenate them into one vector
mombalance = Eep_strain_derivative_product .+ Fep_curvature_derivative_product .- ρval.*ddudtdt
angmombalance = Kep_strain_derivative_product .+ Mep_curvature_derivative_product .- stress_rotation_product - Irot.*ddωdtdt
balanced = vcat(mombalance, angmombalance)
#println("balanced = ", balanced)
#readline()

wooby = substitute(u_sol[1], fake_s => -1*s*t)
# Get rid of the exponentials
#for i in 1:6
#    solved_sans_exps[i] = substitute(balanced[i], (Dict(fake_s=>-1*s*t, fake_Λ=>(-2*π*im/Λ)*(x[1]*n[1] + x[2]*n[2] + x[3]*n[3]))))
#end

println("wooby = ", wooby)
readline()

# Finally, we get the coefficient matrix
coefficient_matrix = [symbols("res$i$j") for i in 1:6, j in 1:6]
sq = symbols(:sq)
in_terms_of = vcat(U, Ω_c)
for i in 1:6
    for j in 1:6
        # Get the terms that give the U_jth item in the ith momentum equation and reduce the power of s
        coefficient_matrix[i, j] = subs(solved_sans_exps[i], in_terms_of[j]=>1, s^2=>sq)
        # Loop through and set all the other terms to zero so that we retrieve the coefficient of the term we want
        for k in 1:6
            if j != k
                # Set to zero all the other ones
                coefficient_matrix[i, j] = subs(coefficient_matrix[i, j], in_terms_of[k]=>0)
            end
        end
    end
end