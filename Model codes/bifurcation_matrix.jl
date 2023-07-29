# This is a code to create the bifurcation matrix of a Cosserat continuum model in three dimensions.

using SymEngine
#include("dilation_material_parameters.jl")
#include("CBM_original_material_parameters.jl")

# Define the true symbolic variabls for manipulation
x = [symbols("x_$i") for i in 1:3]
n = [symbols("n_$i") for i in 1:3]
t = symbols(:t)
s = symbols(:s)
Λ = symbols(:Λ)
Irot = symbols(:Irot)
ρval = symbols(:ρval)
U = [symbols("U_$i") for i in 1:3]
Ω_c = [symbols("Ω_c_$i") for i in 1:3]
Eepsym = [symbols("Eepsym_$i$j$k$l") for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
Fepsym = [symbols("Fepsym_$i$j$k$l") for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
Kepsym = [symbols("Kepsym_$i$j$k$l") for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
Mepsym = [symbols("Mepsym_$i$j$k$l") for i in 1:3, j in 1:3, k in 1:3, l in 1:3]
# We need to define two fake variables so that later we can eliminate the exponentials
fake_s = symbols(:fake_s)
fake_Λ = symbols(:fake_Λ)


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
function u(x, t)
    u_sol = U*exp(s*t + (2*π*im/Λ)*sum(x.*n) + fake_s + fake_Λ)
    return u_sol
end


function ω_c(x, t)
    ω_c_sol = Ω_c*exp(s*t + (2*π*im/Λ)*sum(x.*n) + fake_s + fake_Λ)
    return ω_c_sol
end


#Here we write some supplementary tensors to declare symbolic variables and to aid in making the operations more readable
mombalance = [symbols("mom_$i") for i in 1:3]
angmombalance = [symbols("angmom_$i") for i in 1:3]
u_first_derivative = [diff(u(x, t)[i], x[j]) for i in 1:3, j in 1:3]
u_second_derivative = [diff(u(x, t)[i], x[j], x[k]) for i in 1:3, j in 1:3, k in 1:3]
raw_ω = [ω_c(x, t)[i] for i in 1:3]
ω_first_derivative = [diff(ω_c(x, t)[i], x[j]) for i in 1:3, j in 1:3]
ω_second_derivative = [diff(ω_c(x, t)[i], x[j], x[k]) for i in 1:3, j in 1:3, k in 1:3]
u_time_derivative = [diff(u(x, t)[i], t, t) for i in 1:3]
ω_time_derivative = [diff(ω_c(x, t)[i], t, t) for i in 1:3]
strain = [symbols("strain_$i$j") for i in 1:3, j in 1:3]
strain_first_derivative = [symbols("strain_fd_$i$j$k") for i in 1:3, j in 1:3, k in 1:3]
Eep_strain_derivative_product = [symbols("Eep_strain_derivative_$i") for i in 1:3]
Fep_curvature_derivative_product = [symbols("Fep_curvature_derivative_$i") for i in 1:3]
Kep_strain_derivative_product = [symbols("Kep_strain_derivative_$i") for i in 1:3]
Mep_curvature_derivative_product = [symbols("Mep_curvature_derivative_$i") for i in 1:3]
Eep_strain_product = [symbols("Eep_strain_$j$k") for j in 1:3, k in 1:3]
Fep_curvature_product = [symbols("Fep_curvature_$j$k") for j in 1:3, k in 1:3]
stress_rotation_product = [symbols("stress_rotated_$i") for i in 1:3]
solved_sans_exps = [symbols("sse_$i") for i in 1:6]


# Now, we start by getting the strain and the strain derivative
for i in 1:3
    for j in 1:3
        strain[i, j] = u_first_derivative[i, j]
        for k in 1:3
            strain[i, j] += LeviCivita(i, j, k)*raw_ω[k]
            strain_first_derivative[i, j, k] = u_second_derivative[i, j, k]
            for l in 1:3
                strain_first_derivative[i, j, k] += LeviCivita(i, j, l)*ω_first_derivative[l, k]
            end
        end
    end
end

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
                Eep_strain_derivative_product[i] += Eepsym[i, j, k, l]*strain_first_derivative[j, k, l]
                Fep_curvature_derivative_product[i] += Fepsym[i, j, k, l]*ω_second_derivative[j, k, l]
                Kep_strain_derivative_product[i] += Kepsym[i, j, k, l]*strain_first_derivative[j, k, l]
                Mep_curvature_derivative_product[i] += Mepsym[i, j, k, l]*ω_second_derivative[j, k, l]
                for m in 1:3
                    Eep_strain_product[j, k] += Eepsym[j, k, l, m]*strain[l, m]
                    Fep_curvature_product[j, k] += Fepsym[j, k, l, m]*ω_first_derivative[l, m]
                end
            end
            stress_rotation_product[i] += LeviCivita(i, j, k)*(Eep_strain_product[j, k] + Fep_curvature_product[j, k])
        end
    end
end 

# Now we get the momentum balance and the angular momentum balance, and concatenate them into one vector
mombalance = Eep_strain_derivative_product + Fep_curvature_derivative_product - ρval*u_time_derivative
angmombalance = Kep_strain_derivative_product + Mep_curvature_derivative_product - stress_rotation_product - Irot*ω_time_derivative
balanced = vcat(mombalance, angmombalance)

# Get rid of the exponentials
for i in 1:6
    solved_sans_exps[i] = subs(balanced[i], fake_s=>-1*s*t, fake_Λ=>(-2*π*im/Λ)*sum(x.*n))
end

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