# This is a code to create the bifurcation matrix of a Cosserat continuum model in three dimensions.

using SymPy

# Define the true symbolic variabls for manipulation
@vars x1 x2 x3 n1 n2 n3 t s Λ Irot ρval U1 U2 U3 Ω_c1 Ω_c2 Ω_c3
# Specify the incremental stiffness tensors symbolically
Eepsym, Fepsym, Kepsym, Mepsym = zeros(Sym, (3, 3, 3, 3)), zeros(Sym, (3, 3, 3, 3)), zeros(Sym, (3, 3, 3, 3)), zeros(Sym, (3, 3, 3, 3))
# Now fill in the values of the tensors
for l in 1:3
    for k in 1:3
        for j in 1:3
            for i in 1:3
                Eepsym[i, j, k, l] = Sym("Eepsym_$(i)$(j)$(k)$(l)")
                Fepsym[i, j, k, l] = Sym("Fepsym_$(i)$(j)$(k)$(l)")
                Kepsym[i, j, k, l] = Sym("Kepsym_$(i)$(j)$(k)$(l)")
                Mepsym[i, j, k, l] = Sym("Mepsym_$(i)$(j)$(k)$(l)")
            end
        end
    end
end

# Construct x, n, U and Ω_c vectors
x = [x1, x2, x3]
n = [n1, n2, n3]
U = [U1, U2, U3]
Ω_c = [Ω_c1, Ω_c2, Ω_c3]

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
u_sol = U.*exp(s*t + (2*PI*im/Λ)*sum(x.*n))
ω_c_sol = Ω_c.*exp(s*t + (2*PI*im/Λ)*sum(x.*n))

# Manually specify the spatial derivative tensors
dudx = [diff(u_sol[1], x[1]) diff(u_sol[1], x[2]) diff(u_sol[1], x[3]);
        diff(u_sol[2], x[1]) diff(u_sol[2], x[2]) diff(u_sol[2], x[3]);
        diff(u_sol[3], x[1]) diff(u_sol[3], x[2]) diff(u_sol[3], x[3])]
ddudxdx = cat([diff(u_sol[1], x[1], x[1]) diff(u_sol[1], x[1], x[2]) diff(u_sol[1], x[1], x[3]);
            diff(u_sol[1], x[2], x[1]) diff(u_sol[1], x[2], x[2]) diff(u_sol[1], x[2], x[3]);
            diff(u_sol[1], x[3], x[1]) diff(u_sol[1], x[3], x[2]) diff(u_sol[1], x[3], x[3])], 
           [diff(u_sol[2], x[1], x[1]) diff(u_sol[2], x[1], x[2]) diff(u_sol[2], x[1], x[3]);
            diff(u_sol[2], x[2], x[1]) diff(u_sol[2], x[2], x[2]) diff(u_sol[2], x[2], x[3]);
            diff(u_sol[2], x[3], x[1]) diff(u_sol[2], x[3], x[2]) diff(u_sol[2], x[3], x[3])],
           [diff(u_sol[3], x[1], x[1]) diff(u_sol[3], x[1], x[2]) diff(u_sol[3], x[1], x[3]);
            diff(u_sol[3], x[2], x[1]) diff(u_sol[3], x[2], x[2]) diff(u_sol[3], x[2], x[3]);
            diff(u_sol[3], x[3], x[1]) diff(u_sol[3], x[3], x[2]) diff(u_sol[3], x[3], x[3])], dims=3)
dωdx = [diff(ω_c_sol[1], x[1]) diff(ω_c_sol[1], x[2]) diff(ω_c_sol[1], x[3]);
        diff(ω_c_sol[2], x[1]) diff(ω_c_sol[2], x[2]) diff(ω_c_sol[2], x[3]);
        diff(ω_c_sol[3], x[1]) diff(ω_c_sol[3], x[2]) diff(ω_c_sol[3], x[3])]
ddωdxdx = cat([diff(ω_c_sol[1], x[1], x[1]) diff(ω_c_sol[1], x[1], x[2]) diff(ω_c_sol[1], x[1], x[3]);
               diff(ω_c_sol[1], x[2], x[1]) diff(ω_c_sol[1], x[2], x[2]) diff(ω_c_sol[1], x[2], x[3]);
               diff(ω_c_sol[1], x[3], x[1]) diff(ω_c_sol[1], x[3], x[2]) diff(ω_c_sol[1], x[3], x[3])], 
              [diff(ω_c_sol[2], x[1], x[1]) diff(ω_c_sol[2], x[1], x[2]) diff(ω_c_sol[2], x[1], x[3]);
               diff(ω_c_sol[2], x[2], x[1]) diff(ω_c_sol[2], x[2], x[2]) diff(ω_c_sol[2], x[2], x[3]);
               diff(ω_c_sol[2], x[3], x[1]) diff(ω_c_sol[2], x[3], x[2]) diff(ω_c_sol[2], x[3], x[3])],
              [diff(ω_c_sol[3], x[1], x[1]) diff(ω_c_sol[3], x[1], x[2]) diff(ω_c_sol[3], x[1], x[3]);
               diff(ω_c_sol[3], x[2], x[1]) diff(ω_c_sol[3], x[2], x[2]) diff(ω_c_sol[3], x[2], x[3]);
               diff(ω_c_sol[3], x[3], x[1]) diff(ω_c_sol[3], x[3], x[2]) diff(ω_c_sol[3], x[3], x[3])], dims=3)
# Get the time derivatives
ddudtdt = [diff(u_sol[1], t, t) diff(u_sol[2], t, t) diff(u_sol[3], t, t)]
ddωdtdt = [diff(ω_c_sol[1], t, t) diff(ω_c_sol[2], t, t) diff(ω_c_sol[3], t, t)]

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

# We declare some symbolic variables that will be used to store the products of the elasto-plastic stiffness tensor with the strain
Eep_strain_derivative_product, Fep_curvature_derivative_product, Kep_strain_derivative_product, Mep_curvature_derivative_product, stress_rotation_product = zeros(Sym, (3)), zeros(Sym, (3)), zeros(Sym, (3)), zeros(Sym, (3)), zeros(Sym, (3))
Eep_strain_product, Fep_curvature_product = zeros(Sym, (3, 3)), zeros(Sym, (3, 3))
solved_sans_exps = zeros(Sym, (6))
#= Now we loop through and get the product of the elasto-plastic stiffness tensor and the derivative of the strain and curvature
(which is just ω_second_derivative), and the product of the elasto-plastic stiffness tensor with the strain and curvature, which
lets us get the stress that is multiplied by the Levi-Civita symbol. =#
for i in 1:3
    for j in 1:3
        for k in 1:3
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


# Now we get the momentum balance and the angular momentum balance, and concatenate them into one vector (the [:] are for shape reasons)
mombalance = Eep_strain_derivative_product .+ Fep_curvature_derivative_product .- ρval.*ddudtdt[:]
angmombalance = Kep_strain_derivative_product .+ Mep_curvature_derivative_product .- stress_rotation_product - Irot.*ddωdtdt[:]
balanced = vcat(mombalance, angmombalance)

# Get rid of the exponentials
for i in 1:6
    solved_sans_exps[i] = simplify(balanced[i]/exp(s*t + (2*PI*im/Λ)*sum(x.*n)))
end

# Finally, we get the coefficient matrix, which is the matrix of coefficients of the terms in the momentum balance equations
coefficient_matrix = zeros(Sym, (6, 6))
in_terms_of = vcat(U, Ω_c)
# Declare two bar variables that will reduce the order of s and Λ
@vars s_bar Λ_bar
for i in 1:6
    for j in 1:6
        # Get the terms that give the U_jth item in the ith momentum equation and reduce the power of s
        coefficient_matrix[i, j] = subs(solved_sans_exps[i], s^2=>s_bar)
        # Loop through and set all the other terms to zero so that we retrieve the coefficient of the term we want
        for k in 1:6
            if j != k
                # Set to zero all the other ones
                coefficient_matrix[i, j] = subs(coefficient_matrix[i, j], in_terms_of[k]=>0)
            end
        end
        coefficient_matrix[i, j] = subs(coefficient_matrix[i, j], in_terms_of[j]=>1)
    end
end