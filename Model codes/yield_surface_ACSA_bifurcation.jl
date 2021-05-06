#= This is a code to conduct the bifurcation analysis with all n fixed, one to 1
and two to 0 =#

using SymEngine
using LinearAlgebra
using PolynomialRoots
using Optim
using TensorOperations
using FileIO
using Roots
include("dilation_material_parameters.jl")
include("bifurcation_matrix_cylindrical.jl")
include("dilation_model_functions.jl")

#= We start by simplifying and numericising the bifurcation matrix, and applying
the rules constraining the normal vector=#
b_m_s = coefficient_matrix #[symbols("b_ms_s$i$j") for i in 1:2*ndim, j in 1:2*ndim]
# ACSA shear band only has a radial normal, the other terms are dead
n_rules = [1, 0, 0]
for bm_index1 in 1:(2*ndim)
    for bm_index2 in 1:(2*ndim)
        # Normal rules
        b_m_s[bm_index1, bm_index2] = subs(b_m_s[bm_index1, bm_index2], n_r=>1.0, n_θ=>0.0, n_z=>0.0)
        # Radius (if it's present)
        b_m_s[bm_index1, bm_index2] = subs(b_m_s[bm_index1, bm_index2], r=>100.0)
    end
end


# Define a general Levi-Civita function
function generalised_LC(index_vector)::Int64
    value = 1
    for index1 in 1:(length(index_vector)-1)
        for index2 in (index1+1):length(index_vector)
            value = value*sign(index_vector[index2] - index_vector[index1])
        end
    end
    return value
end


# Create a function that specifies the strains we want
function γ_func(γ11::Float64, γ21::Float64)::Array{Float64, 2}
    γ_e_return = [γ11 γ21 0; 0 γ11 0; 0 0 γ11]
    return γ_e_return
end


#= Create a function that specifies the yield surface purely as a function of γ21,
where γ11, B and φ are given =#
function y_γ21(B::Float64, φ::Float64, γ11::Float64, γ21::Float64)::Float64
    y_return = ymix(B, φ, γ_func(γ11, γ21), [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
    return y_return
end


#= Loop through different values of B, φ, γ11 to get the shear strains on the yield
 surface =#
B_vec = [0.0]
φ_vec = [α_u]
function yield_values(B_vec::Array{Float64, 1}, φ_vec::Array{Float64, 1})::Array{Float64, 4}
    yield_surface_results = zeros(Float64, (size(B_vec)[1], size(φ_vec)[1], yield_surface_points, 2))
    for B_index in 1:size(B_vec)[1]
        B = B_vec[B_index]
        for φ_index in 1:size(φ_vec)[1]
            φ = φ_vec[φ_index]
            γ11_vec = range(1/((1 - θ_γ*B)*3*K), stop = p_crit(B, φ)/((1 - θ_γ*B)*3*K), length = yield_surface_points)
            for γ11_index in 1:size(γ11_vec)[1]
                γ11 = γ11_vec[γ11_index]
                #= Find the value of γ21 that sets y to zero, using an anonymous
                function to get from a 4-argument function to a single argument =#
                γ21_answer = find_zero(γ21func -> y_γ21(B, φ, γ11, γ21func), γ11)
                yield_surface_results[B_index, φ_index, γ11_index, 1] = γ11
                yield_surface_results[B_index, φ_index, γ11_index, 2] = γ21_answer
            end
        end
    end
    return yield_surface_results
end


#= Get the characteristic polynomial as a function of the  wavelength and value
of sq =#
num_mat = [symbols("nm_$t") for t in 1:n_timesteps+1]
fully_subbed = [symbols("fs$i$j") for i in 1:2*ndim, j in 1:2*ndim]
L_mat = [symbols("lm$i$j") for i in 1:2*ndim, j in 1:2*ndim]
U_mat = [symbols("um$i$j") for i in 1:2*ndim, j in 1:2*ndim]
order_6_LC = [generalised_LC([i,j,k,l,m,o]) for i in 1:2*ndim, j in 1:2*ndim, k in 1:2*ndim, l in 1:2*ndim, m in 1:2*ndim, o in 1:2*ndim]
row_1 = [symbols("rw_$i") for i in 1:2*ndim]
row_2 = [symbols("rw_$i") for i in 1:2*ndim]
row_3 = [symbols("rw_$i") for i in 1:2*ndim]
row_4 = [symbols("rw_$i") for i in 1:2*ndim]
row_5 = [symbols("rw_$i") for i in 1:2*ndim]
row_6 = [symbols("rw_$i") for i in 1:2*ndim]
r1_product = [symbols("r1") for j in 1:2*ndim, k in 1:2*ndim, l in 1:2*ndim, m in 1:2*ndim, o in 1:2*ndim]
r2_product = [symbols("r2") for k in 1:2*ndim, l in 1:2*ndim, m in 1:2*ndim, o in 1:2*ndim]
r3_product = [symbols("r3") for l in 1:2*ndim, m in 1:2*ndim, o in 1:2*ndim]
r4_product = [symbols("r4") for m in 1:2*ndim, o in 1:2*ndim]
r5_product = [symbols("r5") for o in 1:2*ndim]
polycoeff = [symbols("pc$i") for i in 1:2*ndim+1]
function polyΛsq(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})
    # Grab the stiffnesses once, should be more efficient
    Eep_res = Eep(B, φ, γ_e, κ_e)
    Fep_res = Fep(B, φ, γ_e, κ_e)
    Kep_res = Kep(B, φ, γ_e, κ_e)
    Mep_res = Mep(B, φ, γ_e, κ_e)
    # And the rotational moment of inertia
    Ires = I_rotational(B, φ)

    # Now sub in the numerical values
    fully_subbed = b_m_s
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    for bm_index1 in 1:2*ndim
                        for bm_index2 in 1:2ndim
                            # Stiffness tensors
                            fully_subbed[bm_index1, bm_index2] = subs(fully_subbed[bm_index1, bm_index2], Eepsym[i, j, k, l]=>Eep_res[i, j, k, l], Fepsym[i, j, k, l]=>Fep_res[i, j, k, l], Kepsym[i, j, k, l]=>Kep_res[i, j, k, l], Mepsym[i, j, k, l]=>Mep_res[i, j, k, l])
                            # Rotational moment of inertia
                            fully_subbed[bm_index1, bm_index2] = subs(fully_subbed[bm_index1, bm_index2], Irot=>Ires)
                        end
                    end
                end
            end
        end
    end

    #= We use the Levi-Civita tensor formulation of the Leibniz formula to get the
    determinant, but we help it out first by creating some auxiliaries =#
    row_1 = fully_subbed[1, :]
    row_2 = fully_subbed[2, :]
    row_3 = fully_subbed[3, :]
    row_4 = fully_subbed[4, :]
    row_5 = fully_subbed[5, :]
    row_6 = fully_subbed[6, :]
    @tensor begin
        r1_product[j, k, l, m, o] = order_6_LC[i, j , k, l, m, o]*row_1[i]
        r2_product[k, l, m, o] = r1_product[j, k, l, m, o]*row_2[j]
        r3_product[l, m, o] = r2_product[k, l, m, o]*row_3[k]
        r4_product[m, o] = r3_product[l, m, o]*row_4[l]
        r5_product[o] = r4_product[m, o]*row_5[m]
    end
    #= Wrap it up with a loop because TensorOperations doesn't want to give me a
    scalar =#
    n_m_t = symbols(:n_m_t)
    for o = 1:2*ndim
        if o == 1
            n_m_t = r5_product[o]*row_6[o]
        else
            n_m_t = n_m_t + r5_product[o]*row_6[o]
        end
    end
    # Expand it so it's in the form of a + b*s + c*s^2 ...
    expanded_n_m_t = expand(n_m_t)
    return expanded_n_m_t
end


# Now write the function that returns the roots of the polynomial
function srootfunc(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, Λres::Float64)
    # Get the rough polynomial
    rough_poly = polyΛsq(B, φ, γ_e, κ_e)
    # Get the polynomial in clean powers of sq
    subbed_poly = expand(subs(rough_poly, Λ=>Λres))
    # Get the polynomial coefficients, using an extremelly inelegant method
    for i in 1:(2*ndim+1)
        if i == 1
            # Get the s^0 entry
            polycoeff[i] = subs(subbed_poly, sq=>0)
        else
            # Start with all the powers of s
            polycoeff[i] = subbed_poly
            for j in 1:i
                #= Get rid of the entries for the powers lower than what we are
                concerned with =#
                polycoeff[i] = expand(polycoeff[i] - polycoeff[j]*sq^(j-1))
            end
            # Divide out the power that we are concerned with
            polycoeff[i] = expand(polycoeff[i]/(sq^(i-1)))
            # Substitute in sq = 0 to kill the higher powers
            polycoeff[i] = subs(polycoeff[i], sq=>0)
        end
    end
    #= Change the type of the polynomial coefficient from Basic to Complex so it
    can play nicely with the optimisations which require proper numeric types =#
    polycoeffN = lambdify(polycoeff)
    root_vec = roots(polycoeffN)
    return root_vec
end


# Get the largest real part of the roots
function srootmax(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, Λres::Float64)
    #= Optim.jl only has minimisation methods, so we need to multiply the maximum
    value by -1 so that we find the minimum of -s, which I think is the same as
    maximising s =#
    max_root = -1.0*maximum(real(srootfunc(B, φ, γ_e, κ_e, Λres)))
    return max_root
end


#= Now find the value of Λ that maximises sq (we need to phrase as a
minimisation problem because this is all that's in Optim) =#
function smaxfunc(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2}, Λres::Float64)
    results = optimize(Λres -> srootmax(B, φ, γ_e, κ_e, Λres), dmin, Λmax, Brent(); iterations=optimisation_iterations, abs_tol=optimisation_x_tol)
    minimiser = Optim.minimizer(results)
    return minimiser
end


# Now see whether s is positive at a large value of Λ
function s_large_Λ(B::Float64, φ::Float64, γ_e::Array{Float64, 2}, κ_e::Array{Float64, 2})
    if srootmax(B, φ, γ_e, κ_e, Λmax_limit) > 0.0
        return true
    else
        return false
    end
end


# Now run through each value on the yield surface and check it
function localisation_run(B_vec, φ_vec)
    yield_surface = yield_values(B_vec, φ_vec)
    localisation_truth_yield_vec = falses(size(B_vec)[1], size(φ_vec)[1], yield_surface_points)
    for B_index in 1:size(B_vec)[1]
        B = B_vec[B_index]
        for φ_index in 1:size(φ_vec)[1]
            φ = φ_vec[φ_index]
            for point_val in 1:yield_surface_points
                γ_e = γ_func(yield_surface[B_index, φ_index, point_val, 1], yield_surface[B_index, φ_index, point_val, 2])
                κ_e = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
                localisation_truth_yield_vec[B_index, φ_index, point_val] = s_large_Λ(B, φ, γ_e, κ_e)
            end
        end
    end
    return localisation_truth_yield_vec
end

loc_vals = localisation_run(B_vec, φ_vec)
#=
# Now get the values at each step
function maximisation_run(Λmax)
    Λmax_vec = zeros(Float64, (n_timesteps+1))
    for t in 1:n_timesteps+1
        if t == 1
            Λmax_vec[t] = smaxfunc(t, Λmax)
        else
            # Give it some help to stop it getting stuck at the boundary
            if Λmax_vec[t-1] < Λmax/2
                new_Λmax = min(Λmax/2, 5*Λmax_vec[t-1])
            else
                new_Λmax = Λmax
            end
            Λmax_vec[t] = smaxfunc(t, new_Λmax)
        end
    end
    return Λmax_vec
end

Λvec = maximisation_run(Λmax_limit)

# Calculate whether we actually have a localisation
function localisation_truth(Λvec)
    truth_result = falses(n_timesteps+1)
    for t in 1:n_timesteps+1
        # Invert the sense because of how our optimisation works
        if srootmax(t, Λvec[t]) < 0.0
            truth_result[t] = true
        end
    end
    return truth_result
end

localisation_truth_vec = localisation_truth(Λvec)

# Save it
save_filenameΛ = save_folder * "ACSA_Λ_results.jld2"
save(save_filenameΛ, Dict("nΛres"=>Λvec, "loc_truth_res"=>localisation_truth))
=#
