#= This is a code to conduct the bifurcation analysis with one free n, and one n
set to zero=#

using SymEngine
using LinearAlgebra
using PolynomialRoots
using Optim
using TensorOperations
using FileIO
include("dilation_material_parameters.jl")
include("bifurcation_matrix.jl")
include("element_integration.jl")

#= We start by simplifying and numericising the bifurcation matrix, and applying
the rules constraining the normal vector=#
b_m_s = [symbols("b_ms_s$i$j$t") for i in 1:2*ndim, j in 1:2*ndim, t in 1:n_timesteps+1]
n_rules = [n[1], sqrt(1-n[1]^2), 0]
for t in 1:n_timesteps+1
    b_m_s[:, :, t] = coefficient_matrix
    for i in 1:ndim
        for j in 1:ndim
            for k in 1:ndim
                for l in 1:ndim
                    for bm_index1 in 1:2*ndim
                        for bm_index2 in 1:2ndim
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], n[i]=>n_rules[i])
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], Eepsym[i, j, k, l]=>Eep_res[i, j, k, l, t], Fepsym[i, j, k, l]=>Fep_res[i, j, k, l, t], Kepsym[i, j, k, l]=>Kep_res[i, j, k, l, t], Mepsym[i, j, k, l]=>Mep_res[i, j, k, l, t])
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], Irot=>Ires[t])
                        end
                    end
                end
            end
        end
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


#= Get the characteristic polynomial as a function of the time, orientation,
wavelength and value of sq =#
num_mat = [symbols("nm_$t") for t in 1:n_timesteps+1]
fully_subbed = [symbols("fs$i$j") for i in 1:2*ndim, j in 1:2*ndim]
L_mat = [symbols("lm$i$j") for i in 1:2*ndim, j in 1:2*ndim]
U_mat = [symbols("um$i$j") for i in 1:2*ndim, j in 1:2*ndim]
order_6_LC = [generalised_LC([i,j,k,l,m,o]) for i in 1:2*ndim, j in 1:2*ndim, k in 1:2*ndim, l in 1:2*ndim, m in 1:2*ndim, o in 1:2*ndim]
#n_m_t = symbols(:n_m_t)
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
function polynΛsq(t)
    fully_subbed = b_m_s[:, :, t]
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

# Run a loop to get all the values of n_m_t
n_m_t = [symbols("nm_$t") for t in 1:n_timesteps+1]
for t in 1:n_timesteps+1
    n_m_t[t] = polynΛsq(t)
end

# Now write the function that returns the roots of the polynomial
function srootfunc(t, n1res, Λres)
    # Get the polynomial in clean powers of sq
    subbed_poly = expand(subs(n_m_t[t], n[1]=>n1res, Λ=>Λres))
    # Get the polynomial coefficients, using an extremelly inelegant method
    for i in 1:2*ndim+1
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
function srootmax(t, res_vec)
    n1res = res_vec[1]
    Λres = res_vec[2]
    #= Optim.jl only has minimisation methods, so we need to multiply the maximum
    value by -1 so that we find the minimum of -s, which I think is the same as
    maximising s =#
    max_root = -1.0*maximum(real(srootfunc(t, n1res, Λres)))
    return max_root
end


#= Now find the values of Λ and n1 that maximise sq (we need to phrase as a
minimisation problem because this is all that's in Optim) =#
function smaxfunc(t, Λmax, n1guess, Λguess)
    lower = [0.0, dmin]
    upper = [1.0, Λmax]
    initial_x = [n1guess, Λguess]
    inner_optimizer = NelderMead()
    results = optimize(res_vec -> srootmax(t, res_vec), lower, upper, initial_x, Fminbox(inner_optimizer), Optim.Options(x_tol=optimisation_x_tol, iterations=optimisation_iterations))
    minimiser = Optim.minimizer(results)
    return minimiser
end


# Now get the values at each step
function maximisation_run(Λmax)
    Λmax_vec = zeros(Float64, (2, n_timesteps+1))
    for t in 1:n_timesteps+1
        if t == 1
            Λmax_vec[:, t] = smaxfunc(t, Λmax, 0.999, Λmax-0.001)
        else
            # Give it a bit of help to stop it getting stuck at the boundary
            if Λmax_vec[2, t-1] >= 0.9*Λmax
                previous_n = 0.75
                previous_Λ = 20.0
            else
                previous_n = Λmax_vec[1, t-1]
                previous_Λ = Λmax_vec[2, t-1]
            end
            Λmax_vec[:, t] = smaxfunc(t, Λmax, previous_n, previous_Λ)
        end
    end
    return Λmax_vec
end

# Run it
nΛvec = maximisation_run(Λmax_limit)

#= Go back and work out if s is positive for the values we arrive at (i.e whether
the localisation is active yet) =#
function localisation_truth(res_vec)
    truth_result = falses(n_timesteps+1)
    for t in 1:n_timesteps+1
        # Invert the sense because of how our optimisation works
        if srootmax(t, res_vec[:, t]) < 0.0
            truth_result[t] = true
        end
    end
    return truth_result
end

localisation_truth_vec = localisation_truth(nΛvec)


function imaginary_part(nΛvec)
    imaginary = zeros(Complex, (n_timesteps+1))
    for t in 1:n_timesteps+1
        # Load up all the roots once for efficiency
        root_vector = srootfunc(t, nΛvec[1, t], nΛvec[2, t])
        # Find the entry with the biggest real part
        max_index = findmax(real(root_vector))[2]
        # Get the complex part of that root
        imaginary[t] = imag(root_vector[max_index])
    end
    return imaginary
end

imaginary_vec = imaginary_part(nΛvec)

# Save it
save(optimisation_save_filename, Dict("nΛres"=>nΛvec, "loc_truth_res"=>localisation_truth_vec, "im_part_res"=>imaginary_vec))
