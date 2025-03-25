#= This is a code to conduct the bifurcation analysis of the yield surface of a small-strain Cosserat material with n1 varying, n2 set to sqrt(1 - n1^2) and n3 to 0. This represents localisation into a band at an angle, considering the positive n2 case. =#

# Import the necessary packages
using SymEngine
using PolynomialRoots
using NLopt
using FileIO
using Einsum
using LinearAlgebra
using ProgressBars


# Import the material parameters and the bifurcation matrix
include("nonlinear_material_parameters.jl")
include("nonlinear_lsa_functions.jl")
#include("original_CBM_material_parameters.jl")
#include("original_CBM_model_LSA_functions.jl")
include("bifurcation_matrix.jl")

# Set where the data will be saved
save_directory = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/yield_surface/new_model_matching/"

# Import the results of the original integration
load_results = load(save_directory * "yield_surface_points.jld2")
yield_surface_points = load_results["yield_surface_points"]

# Calculate the size of the parameter variation in obtaining the yield surface points
parameter_variation_size = size(yield_surface_points)[1]*size(yield_surface_points)[2]*size(yield_surface_points)[3]
point_size = size(yield_surface_points)[4]

# We start by simplifying and the bifurcation matrix, by applying the rules constraining the normal vector
b_m_s = [symbols("b_ms_s$i$j$t") for i in 1:6, j in 1:6]
n_rules = [n[1], sqrt(1 - n[1]^2), 0]
coefficient_matrix_with_n_rules = coefficient_matrix
for i in 1:6
    for j in 1:6
        coefficient_matrix_with_n_rules[i, j] = subs(coefficient_matrix[i, j], n[2]=>n_rules[2], n[3]=>n_rules[3])
    end
end


function generalised_LC(index_vector)::Int64
    value = 1
    for index1 in 1:(length(index_vector) - 1)
        for index2 in (index1 + 1):length(index_vector)
            value = value*sign(index_vector[index2] - index_vector[index1])
        end
    end
    return value
end


num_mat = [symbols("nm_$t") for t in 1:n_timesteps + 1]
fully_subbed = [symbols("fs$i$j") for i in 1:6, j in 1:6]
L_mat = [symbols("lm$i$j") for i in 1:6, j in 1:6]
U_mat = [symbols("um$i$j") for i in 1:6, j in 1:6]
order_6_LC = [generalised_LC([i, j, k, l, m, o]) for i in 1:6, j in 1:6, k in 1:6, l in 1:6, m in 1:6, o in 1:6]
row_1 = [symbols("rw_$i") for i in 1:6]
row_2 = [symbols("rw_$i") for i in 1:6]
row_3 = [symbols("rw_$i") for i in 1:6]
row_4 = [symbols("rw_$i") for i in 1:6]
row_5 = [symbols("rw_$i") for i in 1:6]
row_6 = [symbols("rw_$i") for i in 1:6]
polycoeff = [symbols("pc$i") for i in 1:7]


# Define a general Levi-Civita function


# Get the characteristic polynomial as a function of the time, orientation, wavelength and value of s_bar
function polyΛs_bar()
    fully_subbed = b_m_s[:, :]
    # We use the Levi-Civita tensor formulation of the Leibniz formula to get the determinant, but we help it out first by creating some auxiliaries
    row_1 = fully_subbed[1, :]
    row_2 = fully_subbed[2, :]
    row_3 = fully_subbed[3, :]
    row_4 = fully_subbed[4, :]
    row_5 = fully_subbed[5, :]
    row_6 = fully_subbed[6, :]
    @einsum r1_product[j, k, l, m, o] := order_6_LC[i, j , k, l, m, o]*row_1[i]
    @einsum r2_product[k, l, m, o] := r1_product[j, k, l, m, o]*row_2[j]
    @einsum r3_product[l, m, o] := r2_product[k, l, m, o]*row_3[k]
    @einsum r4_product[m, o] := r3_product[l, m, o]*row_4[l]
    @einsum r5_product[o] := r4_product[m, o]*row_5[m]
    @einsum n_m_t := r5_product[o]*row_6[o]
    # Expand it so it's in the form of a + b*s + c*s² +...
    expanded_n_m_t = expand(n_m_t)
    return expanded_n_m_t
end


# Now write the function that returns the roots of the polynomial
function srootfunc(expanded_n_m_t, Λres, n1res)
    # Get the polynomial in clean powers of s_bar
    subbed_poly = expand(subs(expanded_n_m_t, Λ=>Λres, n[1]=>n1res))
    # Get the polynomial coefficients, using an extremelly inelegant method
    for i in 1:7
        if i == 1
            # Get the s^0 entry
            polycoeff[i] = subs(subbed_poly, s_bar=>0)
        else
            # Start with all the powers of s
            polycoeff[i] = subbed_poly
            for j in 1:i
                # Get rid of the entries for the powers lower than what we are concerned with
                polycoeff[i] = expand(polycoeff[i] - polycoeff[j]*s_bar^(j - 1))
            end
            # Divide out the power that we are concerned with
            polycoeff[i] = expand(polycoeff[i]/(s_bar^(i - 1)))
            # Substitute in s_bar = 0 to kill the higher powers
            polycoeff[i] = subs(polycoeff[i], s_bar=>0)
        end
    end
    # Change the type of the polynomial coefficient from Basic to Complex so it can play nicely with the optimisations which require proper numeric types
    polycoeffN = lambdify(polycoeff)
    # Enforce a type check so that it doesn't try and get the roots of a symbolic variable
    if typeof(polycoeffN) == Vector{ComplexF64}
        root_vec = roots(polycoeffN)
    else
        # In this case, enforce a very negative value so that the optimisation doesn't get confused
        root_vec = -1E30*ones(ComplexF64, 7)
    end
    return root_vec
end


# Get the largest real part of the roots
function srootmax(expanded_n_m_t, Λ_n_res_vec)
    # Extract the wavelength and the n1 componenet of the normal vector
    Λres = Λ_n_res_vec[1]
    n1res = Λ_n_res_vec[2]
    # NLopt only has minimisation methods, so we need to multiply the maximum value by -1 so that we find the minimum of -s
    max_root = -1.0*maximum(real(srootfunc(expanded_n_m_t, Λres, n1res)))
    return max_root
end


# Now find the value of Λ and n1 that maximises s_bar (we need to phrase as a minimisation problem because that's how NLopt works)
function smaxfunc(expanded_n_m_t, Λmax, Λ_n_guess)
    # Declare the *global* optimisation object, the algorithm and tolerance
    opt = Opt(:GN_CRS2_LM, 2)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (Λ_n_res, grad) -> srootmax(expanded_n_m_t, Λ_n_res)
    opt.ftol_abs = 1e-11
    opt.xtol_abs = optimisation_x_tol
    opt.maxeval = optimisation_iterations
    opt.lower_bounds = [dmin, 0]
    opt.upper_bounds = [Λmax, 1]
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    (minf, global_algorithm_minimiser, ret) = optimize(opt, Λ_n_guess)
    # Now take the global algorithm minimiser and use it as the initial guess for the local algorithm
    local_opt = Opt(:LN_NELDERMEAD, 2)
    local_opt.min_objective = (Λ_n_res, grad) -> srootmax(expanded_n_m_t, Λ_n_res)
    local_opt.ftol_abs = 1e-11
    local_opt.xtol_abs = optimisation_x_tol
    local_opt.maxeval = optimisation_iterations
    local_opt.lower_bounds = [dmin, 0]
    local_opt.upper_bounds = [Λmax, 1]
    (minf, local_algorithm_minimiser, ret) = optimize(local_opt, global_algorithm_minimiser)
    return local_algorithm_minimiser, minf
end


# Go back to the maximum root, and get the value of the real and imaginary parts
function srootmax_real_imag(expanded_n_m_t, Λ_n_res_vec)
    # Extract the wavelength and the n1 componenet of the normal vector
    Λres = Λ_n_res_vec[1]
    n1res = Λ_n_res_vec[2]
    # Get the roots
    root_vec = srootfunc(expanded_n_m_t, Λres, n1res)
    # Get the *index* of the maximum root
    max_root_position = argmax(real(root_vec))
    # Get the real and imaginary parts of the maximum root
    real_part = real(root_vec[max_root_position])
    imag_part = imag(root_vec[max_root_position])
    return real_part, imag_part
end


# Now, we loop through each set of variables that we have from the yield surface points
function variable_loop()
    pbar = ProgressBar(total=parameter_variation_size)
    variable_set_index = 0
    Λn_vals = zeros(Float64, (size(yield_surface_points)[1], size(yield_surface_points)[2], size(yield_surface_points)[3], size(yield_surface_points)[4], 4))
    localisation_truth_vals = zeros(Bool, (size(yield_surface_points)[1], size(yield_surface_points)[2], size(yield_surface_points)[3], size(yield_surface_points)[4]))
    real_and_imag_vals = zeros(Float64, (size(yield_surface_points)[1], size(yield_surface_points)[2], size(yield_surface_points)[3], size(yield_surface_points)[4], 2))
    zero_eigenvector_vals = zeros(Float64, (size(yield_surface_points)[1], size(yield_surface_points)[2], size(yield_surface_points)[3], size(yield_surface_points)[4], 3))
    product_vals = zeros(Float64, (size(yield_surface_points)[1], size(yield_surface_points)[2], size(yield_surface_points)[3], size(yield_surface_points)[4]))
    for ζ_index in 1:size(yield_surface_points)[1]
        for χ_index in 1:size(yield_surface_points)[2]
            for B_index in 1:size(yield_surface_points)[3]
                variable_set_index += 1
                println("Calculating the localisation behaviour for set index: ", variable_set_index)
                for point_index in 1:size(yield_surface_points)[4]
                    # Create the bifurcation matrix for this point
                    b_m_s = coefficient_matrix_with_n_rules
                    # Get the critical values out of the stored values
                    B_val = yield_surface_points[ζ_index, χ_index, B_index, point_index, 1]
                    φ_val = yield_surface_points[ζ_index, χ_index, B_index, point_index, 2]
                    γ_11_val = yield_surface_points[ζ_index, χ_index, B_index, point_index, 3]
                    γ_12_val = yield_surface_points[ζ_index, χ_index, B_index, point_index, 4]
                    # Assemble the state variable vector, with λ given an arbitrary value of 1 to trigger the plastic calculation
                    state_variables = [B_val, φ_val, γ_11_val, γ_12_val, 0, γ_12_val, γ_11_val, 0, 0, 0, γ_11_val, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.0]
                    # Calculate the values of the elastoplastic continuum stiffness matrices
                    Eep_res = reshape(Eepfunc(state_variables), (3, 3, 3, 3))
                    Fep_res = reshape(Fepfunc(state_variables), (3, 3, 3, 3))
                    Kep_res = reshape(Kepfunc(state_variables), (3, 3, 3, 3))
                    Mep_res = reshape(Mepfunc(state_variables), (3, 3, 3, 3))
                    println("Eep_res: ", Eep_res)
                    readline()
                    # Get the value of the density and the rotational inerty
                    ρ_res = φ_val*ρ_s
                    I_res = (π/60)*(1 - θ_I*B_val)*φ_val*ρ_s*(dmax^5)*I(3)
                    for i in 1:3
                        for j in 1:3
                            for k in 1:3
                                for l in 1:3
                                    for bm_index1 in 1:6
                                        for bm_index2 in 1:6
                                            b_m_s[bm_index1, bm_index2] = subs(b_m_s[bm_index1, bm_index2], Eepsym[i, j, k, l]=>Eep_res[i, j, k, l], Fepsym[i, j, k, l]=>Fep_res[i, j, k, l], Kepsym[i, j, k, l]=>Kep_res[i, j, k, l], Mepsym[i, j, k, l]=>Mep_res[i, j, k, l], ρ=>ρ_res[point_index], Irot[i, j]=>I_res[i, j])
                                        end
                                    end
                                end
                            end
                        end
                    end
                    # Now we get the expanded characteristic polynomial
                    expanded_n_m_t = polyΛs_bar()
                    # Feed it to the optimisation solver
                    Λ_n_guess = [Λmax_limit/2, 0.5]
                    minimiser, minf = smaxfunc(expanded_n_m_t, Λmax_limit, Λ_n_guess)
                    # Determine whether we have localisation or not, and the real and imaginary parts
                    if minf < 0.0
                        localisation_truth = true
                    else
                        localisation_truth = false
                    end
                    real_part, imaginary_part = srootmax_real_imag(expanded_n_m_t, minimiser)
                    # Store the results
                    Λn_vals[ζ_index, χ_index, B_index, point_index, 1] = minimiser[1]
                    Λn_vals[ζ_index, χ_index, B_index, point_index, 2] = minimiser[2]
                    Λn_vals[ζ_index, χ_index, B_index, point_index, 3] = sqrt(1 - minimiser[2]^2)
                    localisation_truth_vals[ζ_index, χ_index, B_index, point_index] = localisation_truth
                    real_and_imag_vals[ζ_index, χ_index, B_index, point_index, 1] = real_part
                    real_and_imag_vals[ζ_index, χ_index, B_index, point_index, 2] = imaginary_part

                    # Strip out the orientation vector
                    n_res = Λn_vals[ζ_index, χ_index, B_index, point_index, 2:end]
                    # Calculate the acoustic tensor
                    acoustic_tensor = zeros(Float64, 3, 3)
                    @einsum acoustic_tensor[i, k] = n_res[j]*Eep_res[i, j, k, l]*n_res[l]
                    println("n_res: ", n_res)
                    println("Eep_res: ", Eep_res)
                    println("acoustic_tensor: ", acoustic_tensor)
                    readline()
                    # Get the eigenvalues and eigenvectors of the acoustic tensor
                    eigenvalues, eigenvectors = eigen(acoustic_tensor)
                    # Get the eigenvector associated with the smallest (in absolute value) eigenvalue, as the best approximation to the zero eigenvalue
                    zero_eigenvalue_index = argmin(abs.(eigenvalues))
                    zero_eigenvalue_eigenvector = eigenvectors[:, zero_eigenvalue_index]
                    # Get the product with the orientation vector
                    zero_eigenvalue_product = dot(zero_eigenvalue_eigenvector, nres)
                    # Save the results
                    zero_eigenvector_vals[ζ_index, χ_index, B_index, point_index, :] = zero_eigenvalue_eigenvector
                    product_vals[ζ_index, χ_index, B_index, point_index] = zero_eigenvalue_product
                end
                update(pbar)
            end
        end
    end
    return Λn_vals, localisation_truth_vals, real_and_imag_vals, zero_eigenvector_vals, product_vals
end

# Run the loop
Λn_vals, localisation_truth_vals, real_and_imag_vals, zero_eigenvector_vals, product_vals = variable_loop()


# Save what we have calculated
save_filename_Λ = save_directory * "Lambda_n_positive_results.jld2"
save(save_filename_Λ, Dict("Λ_n_res"=>Λn_vals, "loc_truth_res"=>localisation_truth_vals, "real_and_imag_res"=>real_and_imag_vals, "zero_eigenvector_res"=>zero_eigenvector_vals, "product_res"=>product_vals))
println("Analysis finished, results saved")
