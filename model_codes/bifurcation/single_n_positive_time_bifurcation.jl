#= This is a code to conduct the bifurcation analysis of a small-strain Cosserat material with n1 varying, n2 set to sqrt(1 - n1^2) and n3 to 0. This represents localisation into a band at an angle, considering the positive n2 case. =#

# Import the necessary packages
using SymEngine
using PolynomialRoots
using NLopt
using FileIO
using Einsum
using LinearAlgebra
using ProgressMeter
using Base.Threads


# Import the material parameters and the bifurcation matrix
include("../nonlinear/nonlinear_CBM_material_parameters.jl")
#include("../original/original_CBM_material_parameters.jl")
include("bifurcation_matrix.jl")

# Import the results of the original integration
stiffness_tensors = load(save_folder * "incremental_stiffness_tensors.jld2")
Eep_res = stiffness_tensors["Eepres"]
Fep_res = stiffness_tensors["Fepres"]
Kep_res = stiffness_tensors["Kepres"]
Mep_res = stiffness_tensors["Mepres"]
integration_results = load(save_folder * "integration_results.jld2")
ρ_res = integration_results["ρres"]
I_res = integration_results["I_res"]

# We start by simplifying and numericising the bifurcation matrix, and applying the rules constraining the normal vector
b_m_s = [symbols("b_ms_s$i$j$t") for i in 1:6, j in 1:6, t in 1:n_timesteps + 1]
n_rules = [n[1], sqrt(1 - n[1]^2), 0]
coefficient_matrix_with_n_rules = coefficient_matrix
for i in 1:6
    for j in 1:6
        coefficient_matrix_with_n_rules[i, j] = subs(coefficient_matrix[i, j], n[2]=>n_rules[2], n[3]=>n_rules[3])
    end
end
println("Constructing the numerical bifurcation matrix:")
# Pre-allocate working arrays for each thread
working_arrays_per_thread = [similar(b_m_s[:, :, 1]) for _ in 1:Threads.nthreads()]
# Create a thread-safe progress meter
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    thread_id = Threads.threadid()
    working_matrix = working_arrays_per_thread[thread_id]
    
    working_matrix .= coefficient_matrix_with_n_rules
    for i in 1:3, j in 1:3, k in 1:3, l in 1:3, bm_index1 in 1:6, bm_index2 in 1:6
        working_matrix[bm_index1, bm_index2] = subs(
            working_matrix[bm_index1, bm_index2], 
            Eepsym[i, j, k, l]=>Eep_res[i, j, k, l, t], 
            Fepsym[i, j, k, l]=>Fep_res[i, j, k, l, t], 
            Kepsym[i, j, k, l]=>Kep_res[i, j, k, l, t], 
            Mepsym[i, j, k, l]=>Mep_res[i, j, k, l, t], 
            ρ=>ρ_res[t], 
            Irot[i, j]=>I_res[i, j, t]
        )
    end
    b_m_s[:, :, t] .= working_matrix
    next!(progress)
end
println("Finished constructing the numerical bifurcation matrix, calculating the characteristic polynomial:")


# Define a general Levi-Civita function
function generalised_LC(index_vector)::Int64
    value = 1
    for index1 in 1:(length(index_vector) - 1)
        for index2 in (index1 + 1):length(index_vector)
            value = value*sign(index_vector[index2] - index_vector[index1])
        end
    end
    return value
end


# Get the characteristic polynomial as a function of the time, orientation, wavelength and value of s_bar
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
function polyΛs_bar(t, b_m_s_slice, order_6_LC_local)
    fully_subbed = b_m_s_slice
    # We use the Levi-Civita tensor formulation of the Leibniz formula to get the determinant, but we help it out first by creating some auxiliaries
    row_1 = fully_subbed[1, :]
    row_2 = fully_subbed[2, :]
    row_3 = fully_subbed[3, :]
    row_4 = fully_subbed[4, :]
    row_5 = fully_subbed[5, :]
    row_6 = fully_subbed[6, :]
    @einsum r1_product[j, k, l, m, o] := order_6_LC_local[i, j , k, l, m, o]*row_1[i]
    @einsum r2_product[k, l, m, o] := r1_product[j, k, l, m, o]*row_2[j]
    @einsum r3_product[l, m, o] := r2_product[k, l, m, o]*row_3[k]
    @einsum r4_product[m, o] := r3_product[l, m, o]*row_4[l]
    @einsum r5_product[o] := r4_product[m, o]*row_5[m]
    @einsum n_m_t := r5_product[o]*row_6[o]
    # Expand it so it's in the form of a + b*s + c*s² +... and return it
    return expand(n_m_t)
end


# Run a loop to get all the values of n_m_t
n_m_t = [symbols("nm_$t") for t in 1:n_timesteps + 1]
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    n_m_t[t] = polyΛs_bar(t, b_m_s[:, :, t], order_6_LC)
    next!(progress)
end
println("Finished calculating the characteristic polynomial, now finding the fastest growing wavelength and orientation:")


# Now write the function that returns the roots of the polynomial
function srootfunc(t, Λres, n1res)
    # Get the polynomial in clean powers of s_bar
    subbed_poly = expand(subs(n_m_t[t], Λ=>Λres, n[1]=>n1res))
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
function srootmax(t, Λ_n_res_vec)
    # Extract the wavelength and the n1 componenet of the normal vector
    Λres = Λ_n_res_vec[1]
    n1res = Λ_n_res_vec[2]
    # NLopt only has minimisation methods, so we need to multiply the maximum value by -1 so that we find the minimum of -s
    max_root = -1.0*maximum(real(srootfunc(t, Λres, n1res)))
    return max_root
end


# Now find the value of Λ and n1 that maximises s_bar (we need to phrase as a minimisation problem because that's how NLopt works)
function smaxfunc(t, Λmax, Λ_n_guess)
    # Declare the *global* optimisation object, the algorithm and tolerance
    opt = Opt(:GN_CRS2_LM, 2)
    # Declare the function to optimise, using an anonymous function to turn it into a function of one vector (grad is dummy to match NLopt syntax)
    opt.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    opt.ftol_abs = 1e-11
    opt.xtol_abs = optimisation_x_tol
    opt.maxeval = optimisation_iterations
    opt.lower_bounds = [dmin, 1/sqrt(2)]
    opt.upper_bounds = [Λmax, 1]
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    (minf_global, global_algorithm_minimiser, ret) = optimize(opt, Λ_n_guess)
    # Now take the global algorithm minimiser and use it as the initial guess for the local algorithm
    local_opt = Opt(:LN_NELDERMEAD, 2)
    local_opt.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    local_opt.ftol_abs = 1e-11
    local_opt.xtol_abs = optimisation_x_tol
    local_opt.maxeval = optimisation_iterations
    local_opt.lower_bounds = [dmin, 1/sqrt(2)]
    local_opt.upper_bounds = [Λmax, 1]
    (minf_local, local_algorithm_minimiser, ret) = optimize(local_opt, global_algorithm_minimiser)
    # We also check a local minimisation run from the initial guess
    local_opt2 = Opt(:LN_NELDERMEAD, 2)
    local_opt2.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    local_opt2.ftol_abs = 1e-11
    local_opt2.xtol_abs = optimisation_x_tol
    local_opt2.maxeval = optimisation_iterations
    local_opt2.lower_bounds = [dmin, 1/sqrt(2)]
    local_opt2.upper_bounds = [Λmax, 1]
    (minf_local2, local_algorithm_minimiser2, ret) = optimize(local_opt2, Λ_n_guess)
    # Check if the local algorithm minimiser starting from the last value is better than the one started from the global minimiser
    if minf_local2 < minf_local
        local_algorithm_minimiser = local_algorithm_minimiser2
        minf_local = minf_local2
    end
    # Check some local minimisation runs from other key orientations
    local_opt3 = Opt(:LN_NELDERMEAD, 2)
    local_opt3.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    local_opt3.ftol_abs = 1e-11
    local_opt3.xtol_abs = optimisation_x_tol
    local_opt3.maxeval = optimisation_iterations
    local_opt3.lower_bounds = [dmin, 1/sqrt(2)]
    local_opt3.upper_bounds = [Λmax, 1]
    (minf_local3, local_algorithm_minimiser3, ret) = optimize(local_opt3, [Λmax/2, 0.75])
    # Check if the local algorithm minimiser starting from this value is better than the previous one
    if minf_local3 < minf_local
        local_algorithm_minimiser = local_algorithm_minimiser3
        minf_local = minf_local3
    end
    local_opt4 = Opt(:LN_NELDERMEAD, 2)
    local_opt4.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    local_opt4.ftol_abs = 1e-11
    local_opt4.xtol_abs = optimisation_x_tol
    local_opt4.maxeval = optimisation_iterations
    local_opt4.lower_bounds = [dmin, 1/sqrt(2)]
    local_opt4.upper_bounds = [Λmax, 1]
    (minf_local4, local_algorithm_minimiser4, ret) = optimize(local_opt4, [Λmax/2, 0.25])
    # Check if the local algorithm minimiser starting from this value is better than the previous one
    if minf_local4 < minf_local
        local_algorithm_minimiser = local_algorithm_minimiser4
        minf_local = minf_local4
    end
    # Return the minimiser
    return local_algorithm_minimiser
end


# Now get the values at each step
function maximisation_run(Λmax)
    # Declare a vector that stores the wavelength and the normal vector at each time step
    Λ_n_max_vec = zeros(Float64, (4, n_timesteps + 1))
    progress = Progress(n_timesteps, color=:white)
    for t in 1:n_timesteps + 1
        # If it's the first time step, take the largest wavelength and the n_1 = 0.5 orientation as the guess
        if t == 1
            # Take the middle wavelength and the n_1 = 0.5 orientation as the guess
            Λ_n_max_vec[1:2, t] = smaxfunc(t, Λmax, [Λmax/2, 0.75])
        else
            # Otherwise, take the previous value as the initial guess
            Λ_n_max_vec[1:2, t] = smaxfunc(t, Λmax, Λ_n_max_vec[1:2, t - 1])
        end
        # Fill in the values of the normal vector (the 3 component is already zero)
        Λ_n_max_vec[3, t] = sqrt(1 - Λ_n_max_vec[2, t]^2)
        next!(progress)
    end
    return Λ_n_max_vec
end


# Make the maximisation run
Λ_n_vec = maximisation_run(Λmax_limit)


# Calculate whether we actually have a localisation
function localisation_truth_func(Λ_n_vec)
    truth_result = falses(n_timesteps + 1)
    println("Checking whether localisation has occurred:")
    progress = Progress(n_timesteps, color=:white)
    for t in 1:n_timesteps + 1
        # Invert the sense because of how our optimisation works
        if srootmax(t, Λ_n_vec[1:2, t]) < 0.0
            truth_result[t] = true
        end
        next!(progress)
    end
    return truth_result
end


localisation_truth_vec = localisation_truth_func(Λ_n_vec)


# Go back to the maximum root, and get the value of the real and imaginary parts
function srootmax_real_imag(t, Λ_n_res_vec)
    # Extract the wavelength and the n1 componenet of the normal vector
    Λres = Λ_n_res_vec[1]
    n1res = Λ_n_res_vec[2]
    # Get the roots
    root_vec = srootfunc(t, Λres, n1res)
    # Get the *index* of the maximum root
    max_root_position = argmax(real(root_vec))
    # Get the real and imaginary parts of the maximum root
    real_part = real(root_vec[max_root_position])
    imag_part = imag(root_vec[max_root_position])
    return real_part, imag_part
end


# Get the real and imaginary parts of the roots at each time step
function srootmax_real_imag_all(Λ_n_vec)
    real_part_vec = zeros(Float64, n_timesteps + 1)
    imaginary_part_vec = zeros(Float64, n_timesteps + 1)
    println("Localisation check finished, now getting the real and imaginary parts of the largest root:")
    progress = Progress(n_timesteps, color=:white)
    for t in 1:n_timesteps + 1
        real_part_vec[t], imaginary_part_vec[t] = srootmax_real_imag(t, Λ_n_vec[1:2, t])
        next!(progress)
    end
    return real_part_vec, imaginary_part_vec
end


# Get the real and imaginary parts of the roots at all time steps
real_part_vec, imaginary_part_vec = srootmax_real_imag_all(Λ_n_vec)

# Run a loop that calculates the acoustic tensor
println("Calculating the acoustic tensor:")
n_res = Λ_n_vec[2:end, :]
acoustic_tensor = zeros(3, 3, n_timesteps + 1)
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    # Calculate the acoustic tensor
    @einsum acoustic_tensor[i, k, t] = n_res[j, t]*Eep_res[i, j, k, l, t]*n_res[l, t]
    next!(progress)
end

# Run a loop that calculates the eigenvectors and eigenvalues of the acoustic tensor
println("Calculating the eigenvectors and eigenvalues of the acoustic tensor:")
eigenvalues = zeros(ComplexF64, 3, n_timesteps + 1)
eigenvectors = zeros(ComplexF64, 3, 3, n_timesteps + 1)
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    # Calculate the eigenvectors and eigenvalues
    eigenvalues[:, t], eigenvectors[:, :, t] = eigen(acoustic_tensor[:, :, t])
    next!(progress)
end

# Get the eigenvector associated with the zero (or closest to zero) eigenvalue
println("Calculating the eigenvector associated with the zero eigenvalue:")
zero_eigenvalue_eigenvector = zeros(ComplexF64, 3, n_timesteps + 1)
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    # Find the eigenvector associated with the zero eigenvalue
    zero_eigenvalue_eigenvector[:, t] = eigenvectors[:, findmin(abs.(real.(eigenvalues[:, t])))[2], t]
    next!(progress)
end

# Get the product of the eigenvector with the band orientation
println("Calculating the product of the eigenvector with the band orientation:")
product_eigenvector_band_orientation = zeros(n_timesteps + 1)
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    # Calculate the product of the eigenvector with the band orientation
    product_eigenvector_band_orientation[t] = real(dot(zero_eigenvalue_eigenvector[:, t], n_res[:, t]))
    next!(progress)
end


# Save what we have calculated
save_filename_Λ = save_folder * "Lambda_n_positive_results.jld2"
save(save_filename_Λ, Dict("Λ_n_res"=>Λ_n_vec, "loc_truth_res"=>localisation_truth_vec, "real_part_res"=>real_part_vec, "imaginary_part_res"=>imaginary_part_vec, "zero_eigenvector"=>zero_eigenvalue_eigenvector, "eigenvector_orientation_product"=>product_eigenvector_band_orientation))
println("Analysis finished, results saved")