#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to conduct the bifurcation analysis of a small-strain Cosserat material with all n fixed, n1 to 1, and n2 and n3 to 0. This represents localisation into a horizontal band. =#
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
include("bifurcation_matrix.jl")

# Import the results of the original integration
stiffness_tensors = load(joinpath(save_folder, "incremental_stiffness_tensors.jld2"))
Eep_res = stiffness_tensors["Eepres"]
Fep_res = stiffness_tensors["Fepres"]
Kep_res = stiffness_tensors["Kepres"]
Mep_res = stiffness_tensors["Mepres"]
integration_results = load(joinpath(save_folder, "integration_results.jld2"))
ρ_res = integration_results["ρres"]
I_res = integration_results["I_res"]


# We start by simplifying and numericising the bifurcation matrix, and applying the rules constraining the normal vector
b_m_s = [symbols("b_ms_s$i$j$t") for i in 1:6, j in 1:6, t in 1:n_timesteps + 1]
n_rules = [1, 0, 0]
coefficient_matrix_with_n_rules = coefficient_matrix
for i in 1:6
    for j in 1:6
        coefficient_matrix_with_n_rules[i, j] = subs(coefficient_matrix[i, j], n[1]=>n_rules[1], n[2]=>n_rules[2], n[3]=>n_rules[3])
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


# Define a generalised Levi-Civita function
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
    # Expand it so it's in the form of a + b*s + c*s² + ... and return it
    return expand(n_m_t)
end


# Run a loop to get all the values of n_m_t
n_m_t = [symbols("nm_$t") for t in 1:n_timesteps + 1]
progress = Progress(n_timesteps, color=:white)
Threads.@threads for t in 1:n_timesteps + 1
    n_m_t[t] = polyΛs_bar(t, b_m_s[:, :, t], order_6_LC)
    next!(progress)
end
println("Finished calculating the characteristic polynomial, now finding the fastest growing wavelength:")


# Now write the function that returns the roots of the polynomial
function srootfunc(t, Λres)
    # Get the polynomial in clean powers of s_bar
    subbed_poly = expand(subs(n_m_t[t], Λ=>Λres))
    # Get the polynomial coefficients, using an extremely inelegant method
    for i in 1:7
        if i == 1
            # Get the s_bar^0 entry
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
function srootmax(t, Λres_vec)
    # Extract the wavelength, which has to be given as a vector by the optimisation solver
    Λres = Λres_vec[1]
    # NLopt only has minimisation methods, so we need to multiply the maximum value by -1 so that we find the minimum of -s
    max_root = -1.0*maximum(real(srootfunc(t, Λres)))
    return max_root
end


# Now find the value of Λ that maximises s_bar (we need to phrase as a minimisation problem because that's how NLopt works)
function smaxfunc(t, Λmax, Λguess)
    # Optimise and get the result (returning just the first entry in the minimiser, which is returned as a vector)
    opt = Opt(:LN_NELDERMEAD, 1)
    opt.min_objective = (Λ_n_res, grad) -> srootmax(t, Λ_n_res)
    opt.ftol_abs = 1e-11
    opt.xtol_abs = optimisation_x_tol
    opt.maxeval = optimisation_iterations
    opt.lower_bounds = [dmin]
    opt.upper_bounds = [Λmax]
    (minf_local, algorithm_minimiser, ret) = optimize(opt, [Λguess])
    return algorithm_minimiser[1]
end


# Now get the values at each step
function maximisation_run(Λmax)
    # Declare a vector that stores the wavelength and the normal vector at each time step
    Λ_n_max_vec = zeros(Float64, (4, n_timesteps + 1))
    progress = Progress(n_timesteps, color=:white)
    for t in 1:n_timesteps + 1
        # If it's the first time step take half the largest wavelength as the initial guess
        if t == 1
            Λ_n_max_vec[1, t] = smaxfunc(t, Λmax, Λmax/2)
        else
            # Otherwise, take the previous value as the initial guess
            Λ_n_max_vec[1, t] = smaxfunc(t, Λmax, Λ_n_max_vec[1, t - 1])
        end
        next!(progress)
    end
    # Fill in the values of the normal vector (the 2 and 3 components are already zero)
    Λ_n_max_vec[2, :] .= 1.0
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
        if srootmax(t, Λ_n_vec[1, t]) < 0.0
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
    # Get the roots
    root_vec = srootfunc(t, Λres)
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
        real_part_vec[t], imaginary_part_vec[t] = srootmax_real_imag(t, Λ_n_vec[1, t])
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
save(joinpath(save_folder, "Lambda_n_results.jld2"), Dict("Λ_n_res"=>Λ_n_vec, "loc_truth_res"=>localisation_truth_vec, "real_part_res"=>real_part_vec, "imaginary_part_res"=>imaginary_part_vec, "zero_eigenvector"=>zero_eigenvalue_eigenvector, "eigenvector_orientation_product"=>product_eigenvector_band_orientation))
println("Analysis finished, results saved")