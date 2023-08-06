#= This is a code to conduct the bifurcation analysis with all n fixed, one to 1 and two to 0 =#

using SymPy
using LinearAlgebra
using PolynomialRoots
using NLopt#Optim#
using FileIO
using Plots
#include("dilation_material_parameters.jl")
include("CBM_original_material_parameters.jl")
include("bifurcation_matrix.jl")
load_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/constant_volume_shear/experiment/"
load_results = load(load_folder * "CBM_original_integration_results.jld2")#integration_results.jld2")#load(integration_save_filename)
Eepres = load_results["Eepres"]
Fepres = load_results["Fepres"]
Kepres = load_results["Kepres"]
Mepres = load_results["Mepres"]
Ires = load_results["Ires"]


#= First we declare a determinant function for a 6x6 matrix, because this is exactly the size where the built-in method starts experiencing problems
(I think to do ) with the LU factorisation that it uses to calculate determinants. As a consequence there are s_bars in the denominator of the expression
and we can't build the polynomial. =# 
function my_det(six_by_six_matrix)
    # This explicitly assemes the matrix is 6x6
    det_val = 0
    # Expand down the first column and use the built-in det function for the 5x5 minors
    for i in 1:6
        minor_truths = ones(Bool, 6)
        minor_truths[i] = false
        minor_matrix = six_by_six_matrix[minor_truths, minor_truths]
        det_val = det_val + ((-1)^(i + 1))*six_by_six_matrix[i, 1]*det(minor_matrix)
    end
    return det_val
end


# We start the operations by simplifying and numericising the bifurcation matrix, and applying the rules constraining the normal vector
b_m_s = zeros(Sym, (6, 6, n_timesteps + 1))
n_rules = [1, 0, 0]
for t in 1:n_timesteps + 1
    for bm_index1 in 1:6
        for bm_index2 in 1:6
            b_m_s[bm_index1, bm_index2, t] = subs(coefficient_matrix[bm_index1, bm_index2], n1=>n_rules[1], n2=>n_rules[2], n3=>n_rules[3])
            for i in 1:3
                for j in 1:3
                    for k in 1:3
                        for l in 1:3
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], "Eepsym_$i$j$k$l"=>Eepres[i, j, k, l, t], "Fepsym_$i$j$k$l"=>Fepres[i, j, k, l, t], "Kepsym_$i$j$k$l"=>Kepres[i, j, k, l, t], "Mepsym_$i$j$k$l"=>Mepres[i, j, k, l, t], Irot=>Ires[t], ρval=>ρ)
                        end
                    end
                end
            end
        end
    end
    timer_percent = t/(n_timesteps + 1)*100
    println("Numerical bifurcation matrix % complete: ", timer_percent)
end

# Now get the determinant of the bifurcation matrix as a function of time
det_b_m_s = zeros(Sym, n_timesteps + 1)
for t in 1:n_timesteps + 1
    det_b_m_s[t] = my_det(b_m_s[:, :, t])
    timer_percent = t/(n_timesteps + 1)*100
    println("Determinant of bifurcation matrix % complete: ", timer_percent)
end


# Now we write a function that returns the roots of the polynomial that we are interested in, for a given value of Λ
function srootfunc(t, det_b_m_s, Λres)
    # Get the polynomial in clean powers of s_bar
    subbed_poly = sympy.Poly(subs(det_b_m_s[t], Λ=>Λres), s_bar)
    # Get the coefficients of the polynomial with the inbuilt method (returns in descending power order)
    polycoeff = subbed_poly.all_coeffs()
    # Now change the type so that it works with the PolynomialRoots package
    polycoeffN = convert(Array{Complex{Float64}}, polycoeff)
    root_vec = PolynomialRoots.roots(polycoeffN)
    return root_vec
end


# Write a function that returns the largest real value of s_bar for a given value of Λ
function srootmax(t, det_b_m_s, Λres)
    root_vec = srootfunc(t, det_b_m_s, Λres)
    # Get the real parts of the roots
    real_roots = real.(root_vec)
    # Get the maximum of the real roots (this can still be negative)
    max_root = maximum(real_roots)
    # We will return the *negative* of this value because our optimiser is trying to *minimise* the value of the function
    return -1.0*max_root
end


# Write a function that conducts an optimisation to find the value of Λ that maximises the value of srootmax
function smaxfunc(t, det_b_m_s, Λmax_limit)
    opt = Opt(:LN_NELDERMEAD, 1)
    opt.min_objective = (Λres, grad) -> srootmax(t, det_b_m_s, Λres)
    opt.xtol_abs = optimisation_x_tol
    opt.lower_bounds = [dmin]
    opt.upper_bounds = [Λmax_limit]
    opt.ftol_abs = 1e-11
    (minf, minimiser, ret) = optimize(opt, [Λmax_limit])
    return minimiser[1]
end


# Now get the values at each step
function maximisation_run(det_b_m_s, Λmax)
    Λmax_vec = zeros(Float64, (n_timesteps + 1))
    for t in 1:n_timesteps + 1
        if t == 1
            Λmax_vec[t] = smaxfunc(t, det_b_m_s, Λmax)
        else
            Λmax_vec[t] = smaxfunc(t, det_b_m_s, Λmax_vec[t - 1])
        end
    end
    return Λmax_vec
end

Λvec = maximisation_run(det_b_m_s, Λmax_limit)
println("Λvec = ", Λvec)
readline()

"""
# Calculate whether we actually have a localisation
function localisation_truth(det_b_m_s, Λvec)
    truth_result = falses(n_timesteps + 1)
    for t in 1:n_timesteps + 1
        # Invert the sense because of how our optimisation works
        if srootmax(t, det_b_m_s, Λvec[t]) < 0.0
            truth_result[t] = true
        end
    end
    return truth_result
end

localisation_truth_vec = localisation_truth(det_b_m_s, Λvec)


# Calculate whether we have an imaginary part (which might be contributing some oscillations that cause the band to move)
function imaginary_part(det_b_m_s, Λvec)
    imaginary = zeros(Complex, (n_timesteps + 1))
    for t in 1:n_timesteps + 1
        # Load up all the roots once for efficiency
        root_vector = srootfunc(t, det_b_m_s, Λvec[t])
        # Find the entry with the biggest real part ([2] gives the position)
        max_index = findmax(real(root_vector))[2]
        # Get the complex part of that root
        imaginary[t] = imag(root_vector[max_index])
    end
    return imaginary
end

imaginary_vec = imaginary_part(det_b_m_s, Λvec)

# Write the combination of the localisation truth and the maximisation to return only the wavelength when we have localisation
localised_Λ = localisation_truth_vec.*Λvec

# Save it
#save(optimisation_save_filename, Dict("nΛres"=>Λvec, "loc_truth_res"=>localisation_truth_vec, "im_part_res"=>imaginary_vec))
"""
#sroot_values = zeros(Real, (n_timesteps + 1, length(Λ_range), 6))
#for time_index in 1:n_timesteps + 1
#    for Λ_index in 1:length(Λ_range)
#        sroot_values[time_index, Λ_index, :] = real(srootfunc(time_index, Λ_range[Λ_index]))
#    end
#    for Λ_index in 1:length(Λ_range)
#        sroot_values[time_index, Λ_index, :] = real(srootfunc(time_index, Λ_range[Λ_index]))
#    end
#    plot!(Λ_range, sroot_values[time_index, :, 1])
#    readline()
#end
#tvec = 1:n_timesteps + 1
Λ_range = dmin:0.5:50.0
pick_time = 100
s_value = zeros(Real, (length(Λ_range), 6))
for Λ_index in 1:length(Λ_range)
    s_value[Λ_index, :] = real(srootfunc(pick_time, det_b_m_s, Λ_range[Λ_index]))
end
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(Λ_range, [s_value[:, 1], s_value[:, 2], s_value[:, 3], s_value[:, 4], s_value[:, 5], s_value[:, 6]], label="")#, ylims=(0.0, 100))#, xlim=(0, 20))

plot(p1)
