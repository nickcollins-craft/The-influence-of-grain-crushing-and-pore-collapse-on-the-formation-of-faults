#= This is a code to conduct the bifurcation analysis with all n fixed, one to 1 and two to 0 =#

using SymEngine
using LinearAlgebra
using PolynomialRoots
using Optim#NLopt#
using TensorOperations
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


#= We start by simplifying and numericising the bifurcation matrix, and applying
the rules constraining the normal vector=#
b_m_s = [symbols("b_ms_s$i$j$t") for i in 1:6, j in 1:6, t in 1:n_timesteps + 1]
n_rules = [1, 0, 0]
for t in 1:n_timesteps + 1
    b_m_s[:, :, t] = coefficient_matrix
    for i in 1:3
        for j in 1:3
            for k in 1:3
                for l in 1:3
                    for bm_index1 in 1:6
                        for bm_index2 in 1:6
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], n[i]=>n_rules[i])
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], Eepsym[i, j, k, l]=>Eepres[i, j, k, l, t], Fepsym[i, j, k, l]=>Fepres[i, j, k, l, t], Kepsym[i, j, k, l]=>Kepres[i, j, k, l, t], Mepsym[i, j, k, l]=>Mepres[i, j, k, l, t])
                            b_m_s[bm_index1, bm_index2, t] = subs(b_m_s[bm_index1, bm_index2, t], Irot=>Ires[t], ρval=>ρ)
                        end
                    end
                end
            end
        end
    end
    timer_percent = t/(n_timesteps + 1)*100
    println("Numerical bifurcation matrix % complete: ", timer_percent)
end


# Define a general Levi-Civita function
function generalised_LeviCivita(index_vector)::Int64
    value = 1
    for index1 in 1:(length(index_vector) - 1)
        for index2 in (index1 + 1):length(index_vector)
            value = value*sign(index_vector[index2] - index_vector[index1])
        end
    end
    return value
end


#= Get the characteristic polynomial as a function of the time, orientation,
wavelength and value of sq =#
fully_subbed = [symbols("fs$i$j") for i in 1:6, j in 1:6]
order_6_LC = [generalised_LeviCivita([i, j, k, l, m, o]) for i in 1:6, j in 1:6, k in 1:6, l in 1:6, m in 1:6, o in 1:6]
row_1 = [symbols("rw_$i") for i in 1:6]
row_2 = [symbols("rw_$i") for i in 1:6]
row_3 = [symbols("rw_$i") for i in 1:6]
row_4 = [symbols("rw_$i") for i in 1:6]
row_5 = [symbols("rw_$i") for i in 1:6]
row_6 = [symbols("rw_$i") for i in 1:6]
r1_product = [symbols("r1") for j in 1:6, k in 1:6, l in 1:6, m in 1:6, o in 1:6]
r2_product = [symbols("r2") for k in 1:6, l in 1:6, m in 1:6, o in 1:6]
r3_product = [symbols("r3") for l in 1:6, m in 1:6, o in 1:6]
r4_product = [symbols("r4") for m in 1:6, o in 1:6]
r5_product = [symbols("r5") for o in 1:6]
polycoeff = [symbols("pc$i") for i in 1:7]
polycoeff_aux = [symbols("pc$i") for i in 1:7]
function polyΛsq(t, r1_product, r2_product, r3_product, r4_product, r5_product)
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
        r1_product[j, k, l, m, o] = order_6_LC[i, j, k, l, m, o]*row_1[i]
        r2_product[k, l, m, o] = r1_product[j, k, l, m, o]*row_2[j]
        r3_product[l, m, o] = r2_product[k, l, m, o]*row_3[k]
        r4_product[m, o] = r3_product[l, m, o]*row_4[l]
        r5_product[o] = r4_product[m, o]*row_5[m]
    end
    #= Wrap it up with a loop because TensorOperations doesn't want to give me a
    scalar =#
    n_m_t = symbols(:n_m_t)
    for o = 1:6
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


# Try writing the polyΛsq function just using the determinant provided by Julia (why didn't I do this before???)
function polyΛsq2(t)
    """UNCLEAR IF I NEED THESE SEVERAL VARIABLES OR IF I CAN GET IT ONE HIT, JUST IMITATING THE STRUCTURE ABOVE"""
    fully_subbed = b_m_s[:, :, t]
    #n_m_t = symbols(:n_m_t)
    n_m_t = det(fully_subbed)
    expanded_n_m_t = expand(n_m_t)
    return n_m_t#expanded_n_m_t
end


# Run a loop to get all the values of n_m_t
n_m_t = [symbols("nm_$t") for t in 1:n_timesteps + 1]
n_m_t_aux = [symbols("nm_$t") for t in 1:n_timesteps + 1]
for t in 1:n_timesteps + 1
    n_m_t[t] = polyΛsq(t, r1_product, r2_product, r3_product, r4_product, r5_product)
    n_m_t_aux[t] = polyΛsq2(t)
end


# Now write the function that returns the roots of the polynomial
function srootfunc(t, Λres)
    # Get the polynomial in clean powers of sq
    subbed_poly = expand(subs(n_m_t[t], Λ=>Λres))
    # Get the polynomial coefficients, using an extremelly inelegant method
    for i in 1:7
        if i == 1
            # Get the s^0 entry
            polycoeff[i] = subs(subbed_poly, sq=>0)
        else
            # Start with all the powers of s
            polycoeff[i] = subbed_poly
            for j in 1:i
                #= Get rid of the entries for the powers lower than what we are
                concerned with =#
                polycoeff[i] = expand(polycoeff[i] - polycoeff[j]*sq^(j - 1))
            end
            # Divide out the power that we are concerned with
            polycoeff[i] = expand(polycoeff[i]/(sq^(i - 1)))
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


# Get the roots using the aux n_m_t
function srootfunc2(t, Λres)
    # Get the polynomial in clean powers of sq
    subbed_poly_aux = expand(subs(n_m_t_aux[t], Λ=>Λres))
    println("subbed_poly_aux = ", subbed_poly_aux)
    # Get the polynomial coefficients, using an extremelly inelegant method
    for i in 1:7
        if i == 1
            # Get the s^0 entry
            polycoeff_aux[i] = subs(subbed_poly_aux, sq=>0)
        else
            # Start with all the powers of s
            polycoeff_aux[i] = subbed_poly_aux
            for j in 1:i
                #= Get rid of the entries for the powers lower than what we are
                concerned with =#
                polycoeff_aux[i] = expand(polycoeff_aux[i] - polycoeff_aux[j]*sq^(j - 1))
            end
            # Divide out the power that we are concerned with
            polycoeff_aux[i] = expand(polycoeff_aux[i]/(sq^(i - 1)))
            # Substitute in sq = 0 to kill the higher powers
            polycoeff_aux[i] = subs(polycoeff_aux[i], sq=>0)
        end
    end
    println(polycoeff_aux)
    readline()
    #= Change the type of the polynomial coefficient from Basic to Complex so it
    can play nicely with the optimisations which require proper numeric types =#
    polycoeffN_aux = lambdify(polycoeff_aux)
    root_vec_aux = roots(polycoeffN_aux)
    return root_vec_aux
end


# Get the largest real part of the roots
function srootmax(t, Λres)
    #= Optim.jl only has minimisation methods, so we need to multiply the maximum
    value by -1 so that we find the minimum of -s, which I think is the same as
    maximising s =#
    max_root = -1.0*maximum(real(srootfunc(t, Λres)))
    return max_root
end


# Get the largest real part of the roots using the aux n_m_t
function srootmax2(t, Λres)
    max_root_aux = -1.0*maximum(real(srootfunc2(t, Λres)))
    return max_root_aux
end

wooby = srootmax(5, 20.0)
wooby2 = srootmax2(5, 20.0)
println(wooby)
println(wooby2)
readline()
#= Now find the value of Λ that maximises sq (we need to phrase as a
minimisation problem because this is all that's in Optim) =#
function smaxfunc(t, Λmax)
    #opt = Opt(:LN_NELDERMEAD, 1)
    #opt.min_objective = (Λres, grad) -> srootmax(t, Λres)
    #opt.xtol_abs = optimisation_x_tol
    #opt.lower_bounds = [dmin]
    #opt.upper_bounds = [Λmax_limit]
    #opt.ftol_abs = 1e-11
    results = optimize(Λres -> srootmax(t, Λres), dmin, Λmax_limit, Brent(); iterations=optimisation_iterations, abs_tol=optimisation_x_tol)#Λmax, Brent(); iterations=optimisation_iterations, abs_tol=optimisation_x_tol)
    minimiser = Optim.minimizer(results)
    #(minf, minimiser, ret) = optimize(opt, [Λmax])
    return minimiser#[1]
end


# Now get the values at each step
function maximisation_run(Λmax)
    Λmax_vec = zeros(Float64, (n_timesteps + 1))
    for t in 1:n_timesteps + 1
        if t == 1
            Λmax_vec[t] = smaxfunc(t, Λmax)
        else
            Λmax_vec[t] = smaxfunc(t, Λmax_vec[t - 1])
        end
    end
    return Λmax_vec
end

Λvec = maximisation_run(Λmax_limit)


# Calculate whether we actually have a localisation
function localisation_truth(Λvec)
    truth_result = falses(n_timesteps + 1)
    for t in 1:n_timesteps + 1
        # Invert the sense because of how our optimisation works
        if srootmax(t, Λvec[t]) < 0.0
            truth_result[t] = true
        end
    end
    return truth_result
end

localisation_truth_vec = localisation_truth(Λvec)


#= Calculate whether we have an imaginary part (which might be contributing some
oscillations that cause the band to move) =#
function imaginary_part(Λvec)
    imaginary = zeros(Complex, (n_timesteps + 1))
    for t in 1:n_timesteps + 1
        # Load up all the roots once for efficiency
        root_vector = srootfunc(t, Λvec[t])
        # Find the entry with the biggest real part
        max_index = findmax(real(root_vector))[2]
        # Get the complex part of that root
        imaginary[t] = imag(root_vector[max_index])
    end
    return imaginary
end

imaginary_vec = imaginary_part(Λvec)

# Write the combination of the localisation truth and the maximisation to return only the wavelength when we have localisation
localised_Λ = localisation_truth_vec.*Λvec

# Save it
#save(optimisation_save_filename, Dict("nΛres"=>Λvec, "loc_truth_res"=>localisation_truth_vec, "im_part_res"=>imaginary_vec))

Λ_range = dmin:0.5:20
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
pick_time = 100
s_value = zeros(Real, (length(Λ_range), 6))
for Λ_index in 1:length(Λ_range)
    s_value[Λ_index, :] = real(srootfunc(pick_time, Λ_range[Λ_index]))
end
gr()
default(size=(1500, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(Λ_range, [s_value[:, 1], s_value[:, 2], s_value[:, 3], s_value[:, 4], s_value[:, 5], s_value[:, 6]], label="", ylims=(0.0, 1E6))#, xlim=(0, 20))

plot(p1)
