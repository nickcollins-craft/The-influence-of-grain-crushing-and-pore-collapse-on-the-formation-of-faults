#= This is a code to fit a cosine to the results of a finite element simulation to obtain the width of the shear band (possibly multiple) =#
using FileIO
using JLD2
using NLopt
using PyPlot
using LaTeXStrings


# Define the cosine function
function cosine_func(p, x, A)
    ω, φ, c = p
    # Normalise the x values to be centred around φ
    x_normed = x .- φ
    cos_curve = (A - c)*cos.(ω*x_normed) .+ c
    # Anything outside the plus/minus π/2 range is set to c
    cos_curve[abs.(ω*x_normed) .> π/2] .= c
    return cos_curve
end


# Define the cost function to minimize
function cost_function(p, grad, x, y, A)
    residuals = y .- cosine_func(p, x, A)
    return sum(residuals.^2)
end


# Define the fitting function
function fit_cosine(x, y, p0)
    # The A parameter is forced to be the maximum of y
    A = maximum(y)
    # Create an optimisation object
    opt = Opt(:LN_COBYLA, length(p0))
    opt.min_objective = (p, grad) -> cost_function(p, grad, x, y, A)
    opt.ftol_abs = 1e-11
    (minf, minimiser, ret) = optimize(opt, p0)
    return minimiser, minf
end


# Define the cosine function
function cosine_func_with_zero_shift(p, x, A)
    ω, φ = p
    # Normalise the x values to be centred around φ
    x_normed = x .- φ
    cos_curve = A*cos.(ω*x_normed)
    # Anything outside the plus/minus π/2 range is set to c
    cos_curve[abs.(ω*x_normed) .> π/2] .= 0.0
    return cos_curve
end


# Define the cost function to minimize
function cost_function_with_zero_shift(p, grad, x, y, A)
    residuals = y .- cosine_func_with_zero_shift(p, x, A)
    return sum(residuals.^2)
end


# Define the fitting function
function fit_cosine_with_zero_shift(x, y, p0)
    # The A parameter is forced to be the maximum of y
    A = maximum(y)
    # Create an optimisation object
    opt = Opt(:LN_COBYLA, length(p0))
    opt.min_objective = (p, grad) -> cost_function_with_zero_shift(p, grad, x, y, A)
    opt.ftol_abs = 1e-11
    (minf, minimiser, ret) = optimize(opt, p0)
    return minimiser, minf
end


# Load the data from the JLD2 file
folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"
file_name = folder_name * "processed_file.jld2"
data = load(file_name)

# Various data from the JLD2 file
B = data["B"]
B_bar = data["B_bar"]
γ_p_bar = data["γ_p_bar"]
γ_p_bar_21 = abs.(γ_p_bar[4, :, :])  # Extract the 21 entry
λ = data["λ"]
γ_p_dot = zeros(size(γ_p_bar_21))
B_dot = zeros(size(B_bar))
for t in axes(γ_p_bar_21, 2)
    for i in axes(γ_p_bar_21, 1)
        γ_p_dot[i, t] = γ_p_bar_21[i, t]*λ[i, t]
        B_dot[i, t] = B_bar[i, t]*λ[i, t]
    end
end
# The x coordinates don't change
x = collect(range(-50/2, 50/2, size(γ_p_bar_21, 1)))

# Fit on B allowing c to be non-zero
y_B = B[:, end]
A = maximum(y_B)
p0 = [4π/100.0, x[argmax(y_B)], minimum(y_B)]  # Initial guess for parameters [ω, φ, c]
fitted_params_B, minf = fit_cosine(x, y_B, p0)
y_B_f = cosine_func(fitted_params_B, x, A)
println("Fitted parameters for B: ", fitted_params_B)
println("Minimum cost: ", minf)

# Fit on γ_p_dot_21 allowing c to be non-zero
y_γ = γ_p_dot[:, end]
A = maximum(y_γ)
p1 = [4π/100.0, x[argmax(y_γ)], minimum(y_γ)]  # Initial guess for parameters [ω, φ, c]
fitted_params_γ, minf = fit_cosine(x, y_γ, p1)
y_γ_f = cosine_func(fitted_params_γ, x, A)
println("Fitted parameters for γ: ", fitted_params_γ)
println("Minimum cost: ", minf)

# Fit on B_dot allowing c to be non-zero
y_B_dot_with_c = B_dot[:, end]
A = maximum(y_B_dot_with_c)
p2 = [4π/100.0, x[argmax(y_B_dot_with_c)], minimum(y_B_dot_with_c)]  # Initial guess for parameters [ω, φ, c]
fitted_params_B_dot_with_c, minf = fit_cosine(x, y_B_dot_with_c, p2)
y_B_dot_with_c_f = cosine_func(fitted_params_B_dot_with_c, x, A)
println("Fitted parameters for γ: ", fitted_params_B_dot_with_c)
println("Minimum cost: ", minf)

# Fit on B_dot forcing c to be zero
y_B_dot_without_c = B_dot[:, end]
A = maximum(y_B_dot_without_c)
p3 = [4π/100.0, x[argmax(y_B_dot_without_c)]]  # Initial guess for parameters [ω, φ]
fitted_params_B_dot_without_c, minf = fit_cosine_with_zero_shift(x, y_B_dot_without_c, p3)
y_B_dot_without_c_f = cosine_func_with_zero_shift(fitted_params_B_dot_with_c, x, A)
println("Fitted parameters for γ: ", fitted_params_B_dot_without_c)
println("Minimum cost: ", minf)

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(221)
ax0.plot(x, y, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.plot(x, y_f, color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylabel(L"$B$")
#ax0.set_ylim(0, 3.5)
ax0.minorticks_on()

# Plot γ_p_dot_21
ax1 = plt.subplot(222)
ax1.plot(x, y_γ, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(x, y_γ_f, color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylabel(L"$\dot{\gamma}_{21}^{p}$ (s)$^{-1}$")
ax1.minorticks_on()

# Plot B_dot with c
ax2 = plt.subplot(223)
ax2.plot(x, y_B_dot_with_c, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(x, y_B_dot_with_c_f, color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax2.set_xlim(-25, 25)
ax2.set_xlabel(L"$x$ (mm)")
ax2.set_ylabel(L"$\dot{B}$ (s)$^{-1}$")
ax2.minorticks_on()

# Plot B_dot without c
ax3 = plt.subplot(224)
ax3.plot(x, y_B_dot_without_c, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(x, y_B_dot_without_c_f, color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.set_xlim(-25, 25)
ax3.set_xlabel(L"$x$ (mm)")
ax3.set_ylabel(L"$\dot{B}$ (s)$^{-1}$")
ax3.minorticks_on()


plt.tight_layout()
plt.show()

