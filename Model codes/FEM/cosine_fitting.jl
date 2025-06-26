#= This is a code to fit a cosine to the results of a finite element simulation to obtain the width of the shear band =#
using FileIO
using JLD2
using NLopt
using PyPlot
using LaTeXStrings
using ProgressBars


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


# Write a function that returns the time derivative of γ_t_21, and returns it plus the fitted cosine for B and γ_t_dot_21
function fitting_function(γ_t_21, B, Δt)
    # Initialise the variables for the time derivatives and the fitting
    γ_t_dot = zeros(size(γ_t_21))
    γ_t_dot_fitted = zeros(size(γ_t_21))
    B_fitted = zeros(size(B))
    fitted_params_B = zeros(3, size(B, 2))
    fitted_params_γ = zeros(3, size(γ_t_21, 2))
    # Initialise the parameter guesses for the fitting
    params_B = [4π/100.0, x[argmax(B[:, 100])], minimum(B[:, 100])]
    params_γ = [4π/100.0, x[argmax(γ_t_21[:, 100])], minimum(γ_t_21[:, 100])]

    for t in ProgressBar(axes(γ_t_21, 2)[2:end])
        # Get the time derivative of γ_t_21
        γ_t_dot[:, t] = (γ_t_21[:, t] - γ_t_21[:, t - 1])/Δt

        # Get the maximum values for the fitting
        A_B = maximum(B[:, t])
        A_γ = maximum(γ_t_dot[:, t])

        # Fit the cosine to B
        fitted_params_B[:, t], minf_B = fit_cosine(x, B[:, t], params_B)
        B_fitted[:, t] = cosine_func(fitted_params_B[:, t], x, A_B)

        # Fit the cosine to γ_t_dot_21
        fitted_params_γ[:, t], minf_γ = fit_cosine(x, γ_t_dot[:, t], params_γ)
        γ_t_dot_fitted[:, t] = cosine_func(fitted_params_γ[:, t], x, A_γ)
    end
    return γ_t_dot, B_fitted, γ_t_dot_fitted, fitted_params_B, fitted_params_γ
end


# Load the data from the JLD2 file
folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_1_0_p_200/"
file_name = folder_name * "processed_file.jld2"
data = load(file_name)

# Various data from the JLD2 file
B = data["B"]
γ_t = data["γ_t"]
λ = data["λ"]

# Extract the 21 entry
γ_t_21 = abs.(γ_t[4, :, :])

# The x coordinates don't change
x = collect(range(-50/2, 50/2, size(γ_t_21, 1)))

# Calculate the size of Δt
Δt = 1.0/(size(γ_t_21, 2) - 1)  # Assuming the second dimension is time, and we have to take off 1 because we have a t=0 entry

# Call the fitting function
γ_t_dot, B_fitted, γ_t_dot_fitted, fitted_params_B, fitted_params_γ = fitting_function(γ_t_21, B, Δt)

# Save the values to a JLD2 file, using a dictionary to store the results
save_file_name = folder_name * "fitting_results.jld2"
save(save_file_name, Dict("x"=>x, "B_fitted"=>B_fitted, "γ_t_dot"=>γ_t_dot, "γ_t_dot_fitted"=>γ_t_dot_fitted, "fitted_params_B"=>fitted_params_B, "fitted_params_γ"=>fitted_params_γ))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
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
ax0 = plt.subplot(121)
ax0.plot(x, B[:, 100], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.plot(x, B_fitted[:, end], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylabel(L"$B$")
#ax0.set_ylim(0, 3.5)
ax0.minorticks_on()

# Plot γ_t_dot_21
ax1 = plt.subplot(122)
ax1.plot(x, γ_t_dot[:, end], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(x, γ_t_dot_fitted[:, end], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylabel(L"$\dot{\gamma}_{21}$ (s)$^{-1}$")
ax1.minorticks_on()

plt.tight_layout()
plt.show()

