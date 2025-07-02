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


# Write a function that returns the time derivative of γ_p_21, and returns it plus the fitted cosine for B and γ_p_dot_21
function fitting_function(γ_p_21, B, time_vec)
    # Initialise the variables for the time derivatives and the fitting
    #γ_p_dot = zeros(size(γ_p_21))
    #γ_p_dot_fitted = zeros(size(γ_p_21))
    γ_p_fitted = zeros(size(γ_p_21))
    B_fitted = zeros(size(B))
    fitted_params_B = zeros(3, size(B, 2))
    fitted_params_γ = zeros(3, size(γ_p_21, 2))

    for t in ProgressBar(axes(γ_p_21, 2)[2:end])
        # Get the time derivative of γ_p_21
        #γ_p_dot[:, t] = (γ_p_21[:, t] - γ_p_21[:, t - 1])/(time_vec[t] - time_vec[t - 1])

        # Get the maximum values for the fitting
        A_B = maximum(B[:, t])
        #A_γ = maximum(γ_p_dot[:, t])
        A_γ = maximum(γ_p_21[:, t])

        # Fit the cosine to B
        if t == 2
            # Initialise the parameter guesses for the fitting
            params_B = [π/25.0, x[argmax(B[:, 100])], minimum(B[:, 100])]
            params_γ = [π/25.0, x[argmax(γ_p_21[:, 100])], minimum(γ_p_21[:, 100])]
        else
            # If this is not the first time step, we use the results of the previous time step
            params_B = fitted_params_B[:, t - 1]
            params_γ = fitted_params_γ[:, t - 1]
        end
        fitted_params_B[:, t], minf_B = fit_cosine(x, B[:, t], params_B)
        B_fitted[:, t] = cosine_func(fitted_params_B[:, t], x, A_B)

        # Fit the cosine to γ_p_dot_21
        #fitted_params_γ[:, t], minf_γ = fit_cosine(x, γ_p_dot[:, t], params_γ)
        #γ_p_dot_fitted[:, t] = cosine_func(fitted_params_γ[:, t], x, A_γ)
        fitted_params_γ[:, t], minf_γ = fit_cosine(x, γ_p_21[:, t], params_γ)
        γ_p_fitted[:, t] = cosine_func(fitted_params_γ[:, t], x, A_γ)
    end
    return B_fitted, γ_p_fitted, fitted_params_B, fitted_params_γ#γ_p_dot, B_fitted, γ_p_dot_fitted, fitted_params_B, fitted_params_γ
end


# Load the data from the JLD2 file
bc_type = "constant_confining_stress"
folder_pretag = "/scratch/ncc/data/CBM/FEM/" * bc_type * "/" * bc_type * "_"
folder_posttag = "_p_200/"
folder_centre = "zeta_0_5_chi_0_5"
folder_name = folder_pretag * folder_centre * folder_posttag
file_name = folder_name * "processed_file.jld2"
data = load(file_name)

# Various data from the JLD2 file
if bc_type == "constant_volume"
    if folder_centre == "zeta_0_0_chi_0_5" || folder_centre == "zeta_1_0_chi_0_5"
        # The last time step is miniscule and needs to be stripped in order to stop the fitting from failing
        B = data["B"][:, 1:end - 1]
        γ_p = data["γ_p"][:, :, 1:end - 1]
        time_vec = data["time_vec"][1:end - 1]
    else
        # The last time step is not miniscule, so we can keep it
        B = data["B"]
        γ_p = data["γ_p"]
        time_vec = data["time_vec"]
    end
else
    # The last time step is not miniscule, so we can keep it
    B = data["B"]
    γ_p = data["γ_p"]
    time_vec = data["time_vec"]
end

# Extract the 21 entry
γ_p_21 = abs.(γ_p[4, :, :])

# The x coordinates don't change
x = collect(range(-50/2, 50/2, size(γ_p_21, 1)))

# Call the fitting function
#γ_p_dot, B_fitted, γ_p_dot_fitted, fitted_params_B, fitted_params_γ = fitting_function(γ_p_21, B, time_vec)
B_fitted, γ_p_fitted, fitted_params_B, fitted_params_γ = fitting_function(γ_p_21, B, time_vec)

# Save the values to a JLD2 file, using a dictionary to store the results
save_file_name = folder_name * "fitting_results.jld2"
save(save_file_name, Dict("x"=>x, "B_fitted"=>B_fitted, "γ_p_fitted"=>γ_p_fitted, "fitted_params_B"=>fitted_params_B, "fitted_params_γ"=>fitted_params_γ))#"γ_p_dot"=>γ_p_dot, "γ_p_dot_fitted"=>γ_p_dot_fitted, "fitted_params_B"=>fitted_params_B, "fitted_params_γ"=>fitted_params_γ))

