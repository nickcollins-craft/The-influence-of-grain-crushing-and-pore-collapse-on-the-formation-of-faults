#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to fit a cosine to the results of a finite element simulation to obtain the width of the shear band =#
using FileIO
using JLD2
using NLopt
using ProgressMeter
using LinearAlgebra
using PyPlot


# Define the cosine function
function cosine_func(p, x, c)
    A, Λ = p
    cos_curve = (A - c)*cos.(2*π*x/Λ) .+ c
    # Anything outside the plus/minus π/2 range is set to c
    cos_curve[abs.(2*π*x/Λ) .> π/2] .= c
    return cos_curve
end


# Define the cost function to minimize
function cost_function(p, grad, x, y, c)
    residuals = y .- cosine_func(p, x, c)
    return norm(residuals)
end


# Define the fitting function
function fit_cosine(x, y, p0)
    # Force the c parameter to be the value at the edge of the system
    c = y[end]
    # Create an optimisation object
    opt = Opt(:LN_COBYLA, length(p0))
    lower_bounds = [0.75*maximum(y), 0.0001]
    upper_bounds = [1.5*maximum(y), 100.0]
    opt.lower_bounds = lower_bounds
    opt.upper_bounds = upper_bounds
    
    # Ensure initial guess respects bounds
    p0_clamped = clamp.(p0, lower_bounds, upper_bounds)

    opt.min_objective = (p, grad) -> cost_function(p, grad, x, y, c)
    opt.ftol_abs = 1e-11
    (minf, minimiser, ret) = optimize(opt, p0_clamped)
    return minimiser, minf
end


# Write a function that returns the time derivative of γ_p_21, and returns it plus the fitted cosine for B and γ_p_dot_21
function fitting_function(γ_p_21, B, y, x)
    # Initialise the variables for the time derivatives and the fitting
    γ_p_fitted = zeros(size(γ_p_21))
    B_fitted = zeros(size(B))
    fitted_params_B = zeros(2, size(B, 2))
    fitted_params_γ = zeros(2, size(γ_p_21, 2))

    # Loop through the time steps
    progress = Progress(size(γ_p_21, 2), color=:white)
    for t in axes(γ_p_21, 2)[1:end]
        # Initialise the parameter guesses for the fitting
        params_B = [maximum(B[:, t]), 5.0]
        params_γ = [maximum(γ_p_21[:, t]), 5.0]
        # Only fit if there is yield, otherwise we can leave it as zeros
        if maximum(y[:, t]) >= -1e-6
            fitted_params_B[:, t], minf_B = fit_cosine(x, B[:, t], params_B)
            B_fitted[:, t] = cosine_func(fitted_params_B[:, t], x, B[end, t])

            # Fit the cosine to γ_p_21
            fitted_params_γ[:, t], minf_γ = fit_cosine(x, γ_p_21[:, t], params_γ)
            γ_p_fitted[:, t] = cosine_func(fitted_params_γ[:, t], x, γ_p_21[end, t])
        end
        next!(progress)
    end
    return B_fitted, γ_p_fitted, fitted_params_B, fitted_params_γ
end


# Load the data from the JLD2 file
bc_list = ["constant_volume", "constant_confining_stress"]
χ_folder_posttag = "_p_200/"
χ_folder_centre = "zeta_0_5_chi_"
χ_list = ["0_0", "0_25", "0_5", "0_75", "1_0"]
p_folder_posttag = "/"
p_folder_centre = "zeta_0_5_chi_0_5_p_"
p_list = ["100", "150", "200", "250", "300"]
progress = Progress(length(bc_list)*(length(χ_list) + length(p_list)), color=:white)
for bc_type in bc_list
    script_dir = @__DIR__
    project_root = dirname(dirname(script_dir))  # Go up two levels
    data_dir = joinpath(project_root, "data", "FEM")
    # Construct the folder pretag depending on the boundary conditions
    folder_pretag = data_dir * "/" * bc_type * "/" * bc_type * "_"

    # Loop through the different χ values
    for χ in χ_list
        # Construct the folder name appropriately
        folder_centre = χ_folder_centre * χ
        folder_name = folder_pretag * folder_centre * χ_folder_posttag
        file_name = joinpath(folder_name, "processed_file.jld2")

        # Load the data
        data = load(file_name)

        # Get the right variables
        B = data["B"]
        γ_p = data["γ_p"]
        y = data["y"]

        # Extract the 21 entry
        γ_p_21 = abs.(γ_p[4, :, :])

        # The x coordinates don't change
        x = collect(range(-50/2, 50/2, size(γ_p_21, 1)))

        # Call the fitting function
        B_fitted, γ_p_fitted, fitted_params_B, fitted_params_γ = fitting_function(γ_p_21, B, y, x)

        # Save the values to a JLD2 file, using a dictionary to store the results
        save(joinpath(folder_name, "fitting_results.jld2"), Dict("x"=>x, "B_fitted"=>B_fitted, "γ_p_fitted"=>γ_p_fitted, "fitted_params_B"=>fitted_params_B, "fitted_params_γ"=>fitted_params_γ))
        next!(progress)
    end

    # Loop through the different p values
    for p in p_list
        # Construct the folder name appropriately
        folder_centre = p_folder_centre * p
        folder_name = folder_pretag * folder_centre * "/"
        file_name = joinpath(folder_name, "processed_file.jld2")

        # Load the data
        data = load(file_name)

        # Get the right variables
        B = data["B"]
        γ_p = data["γ_p"]
        y = data["y"]

        # Extract the 21 entry
        γ_p_21 = abs.(γ_p[4, :, :])

        # The x coordinates don't change
        x = collect(range(-50/2, 50/2, size(γ_p_21, 1)))

        # Call the fitting function
        B_fitted, γ_p_fitted, fitted_params_B, fitted_params_γ = fitting_function(γ_p_21, B, y, x)

        # Save the values to a JLD2 file, using a dictionary to store the results
        save(joinpath(folder_name, "fitting_results.jld2"), Dict("x"=>x, "B_fitted"=>B_fitted, "γ_p_fitted"=>γ_p_fitted, "fitted_params_B"=>fitted_params_B, "fitted_params_γ"=>fitted_params_γ))
        next!(progress)
    end
end
