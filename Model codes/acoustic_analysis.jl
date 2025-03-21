#= This is a code to take the outputs of an integration and an LSA and use them to calculate the acoustic tensor, find its zero eigenvalue (or closest approximation thereof) and associated eigenvector, and use them with the known band orientation to characteristic the predicted localisation. =#

# Import the necessary packages
using FileIO
using Einsum
using ProgressBars
using LinearAlgebra


# Import the material parameters and the bifurcation matrix
#include("nonlinear_material_parameters.jl")
include("original_CBM_material_parameters.jl")

# Import the results of the original integration and get the continuum stiffness tensor between τ and γ
load_results = load(save_folder * "integration_results.jld2")
Eep_res = load_results["Eepres"]

# Import the results of the LSA
load_results_LSA = load(save_folder * "Lambda_n_positive_results.jld2")
Λ_n_res = load_results_LSA["Λ_n_res"]
loc_truth_res = load_results_LSA["loc_truth_res"]
# Strip out the n values
n_res = Λ_n_res[2:end, :]

# Run a loop that calculates the acoustic tensor
println("Calculating the acoustic tensor:")
acoustic_tensor = zeros(3, 3, n_timesteps + 1)
for t in ProgressBar(1:n_timesteps + 1)
    # Calculate the acoustic tensor
    @einsum acoustic_tensor[i, k, t] = n_res[j, t]*Eep_res[i, j, k, l, t]*n_res[l, t]
end

# Run a loop that calculates the eigenvectors and eigenvalues of the acoustic tensor
println("Calculating the eigenvectors and eigenvalues of the acoustic tensor:")
eigenvalues = zeros(3, n_timesteps + 1)
eigenvectors = zeros(3, 3, n_timesteps + 1)
for t in ProgressBar(1:n_timesteps + 1)
    # Calculate the eigenvectors and eigenvalues
    eigenvalues[:, t], eigenvectors[:, :, t] = eigen(acoustic_tensor[:, :, t])
end

# Get the eigenvector associated with the zero (or closest to zero) eigenvalue
println("Calculating the eigenvector associated with the zero eigenvalue:")
zero_eigenvalue_eigenvector = zeros(3, n_timesteps + 1)
for t in ProgressBar(1:n_timesteps + 1)
    # Find the eigenvector associated with the zero eigenvalue
    zero_eigenvalue_eigenvector[:, t] = eigenvectors[:, findmin(abs.(eigenvalues[:, t]))[2], t]
end

# Get the product of the eigenvector with the band orientation
println("Calculating the product of the eigenvector with the band orientation:")
product_eigenvector_band_orientation = zeros(n_timesteps + 1)
for t in ProgressBar(1:n_timesteps + 1)
    # Calculate the product of the eigenvector with the band orientation
    product_eigenvector_band_orientation[t] = dot(zero_eigenvalue_eigenvector[:, t], n_res[:, t])
end