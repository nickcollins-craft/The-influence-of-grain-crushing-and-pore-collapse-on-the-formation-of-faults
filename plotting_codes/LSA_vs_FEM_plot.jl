#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to compare the localisation predictions of the LSA and the inferred values from the FEM =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "discussion")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "LSA_vs_FEM_comparison.pdf")

# Specify where the constant volume data is loaded from
load_folder_χ_cv = joinpath(project_root, "data", "constant_volume_shear", "zeta_0.5_chi_")
shared_posttag_integration_χ_cv = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_χ_cv = "_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_χ_cv = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_")
shared_posttag_FEM_χ_cv = "_p_200/"
load_folder_p_cv = joinpath(project_root, "data", "constant_volume_shear", "zeta_0.5_chi_0.5_p_initial_")
shared_posttag_integration_p_cv = "/integration_results.jld2"
shared_posttag_localisation_p_cv = "/Lambda_n_results.jld2"
load_folder_FEM_p_cv = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_0_5_p_")

# Load the results of the LSA for χ
mech_result_0_0_χ_cv = load(load_folder_χ_cv * "0.0" * shared_posttag_integration_χ_cv)
loc_result_0_0_χ_cv = load(load_folder_χ_cv * "0.0" * shared_posttag_localisation_χ_cv)
loc_truths_0_0_χ_cv = loc_result_0_0_χ_cv["loc_truth_res"]
Λ_0_0_χ_cv = loc_result_0_0_χ_cv["Λ_n_res"][1, :]
mech_result_0_25_χ_cv = load(load_folder_χ_cv * "0.25" * shared_posttag_integration_χ_cv)
loc_result_0_25_χ_cv = load(load_folder_χ_cv * "0.25" * shared_posttag_localisation_χ_cv)
loc_truths_0_25_χ_cv = loc_result_0_25_χ_cv["loc_truth_res"]
Λ_0_25_χ_cv = loc_result_0_25_χ_cv["Λ_n_res"][1, :]
mech_result_0_5_χ_cv = load(load_folder_χ_cv * "0.5" * shared_posttag_integration_χ_cv)
loc_result_0_5_χ_cv = load(load_folder_χ_cv * "0.5" * shared_posttag_localisation_χ_cv)
loc_truths_0_5_χ_cv = loc_result_0_5_χ_cv["loc_truth_res"]
Λ_0_5_χ_cv = loc_result_0_5_χ_cv["Λ_n_res"][1, :]
mech_result_0_75_χ_cv = load(load_folder_χ_cv * "0.75" * shared_posttag_integration_χ_cv)
loc_result_0_75_χ_cv = load(load_folder_χ_cv * "0.75" * shared_posttag_localisation_χ_cv)
loc_truths_0_75_χ_cv = loc_result_0_75_χ_cv["loc_truth_res"]
Λ_0_75_χ_cv = loc_result_0_75_χ_cv["Λ_n_res"][1, :]
mech_result_1_0_χ_cv = load(load_folder_χ_cv * "1.0" * shared_posttag_integration_χ_cv)
loc_result_1_0_χ_cv = load(load_folder_χ_cv * "1.0" * shared_posttag_localisation_χ_cv)
loc_truths_1_0_χ_cv = loc_result_1_0_χ_cv["loc_truth_res"]
Λ_1_0_χ_cv = loc_result_1_0_χ_cv["Λ_n_res"][1, :]
# Load the results of the LSA for p
mech_result_100_p_cv = load(load_folder_p_cv * "100.0" * shared_posttag_integration_p_cv)
loc_result_100_p_cv = load(load_folder_p_cv * "100.0" * shared_posttag_localisation_p_cv)
loc_truths_100_p_cv = loc_result_100_p_cv["loc_truth_res"]
Λ_100_p_cv = loc_result_100_p_cv["Λ_n_res"][1, :]
mech_result_150_p_cv = load(load_folder_p_cv * "150.0" * shared_posttag_integration_p_cv)
loc_result_150_p_cv = load(load_folder_p_cv * "150.0" * shared_posttag_localisation_p_cv)
loc_truths_150_p_cv = loc_result_150_p_cv["loc_truth_res"]
Λ_150_p_cv = loc_result_150_p_cv["Λ_n_res"][1, :]
mech_result_200_p_cv = load(load_folder_p_cv * "200.0" * shared_posttag_integration_p_cv)
loc_result_200_p_cv = load(load_folder_p_cv * "200.0" * shared_posttag_localisation_p_cv)
loc_truths_200_p_cv = loc_result_200_p_cv["loc_truth_res"]
Λ_200_p_cv = loc_result_200_p_cv["Λ_n_res"][1, :]
mech_result_250_p_cv = load(load_folder_p_cv * "250.0" * shared_posttag_integration_p_cv)
loc_result_250_p_cv = load(load_folder_p_cv * "250.0" * shared_posttag_localisation_p_cv)
loc_truths_250_p_cv = loc_result_250_p_cv["loc_truth_res"]
Λ_250_p_cv = loc_result_250_p_cv["Λ_n_res"][1, :]
mech_result_300_p_cv = load(load_folder_p_cv * "300.0" * shared_posttag_integration_p_cv)
loc_result_300_p_cv = load(load_folder_p_cv * "300.0" * shared_posttag_localisation_p_cv)
loc_truths_300_p_cv = loc_result_300_p_cv["loc_truth_res"]
Λ_300_p_cv = loc_result_300_p_cv["Λ_n_res"][1, :]

# Load the results of the finite element simulations for χ
fitting_results_χ_0_0_cv = load(load_folder_FEM_χ_cv * "0_0" * shared_posttag_FEM_χ_cv * "fitting_results.jld2")
fitting_results_χ_0_25_cv = load(load_folder_FEM_χ_cv * "0_25" * shared_posttag_FEM_χ_cv * "fitting_results.jld2")
fitting_results_χ_0_5_cv = load(load_folder_FEM_χ_cv * "0_5" * shared_posttag_FEM_χ_cv * "fitting_results.jld2")
fitting_results_χ_0_75_cv = load(load_folder_FEM_χ_cv * "0_75" * shared_posttag_FEM_χ_cv * "fitting_results.jld2")
fitting_results_χ_1_0_cv = load(load_folder_FEM_χ_cv * "1_0" * shared_posttag_FEM_χ_cv * "fitting_results.jld2")
processed_file_χ_0_0_cv = load(load_folder_FEM_χ_cv * "0_0" * shared_posttag_FEM_χ_cv * "processed_file.jld2")
processed_file_χ_0_25_cv = load(load_folder_FEM_χ_cv * "0_25" * shared_posttag_FEM_χ_cv * "processed_file.jld2")
processed_file_χ_0_5_cv = load(load_folder_FEM_χ_cv * "0_5" * shared_posttag_FEM_χ_cv * "processed_file.jld2")
processed_file_χ_0_75_cv = load(load_folder_FEM_χ_cv * "0_75" * shared_posttag_FEM_χ_cv * "processed_file.jld2")
processed_file_χ_1_0_cv = load(load_folder_FEM_χ_cv * "1_0" * shared_posttag_FEM_χ_cv * "processed_file.jld2")

# Load the results of the finite element simulations for p
fitting_results_p_100_cv = load(load_folder_FEM_p_cv * "100" * "/fitting_results.jld2")
fitting_results_p_150_cv = load(load_folder_FEM_p_cv * "150" * "/fitting_results.jld2")
fitting_results_p_200_cv = load(load_folder_FEM_p_cv * "200" * "/fitting_results.jld2")
fitting_results_p_250_cv = load(load_folder_FEM_p_cv * "250" * "/fitting_results.jld2")
fitting_results_p_300_cv = load(load_folder_FEM_p_cv * "300" * "/fitting_results.jld2")
processed_file_p_100_cv = load(load_folder_FEM_p_cv * "100" * "/processed_file.jld2")
processed_file_p_150_cv = load(load_folder_FEM_p_cv * "150" * "/processed_file.jld2")
processed_file_p_200_cv = load(load_folder_FEM_p_cv * "200" * "/processed_file.jld2")
processed_file_p_250_cv = load(load_folder_FEM_p_cv * "250" * "/processed_file.jld2")
processed_file_p_300_cv = load(load_folder_FEM_p_cv * "300" * "/processed_file.jld2")


# Post-process the localisation results to find the first point where the localisation is true
loc_0_instant_χ_cv = findfirst(loc_truths_0_0_χ_cv .== true)
loc_0_25_instant_χ_cv = findfirst(loc_truths_0_25_χ_cv .== true)
loc_0_5_instant_χ_cv = findfirst(loc_truths_0_5_χ_cv .== true)
loc_0_75_instant_χ_cv = findfirst(loc_truths_0_75_χ_cv .== true)
loc_1_instant_χ_cv = findfirst(loc_truths_1_0_χ_cv .== true)
loc_100_instant_p_cv = findfirst(loc_truths_100_p_cv .== true)
loc_150_instant_p_cv = findfirst(loc_truths_150_p_cv .== true)
loc_200_instant_p_cv = findfirst(loc_truths_200_p_cv .== true)
loc_250_instant_p_cv = findfirst(loc_truths_250_p_cv .== true)
loc_300_instant_p_cv = findfirst(loc_truths_300_p_cv .== true)

# Post-process the FEM results for χ to find the first point where we can reasonably assume that the localisation is true
band_thickness_χ_0_0_B_cv = fitting_results_χ_0_0_cv["fitted_params_B"][2, :]./2
band_thickness_χ_0_0_γ_cv = fitting_results_χ_0_0_cv["fitted_params_γ"][2, :]./2
band_thickness_χ_0_25_B_cv = fitting_results_χ_0_25_cv["fitted_params_B"][2, :]./2
band_thickness_χ_0_25_γ_cv = fitting_results_χ_0_25_cv["fitted_params_γ"][2, :]./2
band_thickness_χ_0_5_B_cv = fitting_results_χ_0_5_cv["fitted_params_B"][2, :]./2
band_thickness_χ_0_5_γ_cv = fitting_results_χ_0_5_cv["fitted_params_γ"][2, :]./2
band_thickness_χ_0_75_B_cv = fitting_results_χ_0_75_cv["fitted_params_B"][2, :]./2
band_thickness_χ_0_75_γ_cv = fitting_results_χ_0_75_cv["fitted_params_γ"][2, :]./2
band_thickness_χ_1_0_B_cv = fitting_results_χ_1_0_cv["fitted_params_B"][2, :]./2
band_thickness_χ_1_0_γ_cv = fitting_results_χ_1_0_cv["fitted_params_γ"][2, :]./2
initial_thickness_χ_0_0_B_cv = band_thickness_χ_0_0_B_cv[5]
initial_thickness_χ_0_0_γ_cv = band_thickness_χ_0_0_γ_cv[5]
initial_thickness_χ_0_25_B_cv = band_thickness_χ_0_25_B_cv[5]
initial_thickness_χ_0_25_γ_cv = band_thickness_χ_0_25_γ_cv[5]
initial_thickness_χ_0_5_B_cv = band_thickness_χ_0_5_B_cv[5]
initial_thickness_χ_0_5_γ_cv = band_thickness_χ_0_5_γ_cv[5]
initial_thickness_χ_0_75_B_cv = band_thickness_χ_0_75_B_cv[5]
initial_thickness_χ_0_75_γ_cv = band_thickness_χ_0_75_γ_cv[5]
initial_thickness_χ_1_0_B_cv = band_thickness_χ_1_0_B_cv[6]
initial_thickness_χ_1_0_γ_cv = band_thickness_χ_1_0_γ_cv[6]
time_vec_χ_0_0_cv = processed_file_χ_0_0_cv["time_vec"]
time_vec_χ_0_25_cv = processed_file_χ_0_25_cv["time_vec"]
time_vec_χ_0_5_cv = processed_file_χ_0_5_cv["time_vec"]
time_vec_χ_0_75_cv = processed_file_χ_0_75_cv["time_vec"]
time_vec_χ_1_0_cv = processed_file_χ_1_0_cv["time_vec"]
Δγ_FEM_χ_0_0_cv = zeros(length(time_vec_χ_0_0_cv))
Δγ_FEM_χ_0_25_cv = zeros(length(time_vec_χ_0_25_cv))
Δγ_FEM_χ_0_5_cv = zeros(length(time_vec_χ_0_5_cv))
Δγ_FEM_χ_0_75_cv = zeros(length(time_vec_χ_0_75_cv))
Δγ_FEM_χ_1_0_cv = zeros(length(time_vec_χ_1_0_cv))
for t in eachindex(time_vec_χ_0_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_0_cv[t] = 0.2*time_vec_χ_0_0_cv[t]/maximum(time_vec_χ_0_0_cv)
end
for t in eachindex(time_vec_χ_0_25_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_25_cv[t] = 0.2*time_vec_χ_0_25_cv[t]/maximum(time_vec_χ_0_25_cv)
end
for t in eachindex(time_vec_χ_0_5_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_5_cv[t] = 0.2*time_vec_χ_0_5_cv[t]/maximum(time_vec_χ_0_5_cv)
end
for t in eachindex(time_vec_χ_0_75_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_75_cv[t] = 0.2*time_vec_χ_0_75_cv[t]/maximum(time_vec_χ_0_75_cv)
end
for t in eachindex(time_vec_χ_1_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_1_0_cv[t] = 0.2*time_vec_χ_1_0_cv[t]/maximum(time_vec_χ_1_0_cv)
end

# Post-process the FEM results for p to find the first point where we can reasonably assume that the localisation is true
band_thickness_p_100_B_cv = fitting_results_p_100_cv["fitted_params_B"][2, :]./2
band_thickness_p_100_γ_cv = fitting_results_p_100_cv["fitted_params_γ"][2, :]./2
band_thickness_p_150_B_cv = fitting_results_p_150_cv["fitted_params_B"][2, :]./2
band_thickness_p_150_γ_cv = fitting_results_p_150_cv["fitted_params_γ"][2, :]./2
band_thickness_p_200_B_cv = fitting_results_p_200_cv["fitted_params_B"][2, :]./2
band_thickness_p_200_γ_cv = fitting_results_p_200_cv["fitted_params_γ"][2, :]./2
band_thickness_p_250_B_cv = fitting_results_p_250_cv["fitted_params_B"][2, :]./2
band_thickness_p_250_γ_cv = fitting_results_p_250_cv["fitted_params_γ"][2, :]./2
band_thickness_p_300_B_cv = fitting_results_p_300_cv["fitted_params_B"][2, :]./2
band_thickness_p_300_γ_cv = fitting_results_p_300_cv["fitted_params_γ"][2, :]./2
initial_thickness_p_100_B_cv = band_thickness_p_100_B_cv[5]
initial_thickness_p_100_γ_cv = band_thickness_p_100_γ_cv[5]
initial_thickness_p_150_B_cv = band_thickness_p_150_B_cv[5]
initial_thickness_p_150_γ_cv = band_thickness_p_150_γ_cv[5]
initial_thickness_p_200_B_cv = band_thickness_p_200_B_cv[6]
initial_thickness_p_200_γ_cv = band_thickness_p_200_γ_cv[6]
initial_thickness_p_250_B_cv = band_thickness_p_250_B_cv[8]
initial_thickness_p_250_γ_cv = band_thickness_p_250_γ_cv[8]
initial_thickness_p_300_B_cv = band_thickness_p_300_B_cv[8]
initial_thickness_p_300_γ_cv = band_thickness_p_300_γ_cv[8]
time_vec_p_100_cv = processed_file_p_100_cv["time_vec"]
time_vec_p_150_cv = processed_file_p_150_cv["time_vec"]
time_vec_p_200_cv = processed_file_p_200_cv["time_vec"]
time_vec_p_250_cv = processed_file_p_250_cv["time_vec"]
time_vec_p_300_cv = processed_file_p_300_cv["time_vec"]
Δγ_FEM_p_100_cv = zeros(length(time_vec_p_100_cv))
Δγ_FEM_p_150_cv = zeros(length(time_vec_p_150_cv))
Δγ_FEM_p_200_cv = zeros(length(time_vec_p_200_cv))
Δγ_FEM_p_250_cv = zeros(length(time_vec_p_250_cv))
Δγ_FEM_p_300_cv = zeros(length(time_vec_p_300_cv))
for t in eachindex(time_vec_p_100_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_p_100_cv[t] = 0.2*time_vec_p_100_cv[t]/maximum(time_vec_p_100_cv)
end
for t in eachindex(time_vec_p_150_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_p_150_cv[t] = 0.2*time_vec_p_150_cv[t]/maximum(time_vec_p_150_cv)
end
for t in eachindex(time_vec_p_200_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_p_200_cv[t] = 0.2*time_vec_p_200_cv[t]/maximum(time_vec_p_200_cv)
end
for t in eachindex(time_vec_p_250_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_p_250_cv[t] = 0.2*time_vec_p_250_cv[t]/maximum(time_vec_p_250_cv)
end
for t in eachindex(time_vec_p_300_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_p_300_cv[t] = 0.2*time_vec_p_300_cv[t]/maximum(time_vec_p_300_cv)
end


# Specify where the constant confining stress data is loaded from
load_folder_χ_ccs = joinpath(project_root, "data", "constant_confining_stress_shear", "zeta_0.5_chi_")
shared_posttag_integration_χ_ccs = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_χ_ccs = "_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_χ_ccs = joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_chi_")
shared_posttag_FEM_χ_ccs = "_p_200/"
load_folder_p_ccs = joinpath(project_root, "data", "constant_confining_stress_shear", "zeta_0.5_chi_0.5_p_initial_")
shared_posttag_integration_p_ccs = "/integration_results.jld2"
shared_posttag_localisation_p_ccs = "/Lambda_n_results.jld2"
load_folder_FEM_p_ccs = joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_chi_0_5_p_")

# Load the results of the LSA for χ
mech_result_0_0_χ_ccs = load(load_folder_χ_ccs * "0.0" * shared_posttag_integration_χ_ccs)
loc_result_0_0_χ_ccs = load(load_folder_χ_ccs * "0.0" * shared_posttag_localisation_χ_ccs)
loc_truths_0_0_χ_ccs = loc_result_0_0_χ_ccs["loc_truth_res"]
Λ_0_0_χ_ccs = loc_result_0_0_χ_ccs["Λ_n_res"][1, :]
mech_result_0_25_χ_ccs = load(load_folder_χ_ccs * "0.25" * shared_posttag_integration_χ_ccs)
loc_result_0_25_χ_ccs = load(load_folder_χ_ccs * "0.25" * shared_posttag_localisation_χ_ccs)
loc_truths_0_25_χ_ccs = loc_result_0_25_χ_ccs["loc_truth_res"]
Λ_0_25_χ_ccs = loc_result_0_25_χ_ccs["Λ_n_res"][1, :]
mech_result_0_5_χ_ccs = load(load_folder_χ_ccs * "0.5" * shared_posttag_integration_χ_ccs)
loc_result_0_5_χ_ccs = load(load_folder_χ_ccs * "0.5" * shared_posttag_localisation_χ_ccs)
loc_truths_0_5_χ_ccs = loc_result_0_5_χ_ccs["loc_truth_res"]
Λ_0_5_χ_ccs = loc_result_0_5_χ_ccs["Λ_n_res"][1, :]
mech_result_χ_0_75_ccs = load(load_folder_χ_ccs * "0.75" * shared_posttag_integration_χ_ccs)
loc_result_0_75_χ_ccs = load(load_folder_χ_ccs * "0.75" * shared_posttag_localisation_χ_ccs)
loc_truths_0_75_χ_ccs = loc_result_0_75_χ_ccs["loc_truth_res"]
Λ_0_75_χ_ccs = loc_result_0_75_χ_ccs["Λ_n_res"][1, :]
mech_result_1_0_χ_ccs = load(load_folder_χ_ccs * "1.0" * shared_posttag_integration_χ_ccs)
loc_result_1_0_χ_ccs = load(load_folder_χ_ccs * "1.0" * shared_posttag_localisation_χ_ccs)
loc_truths_1_0_χ_ccs = loc_result_1_0_χ_ccs["loc_truth_res"]
Λ_1_0_χ_ccs = loc_result_1_0_χ_ccs["Λ_n_res"][1, :]
# Load the results of the LSA for p
mech_result_100_p_ccs = load(load_folder_p_ccs * "100.0" * shared_posttag_integration_p_ccs)
loc_result_100_p_ccs = load(load_folder_p_ccs * "100.0" * shared_posttag_localisation_p_ccs)
loc_truths_100_p_ccs = loc_result_100_p_ccs["loc_truth_res"]
Λ_100_p_ccs = loc_result_100_p_ccs["Λ_n_res"][1, :]
mech_result_150_p_ccs = load(load_folder_p_ccs * "150.0" * shared_posttag_integration_p_ccs)
loc_result_150_p_ccs = load(load_folder_p_ccs * "150.0" * shared_posttag_localisation_p_ccs)
loc_truths_150_p_ccs = loc_result_150_p_ccs["loc_truth_res"]
Λ_150_p_ccs = loc_result_150_p_ccs["Λ_n_res"][1, :]
mech_result_200_p_ccs = load(load_folder_p_ccs * "200.0" * shared_posttag_integration_p_ccs)
loc_result_200_p_ccs = load(load_folder_p_ccs * "200.0" * shared_posttag_localisation_p_ccs)
loc_truths_200_p_ccs = loc_result_200_p_ccs["loc_truth_res"]
Λ_200_p_ccs = loc_result_200_p_ccs["Λ_n_res"][1, :]
mech_result_250_p_ccs = load(load_folder_p_ccs * "250.0" * shared_posttag_integration_p_ccs)
loc_result_250_p_ccs = load(load_folder_p_ccs * "250.0" * shared_posttag_localisation_p_ccs)
loc_truths_250_p_ccs = loc_result_250_p_ccs["loc_truth_res"]
Λ_250_p_ccs = loc_result_250_p_ccs["Λ_n_res"][1, :]
mech_result_300_p_ccs = load(load_folder_p_ccs * "300.0" * shared_posttag_integration_p_ccs)
loc_result_300_p_ccs = load(load_folder_p_ccs * "300.0" * shared_posttag_localisation_p_ccs)
loc_truths_300_p_ccs = loc_result_300_p_ccs["loc_truth_res"]
Λ_300_p_ccs = loc_result_300_p_ccs["Λ_n_res"][1, :]

# Load the results of the finite element simulations for χ
fitting_results_χ_0_0_ccs = load(load_folder_FEM_χ_ccs * "0_0" * shared_posttag_FEM_χ_ccs * "fitting_results.jld2")
fitting_results_χ_0_25_ccs = load(load_folder_FEM_χ_ccs * "0_25" * shared_posttag_FEM_χ_ccs * "fitting_results.jld2")
fitting_results_χ_0_5_ccs = load(load_folder_FEM_χ_ccs * "0_5" * shared_posttag_FEM_χ_ccs * "fitting_results.jld2")
fitting_results_χ_0_75_ccs = load(load_folder_FEM_χ_ccs * "0_75" * shared_posttag_FEM_χ_ccs * "fitting_results.jld2")
fitting_results_χ_1_0_ccs = load(load_folder_FEM_χ_ccs * "1_0" * shared_posttag_FEM_χ_ccs * "fitting_results.jld2")
processed_file_χ_0_0_ccs = load(load_folder_FEM_χ_ccs * "0_0" * shared_posttag_FEM_χ_ccs * "processed_file.jld2")
processed_file_χ_0_25_ccs = load(load_folder_FEM_χ_ccs * "0_25" * shared_posttag_FEM_χ_ccs * "processed_file.jld2")
processed_file_χ_0_5_ccs = load(load_folder_FEM_χ_ccs * "0_5" * shared_posttag_FEM_χ_ccs * "processed_file.jld2")
processed_file_χ_0_75_ccs = load(load_folder_FEM_χ_ccs * "0_75" * shared_posttag_FEM_χ_ccs * "processed_file.jld2")
processed_file_χ_1_0_ccs = load(load_folder_FEM_χ_ccs * "1_0" * shared_posttag_FEM_χ_ccs * "processed_file.jld2")

# Load the results of the finite element simulations for p
fitting_results_p_100_ccs = load(load_folder_FEM_p_ccs * "100" * "/fitting_results.jld2")
fitting_results_p_150_ccs = load(load_folder_FEM_p_ccs * "150" * "/fitting_results.jld2")
fitting_results_p_200_ccs = load(load_folder_FEM_p_ccs * "200" * "/fitting_results.jld2")
fitting_results_p_250_ccs = load(load_folder_FEM_p_ccs * "250" * "/fitting_results.jld2")
fitting_results_p_300_ccs = load(load_folder_FEM_p_ccs * "300" * "/fitting_results.jld2")
processed_file_p_100_ccs = load(load_folder_FEM_p_ccs * "100" * "/processed_file.jld2")
processed_file_p_150_ccs = load(load_folder_FEM_p_ccs * "150" * "/processed_file.jld2")
processed_file_p_200_ccs = load(load_folder_FEM_p_ccs * "200" * "/processed_file.jld2")
processed_file_p_250_ccs = load(load_folder_FEM_p_ccs * "250" * "/processed_file.jld2")
processed_file_p_300_ccs = load(load_folder_FEM_p_ccs * "300" * "/processed_file.jld2")


# Post-process the localisation results to find the first point where the localisation is true
loc_0_instant_χ_ccs = findfirst(loc_truths_0_0_χ_ccs .== true)
loc_0_25_instant_χ_ccs = findfirst(loc_truths_0_25_χ_ccs .== true)
loc_0_5_instant_χ_ccs = findfirst(loc_truths_0_5_χ_ccs .== true)
loc_0_75_instant_χ_ccs = findfirst(loc_truths_0_75_χ_ccs .== true)
loc_1_instant_χ_ccs = findfirst(loc_truths_1_0_χ_ccs .== true)
loc_100_instant_p_ccs = findfirst(loc_truths_100_p_ccs .== true)
loc_150_instant_p_ccs = findfirst(loc_truths_150_p_ccs .== true)
loc_200_instant_p_ccs = findfirst(loc_truths_200_p_ccs .== true)
loc_250_instant_p_ccs = findfirst(loc_truths_250_p_ccs .== true)
loc_300_instant_p_ccs = findfirst(loc_truths_300_p_ccs .== true)


# Post-process the FEM results for χ to find the first point where we can reasonably assume that the localisation is true, and also the point at which the boundaries are taken to be interfering in the fitting
band_thickness_χ_0_0_B_ccs = fitting_results_χ_0_0_ccs["fitted_params_B"][2, :]./2
band_thickness_χ_0_0_γ_ccs = fitting_results_χ_0_0_ccs["fitted_params_γ"][2, :]./2
band_thickness_χ_0_25_B_ccs = fitting_results_χ_0_25_ccs["fitted_params_B"][2, :]./2
band_thickness_χ_0_25_γ_ccs = fitting_results_χ_0_25_ccs["fitted_params_γ"][2, :]./2
band_thickness_χ_0_5_B_ccs = fitting_results_χ_0_5_ccs["fitted_params_B"][2, :]./2
band_thickness_χ_0_5_γ_ccs = fitting_results_χ_0_5_ccs["fitted_params_γ"][2, :]./2
band_thickness_χ_0_75_B_ccs = fitting_results_χ_0_75_ccs["fitted_params_B"][2, :]./2
band_thickness_χ_0_75_γ_ccs = fitting_results_χ_0_75_ccs["fitted_params_γ"][2, :]./2
band_thickness_χ_1_0_B_ccs = fitting_results_χ_1_0_ccs["fitted_params_B"][2, :]./2
band_thickness_χ_1_0_γ_ccs = fitting_results_χ_1_0_ccs["fitted_params_γ"][2, :]./2
initial_thickness_χ_0_0_B_ccs = band_thickness_χ_0_0_B_ccs[5]
initial_thickness_χ_0_0_γ_ccs = band_thickness_χ_0_0_γ_ccs[5]
initial_thickness_χ_0_25_B_ccs = band_thickness_χ_0_25_B_ccs[5]
initial_thickness_χ_0_25_γ_ccs = band_thickness_χ_0_25_γ_ccs[5]
initial_thickness_χ_0_5_B_ccs = band_thickness_χ_0_5_B_ccs[6]
initial_thickness_χ_0_5_γ_ccs = band_thickness_χ_0_5_γ_ccs[6]
initial_thickness_χ_0_75_B_ccs = band_thickness_χ_0_75_B_ccs[6]
initial_thickness_χ_0_75_γ_ccs = band_thickness_χ_0_75_γ_ccs[6]
initial_thickness_χ_1_0_B_ccs = band_thickness_χ_1_0_B_ccs[6]
initial_thickness_χ_1_0_γ_ccs = band_thickness_χ_1_0_γ_ccs[6]
time_vec_χ_0_0_ccs = processed_file_χ_0_0_ccs["time_vec"]
time_vec_χ_0_25_ccs = processed_file_χ_0_25_ccs["time_vec"]
time_vec_χ_0_5_ccs = processed_file_χ_0_5_ccs["time_vec"]
time_vec_χ_0_75_ccs = processed_file_χ_0_75_ccs["time_vec"]
time_vec_χ_1_0_ccs = processed_file_χ_1_0_ccs["time_vec"]
Δγ_FEM_χ_0_0_ccs = zeros(length(time_vec_χ_0_0_ccs))
Δγ_FEM_χ_0_25_ccs = zeros(length(time_vec_χ_0_25_ccs))
Δγ_FEM_χ_0_5_ccs = zeros(length(time_vec_χ_0_5_ccs))
Δγ_FEM_χ_0_75_ccs = zeros(length(time_vec_χ_0_75_ccs))
Δγ_FEM_χ_1_0_ccs = zeros(length(time_vec_χ_1_0_ccs))
for t in eachindex(time_vec_χ_0_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_0_ccs[t] = 0.2*time_vec_χ_0_0_ccs[t]/maximum(time_vec_χ_0_0_ccs)
end
for t in eachindex(time_vec_χ_0_25_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_25_ccs[t] = 0.2*time_vec_χ_0_25_ccs[t]/maximum(time_vec_χ_0_25_ccs)
end
for t in eachindex(time_vec_χ_0_5_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_5_ccs[t] = 0.2*time_vec_χ_0_5_ccs[t]/maximum(time_vec_χ_0_5_ccs)
end
for t in eachindex(time_vec_χ_0_75_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_0_75_ccs[t] = 0.2*time_vec_χ_0_75_ccs[t]/maximum(time_vec_χ_0_75_ccs)
end
for t in eachindex(time_vec_χ_1_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_χ_1_0_ccs[t] = 0.2*time_vec_χ_1_0_ccs[t]/maximum(time_vec_χ_1_0_ccs)
end
# We find the points at which the boundaries are interfering in the fitting (we know for χ=1 that this does not occur)
last_point_χ_0_0_B_ccs = findfirst(band_thickness_χ_0_0_B_ccs[2:end] .>= 50.0)
last_point_χ_0_0_γ_ccs = findfirst(band_thickness_χ_0_0_γ_ccs[2:end] .>= 50.0)
last_point_χ_0_25_B_ccs = findfirst(band_thickness_χ_0_25_B_ccs[2:end] .>= 50.0)
last_point_χ_0_25_γ_ccs = findfirst(band_thickness_χ_0_25_γ_ccs[2:end] .>= 50.0)
last_point_χ_0_5_B_ccs = findfirst(band_thickness_χ_0_5_B_ccs[2:end] .>= 50.0)
last_point_χ_0_5_γ_ccs = findfirst(band_thickness_χ_0_5_γ_ccs[2:end] .>= 50.0)


# Post-process the FEM results for p to find the first point where we can reasonably assume that the localisation is true
band_thickness_p_100_B_ccs = fitting_results_p_100_ccs["fitted_params_B"][2, :]./2
band_thickness_p_100_γ_ccs = fitting_results_p_100_ccs["fitted_params_γ"][2, :]./2
band_thickness_p_150_B_ccs = fitting_results_p_150_ccs["fitted_params_B"][2, :]./2
band_thickness_p_150_γ_ccs = fitting_results_p_150_ccs["fitted_params_γ"][2, :]./2
band_thickness_p_200_B_ccs = fitting_results_p_200_ccs["fitted_params_B"][2, :]./2
band_thickness_p_200_γ_ccs = fitting_results_p_200_ccs["fitted_params_γ"][2, :]./2
band_thickness_p_250_B_ccs = fitting_results_p_250_ccs["fitted_params_B"][2, :]./2
band_thickness_p_250_γ_ccs = fitting_results_p_250_ccs["fitted_params_γ"][2, :]./2
band_thickness_p_300_B_ccs = fitting_results_p_300_ccs["fitted_params_B"][2, :]./2
band_thickness_p_300_γ_ccs = fitting_results_p_300_ccs["fitted_params_γ"][2, :]./2
initial_thickness_p_100_B_ccs = band_thickness_p_100_B_ccs[4]
initial_thickness_p_100_γ_ccs = band_thickness_p_100_γ_ccs[4]
initial_thickness_p_150_B_ccs = band_thickness_p_150_B_ccs[6]
initial_thickness_p_150_γ_ccs = band_thickness_p_150_γ_ccs[6]
initial_thickness_p_200_B_ccs = band_thickness_p_200_B_ccs[6]
initial_thickness_p_200_γ_ccs = band_thickness_p_200_γ_ccs[6]
initial_thickness_p_250_B_ccs = band_thickness_p_250_B_ccs[7]
initial_thickness_p_250_γ_ccs = band_thickness_p_250_γ_ccs[7]
initial_thickness_p_300_B_ccs = band_thickness_p_300_B_ccs[7]
initial_thickness_p_300_γ_ccs = band_thickness_p_300_γ_ccs[7]
time_vec_p_100_ccs = processed_file_p_100_ccs["time_vec"]
time_vec_p_150_ccs = processed_file_p_150_ccs["time_vec"]
time_vec_p_200_ccs = processed_file_p_200_ccs["time_vec"]
time_vec_p_250_ccs = processed_file_p_250_ccs["time_vec"]
time_vec_p_300_ccs = processed_file_p_300_ccs["time_vec"]
Δγ_FEM_p_100_ccs = zeros(length(time_vec_p_100_ccs))
Δγ_FEM_p_150_ccs = zeros(length(time_vec_p_150_ccs))
Δγ_FEM_p_200_ccs = zeros(length(time_vec_p_200_ccs))
Δγ_FEM_p_250_ccs = zeros(length(time_vec_p_250_ccs))
Δγ_FEM_p_300_ccs = zeros(length(time_vec_p_300_ccs))
for t in eachindex(time_vec_p_100_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_p_100_ccs[t] = 0.2*time_vec_p_100_ccs[t]/maximum(time_vec_p_100_ccs)
end
for t in eachindex(time_vec_p_150_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_p_150_ccs[t] = 0.2*time_vec_p_150_ccs[t]/maximum(time_vec_p_150_ccs)
end
for t in eachindex(time_vec_p_200_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_p_200_ccs[t] = 0.2*time_vec_p_200_ccs[t]/maximum(time_vec_p_200_ccs)
end
for t in eachindex(time_vec_p_250_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_p_250_ccs[t] = 0.2*time_vec_p_250_ccs[t]/maximum(time_vec_p_250_ccs)
end
for t in eachindex(time_vec_p_300_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_p_300_ccs[t] = 0.2*time_vec_p_300_ccs[t]/maximum(time_vec_p_300_ccs)
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot constant volume χ variation
ax0 = plt.subplot(221)
ax0.plot([0.0, 0.25, 0.5, 0.75, 1.0], [Λ_0_0_χ_cv[loc_0_instant_χ_cv]/2, Λ_0_25_χ_cv[loc_0_25_instant_χ_cv]/2, Λ_0_5_χ_cv[loc_0_5_instant_χ_cv]/2, Λ_0_75_χ_cv[loc_0_75_instant_χ_cv]/2, Λ_1_0_χ_cv[loc_1_instant_χ_cv]/2], label=L"$\textrm{LSA}$", color=colour_map(colour_vec[1]), linestyle="", marker="o")
ax0.plot([0.0, 0.25, 0.5, 0.75, 1.0], [initial_thickness_χ_0_0_B_cv, initial_thickness_χ_0_25_B_cv, initial_thickness_χ_0_5_B_cv, initial_thickness_χ_0_75_B_cv, initial_thickness_χ_1_0_B_cv], label=L"$\textrm{FEM }(B)$", color=colour_map(colour_vec[3]), linestyle="", marker="^")
ax0.plot([0.0, 0.25, 0.5, 0.75, 1.0], [initial_thickness_χ_0_0_γ_cv, initial_thickness_χ_0_25_γ_cv, initial_thickness_χ_0_5_γ_cv, initial_thickness_χ_0_75_γ_cv, initial_thickness_χ_1_0_γ_cv], label=L"$\textrm{FEM }(\gamma_{21}^{p})$", color=colour_map(colour_vec[5]), linestyle="", marker="x")
ax0.set_xlabel(L"$\chi_{0}$")
ax0.set_ylabel(L"$\textrm{Band thickness (mm)}$")
ax0.set_xlim(-0.05, 1.05)
ax0.set_ylim(0.0, 17.0)
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"(a)", transform=ax0.transAxes, fontsize=10)

# Plot constant confining stress χ variation
ax1 = plt.subplot(222)
ax1.plot([0.0, 0.25, 0.5, 0.75, 1.0], [Λ_0_0_χ_ccs[loc_0_instant_χ_ccs]/2, Λ_0_25_χ_ccs[loc_0_25_instant_χ_ccs]/2, Λ_0_5_χ_ccs[loc_0_5_instant_χ_ccs]/2, Λ_0_75_χ_ccs[loc_0_75_instant_χ_ccs]/2, Λ_1_0_χ_ccs[loc_1_instant_χ_ccs]/2], color=colour_map(colour_vec[1]), linestyle="", marker="o")
ax1.plot([0.0, 0.25, 0.5, 0.75, 1.0], [initial_thickness_χ_0_0_B_ccs, initial_thickness_χ_0_25_B_ccs, initial_thickness_χ_0_5_B_ccs, initial_thickness_χ_0_75_B_ccs, initial_thickness_χ_1_0_B_ccs], color=colour_map(colour_vec[3]), linestyle="", marker="^")
ax1.plot([0.0, 0.25, 0.5, 0.75, 1.0], [initial_thickness_χ_0_0_γ_ccs, initial_thickness_χ_0_25_γ_ccs, initial_thickness_χ_0_5_γ_ccs, initial_thickness_χ_0_75_γ_ccs, initial_thickness_χ_1_0_γ_ccs], color=colour_map(colour_vec[5]), linestyle="", marker="x")
ax1.set_xlabel(L"$\chi_{0}$")
ax1.set_ylabel(L"$\textrm{Band thickness (mm)}$")
ax1.set_xlim(-0.05, 1.05)
ax1.set_ylim(0.0, 17.0)
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"(b)", transform=ax1.transAxes, fontsize=10)

# Plot constant volume p variation
ax2 = plt.subplot(223)
ax2.plot([100.0, 150.0, 200.0, 250.0, 300.0], [Λ_100_p_cv[loc_100_instant_p_cv]/2, Λ_150_p_cv[loc_150_instant_p_cv]/2, Λ_200_p_cv[loc_200_instant_p_cv]/2, Λ_250_p_cv[loc_250_instant_p_cv]/2, Λ_300_p_cv[loc_300_instant_p_cv]/2], color=colour_map(colour_vec[1]), linestyle="", marker="o")
ax2.plot([100.0, 150.0, 200.0, 250.0, 300.0], [initial_thickness_p_100_B_cv, initial_thickness_p_150_B_cv, initial_thickness_p_200_B_cv, initial_thickness_p_250_B_cv, initial_thickness_p_300_B_cv], color=colour_map(colour_vec[3]), linestyle="", marker="^")
ax2.plot([100.0, 150.0, 200.0, 250.0, 300.0], [initial_thickness_p_100_γ_cv, initial_thickness_p_150_γ_cv, initial_thickness_p_200_γ_cv, initial_thickness_p_250_γ_cv, initial_thickness_p_300_γ_cv], color=colour_map(colour_vec[5]), linestyle="", marker="x")
ax2.set_xlabel(L"$p_{0}\textrm{ (MPa)}$")
ax2.set_ylabel(L"$\textrm{Band thickness (mm)}$")
ax2.set_xlim(95.0, 305.0)
ax2.set_ylim(0.0, 31.0)
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"(c)", transform=ax2.transAxes, fontsize=10)

# Plot constant confining stress p variation
ax3 = plt.subplot(224)
ax3.plot([100.0, 150.0, 200.0, 250.0, 300.0], [Λ_100_p_ccs[loc_100_instant_p_ccs]/2, Λ_150_p_ccs[loc_150_instant_p_ccs]/2, Λ_200_p_ccs[loc_200_instant_p_ccs]/2, Λ_250_p_ccs[loc_250_instant_p_ccs]/2, Λ_300_p_ccs[loc_300_instant_p_ccs]/2], color=colour_map(colour_vec[1]), linestyle="", marker="o")
ax3.plot([100.0, 150.0, 200.0, 250.0, 300.0], [initial_thickness_p_100_B_ccs, initial_thickness_p_150_B_ccs, initial_thickness_p_200_B_ccs, initial_thickness_p_250_B_ccs, initial_thickness_p_300_B_ccs], color=colour_map(colour_vec[3]), linestyle="", marker="^")
ax3.plot([100.0, 150.0, 200.0, 250.0, 300.0], [initial_thickness_p_100_γ_ccs, initial_thickness_p_150_γ_ccs, initial_thickness_p_200_γ_ccs, initial_thickness_p_250_γ_ccs, initial_thickness_p_300_γ_ccs], color=colour_map(colour_vec[5]), linestyle="", marker="x")
ax3.set_xlabel(L"$p_{0}\textrm{ (MPa)}$")
ax3.set_ylabel(L"$\textrm{Band thickness (mm)}$")
ax3.set_xlim(95.0, 305.0)
ax3.set_ylim(0.0, 30.0)
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"(d)", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.94)
fig.legend(loc=9, ncol=3, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false)

# Save the figure
plt.savefig(figure_filename)