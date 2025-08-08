#= This is a code to compare the localisation predictions of the LSA and the inferred values from the FEM when varying χ under constant volume =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/discussion/"
figure_filename = figure_folder * "LSA_vs_FEM_comparison.pdf"

# Specify where the constant volume data is loaded from
load_folder_chi_cv = "../Data/constant_volume_shear/zeta_0.5_chi_"
shared_posttag_integration_chi_cv = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_chi_cv = "_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_chi_cv = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_"
shared_posttag_FEM_chi_cv = "_p_200/"

load_folder_zeta_cv = "../Data/constant_volume_shear/zeta_"
shared_posttag_integration_zeta_cv = "_chi_0.5_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_zeta_cv = "_chi_0.5_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_zeta_cv = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_"
shared_posttag_FEM_zeta_cv = "_chi_0_5_p_200/"

# Load the results of the LSA for χ
mech_result_0_0_chi_cv = load(load_folder_chi_cv * "0.0" * shared_posttag_integration_chi_cv)
loc_result_0_0_chi_cv = load(load_folder_chi_cv * "0.0" * shared_posttag_localisation_chi_cv)
loc_truths_0_0_chi_cv = loc_result_0_0_chi_cv["loc_truth_res"]
Λ_0_0_chi_cv = loc_result_0_0_chi_cv["Λ_n_res"][1, :]
mech_result_0_5_chi_cv = load(load_folder_chi_cv * "0.5" * shared_posttag_integration_chi_cv)
loc_result_0_5_chi_cv = load(load_folder_chi_cv * "0.5" * shared_posttag_localisation_chi_cv)
loc_truths_0_5_chi_cv = loc_result_0_5_chi_cv["loc_truth_res"]
Λ_0_5_chi_cv = loc_result_0_5_chi_cv["Λ_n_res"][1, :]
mech_result_1_0_chi_cv = load(load_folder_chi_cv * "1.0" * shared_posttag_integration_chi_cv)
loc_result_1_0_chi_cv = load(load_folder_chi_cv * "1.0" * shared_posttag_localisation_chi_cv)
loc_truths_1_0_chi_cv = loc_result_1_0_chi_cv["loc_truth_res"]
Λ_1_0_chi_cv = loc_result_1_0_chi_cv["Λ_n_res"][1, :]
# Load the results of the LSA for ζ
mech_result_0_0_zeta_cv = load(load_folder_zeta_cv * "0.0" * shared_posttag_integration_zeta_cv)
loc_result_0_0_zeta_cv = load(load_folder_zeta_cv * "0.0" * shared_posttag_localisation_zeta_cv)
loc_truths_0_0_zeta_cv = loc_result_0_0_zeta_cv["loc_truth_res"]
Λ_0_0_zeta_cv = loc_result_0_0_zeta_cv["Λ_n_res"][1, :]
mech_result_0_5_zeta_cv = load(load_folder_zeta_cv * "0.5" * shared_posttag_integration_zeta_cv)
loc_result_0_5_zeta_cv = load(load_folder_zeta_cv * "0.5" * shared_posttag_localisation_zeta_cv)
loc_truths_0_5_zeta_cv = loc_result_0_5_zeta_cv["loc_truth_res"]
Λ_0_5_zeta_cv = loc_result_0_5_zeta_cv["Λ_n_res"][1, :]
mech_result_1_0_zeta_cv = load(load_folder_zeta_cv * "1.0" * shared_posttag_integration_zeta_cv)
loc_result_1_0_zeta_cv = load(load_folder_zeta_cv * "1.0" * shared_posttag_localisation_zeta_cv)
loc_truths_1_0_zeta_cv = loc_result_1_0_zeta_cv["loc_truth_res"]
Λ_1_0_zeta_cv = loc_result_1_0_zeta_cv["Λ_n_res"][1, :]

# Load the results of the finite element simulations for χ
fitting_results_chi_0_0_cv = load(load_folder_FEM_chi_cv * "0_0" * shared_posttag_FEM_chi_cv * "fitting_results.jld2")
fitting_results_chi_0_5_cv = load(load_folder_FEM_chi_cv * "0_5" * shared_posttag_FEM_chi_cv * "fitting_results.jld2")
fitting_results_chi_1_0_cv = load(load_folder_FEM_chi_cv * "1_0" * shared_posttag_FEM_chi_cv * "fitting_results.jld2")
processed_file_chi_0_0_cv = load(load_folder_FEM_chi_cv * "0_0" * shared_posttag_FEM_chi_cv * "processed_file.jld2")
processed_file_chi_0_5_cv = load(load_folder_FEM_chi_cv * "0_5" * shared_posttag_FEM_chi_cv * "processed_file.jld2")
processed_file_chi_1_0_cv = load(load_folder_FEM_chi_cv * "1_0" * shared_posttag_FEM_chi_cv * "processed_file.jld2")

# Load the results of the finite element simulations for ζ
fitting_results_zeta_0_0_cv = load(load_folder_FEM_zeta_cv * "0_0" * shared_posttag_FEM_zeta_cv * "fitting_results.jld2")
fitting_results_zeta_0_5_cv = load(load_folder_FEM_zeta_cv * "0_5" * shared_posttag_FEM_zeta_cv * "fitting_results.jld2")
fitting_results_zeta_1_0_cv = load(load_folder_FEM_zeta_cv * "1_0" * shared_posttag_FEM_zeta_cv * "fitting_results.jld2")
processed_file_zeta_0_0_cv = load(load_folder_FEM_zeta_cv * "0_0" * shared_posttag_FEM_zeta_cv * "processed_file.jld2")
processed_file_zeta_0_5_cv = load(load_folder_FEM_zeta_cv * "0_5" * shared_posttag_FEM_zeta_cv * "processed_file.jld2")
processed_file_zeta_1_0_cv = load(load_folder_FEM_zeta_cv * "1_0" * shared_posttag_FEM_zeta_cv * "processed_file.jld2")


# Post-process the localisation results to find the first point where the localisation is true
loc_0_instant_chi_cv = findfirst(loc_truths_0_0_chi_cv .== true)
loc_0_5_instant_chi_cv = findfirst(loc_truths_0_5_chi_cv .== true)
loc_1_instant_chi_cv = findfirst(loc_truths_1_0_chi_cv .== true)
loc_0_instant_zeta_cv = findfirst(loc_truths_0_0_zeta_cv .== true)
loc_0_5_instant_zeta_cv = findfirst(loc_truths_0_5_zeta_cv .== true)
loc_1_instant_zeta_cv = findfirst(loc_truths_1_0_zeta_cv .== true)

# Post-process the FEM results for χ to find the first point where we can reasonably assume that the localisation is true
band_thickness_chi_0_0_B_cv = π./fitting_results_chi_0_0_cv["fitted_params_B"][1, :]
band_thickness_chi_0_0_γ_cv = π./fitting_results_chi_0_0_cv["fitted_params_γ"][1, :]
band_thickness_chi_0_5_B_cv = π./fitting_results_chi_0_5_cv["fitted_params_B"][1, :]
band_thickness_chi_0_5_γ_cv = π./fitting_results_chi_0_5_cv["fitted_params_γ"][1, :]
band_thickness_chi_1_0_B_cv = π./fitting_results_chi_1_0_cv["fitted_params_B"][1, :]
band_thickness_chi_1_0_γ_cv = π./fitting_results_chi_1_0_cv["fitted_params_γ"][1, :]
initial_thickness_chi_0_0_B_cv = band_thickness_chi_0_0_B_cv[5]
initial_thickness_chi_0_0_γ_cv = band_thickness_chi_0_0_γ_cv[5]
initial_thickness_chi_0_5_B_cv = band_thickness_chi_0_5_B_cv[5]
initial_thickness_chi_0_5_γ_cv = band_thickness_chi_0_5_γ_cv[5]
initial_thickness_chi_1_0_B_cv = band_thickness_chi_1_0_B_cv[5]
initial_thickness_chi_1_0_γ_cv = band_thickness_chi_1_0_γ_cv[5]
time_vec_chi_0_0_cv = processed_file_chi_0_0_cv["time_vec"]
time_vec_chi_0_5_cv = processed_file_chi_0_5_cv["time_vec"]
time_vec_chi_1_0_cv = processed_file_chi_1_0_cv["time_vec"]
Δγ_FEM_chi_0_0_cv = zeros(length(time_vec_chi_0_0_cv))
Δγ_FEM_chi_0_5_cv = zeros(length(time_vec_chi_0_5_cv))
Δγ_FEM_chi_1_0_cv = zeros(length(time_vec_chi_1_0_cv))
for t in eachindex(time_vec_chi_0_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_0_cv[t] = 0.2*time_vec_chi_0_0_cv[t]/maximum(time_vec_chi_0_0_cv)
end
for t in eachindex(time_vec_chi_0_5_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_5_cv[t] = 0.2*time_vec_chi_0_5_cv[t]/maximum(time_vec_chi_0_5_cv)
end
for t in eachindex(time_vec_chi_1_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_1_0_cv[t] = 0.2*time_vec_chi_1_0_cv[t]/maximum(time_vec_chi_1_0_cv)
end

# Post-process the FEM results for ζ to find the first point where we can reasonably assume that the localisation is true
band_thickness_zeta_0_0_B_cv = π./fitting_results_zeta_0_0_cv["fitted_params_B"][1, :]
band_thickness_zeta_0_0_γ_cv = π./fitting_results_zeta_0_0_cv["fitted_params_γ"][1, :]
band_thickness_zeta_0_5_B_cv = π./fitting_results_zeta_0_5_cv["fitted_params_B"][1, :]
band_thickness_zeta_0_5_γ_cv = π./fitting_results_zeta_0_5_cv["fitted_params_γ"][1, :]
band_thickness_zeta_1_0_B_cv = π./fitting_results_zeta_1_0_cv["fitted_params_B"][1, :]
band_thickness_zeta_1_0_γ_cv = π./fitting_results_zeta_1_0_cv["fitted_params_γ"][1, :]
initial_thickness_zeta_0_0_B_cv = band_thickness_zeta_0_0_B_cv[5]
initial_thickness_zeta_0_0_γ_cv = band_thickness_zeta_0_0_γ_cv[5]
initial_thickness_zeta_0_5_B_cv = band_thickness_zeta_0_5_B_cv[5]
initial_thickness_zeta_0_5_γ_cv = band_thickness_zeta_0_5_γ_cv[5]
initial_thickness_zeta_1_0_B_cv = band_thickness_zeta_1_0_B_cv[5]
initial_thickness_zeta_1_0_γ_cv = band_thickness_zeta_1_0_γ_cv[5]
time_vec_zeta_0_0_cv = processed_file_zeta_0_0_cv["time_vec"]
time_vec_zeta_0_5_cv = processed_file_zeta_0_5_cv["time_vec"]
time_vec_zeta_1_0_cv = processed_file_zeta_1_0_cv["time_vec"]
Δγ_FEM_zeta_0_0_cv = zeros(length(time_vec_zeta_0_0_cv))
Δγ_FEM_zeta_0_5_cv = zeros(length(time_vec_zeta_0_5_cv))
Δγ_FEM_zeta_1_0_cv = zeros(length(time_vec_zeta_1_0_cv))
for t in eachindex(time_vec_zeta_0_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_0_cv[t] = 0.2*time_vec_zeta_0_0_cv[t]/maximum(time_vec_zeta_0_0_cv)
end
for t in eachindex(time_vec_zeta_0_5_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_5_cv[t] = 0.2*time_vec_zeta_0_5_cv[t]/maximum(time_vec_zeta_0_5_cv)
end
for t in eachindex(time_vec_zeta_1_0_cv)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_1_0_cv[t] = 0.2*time_vec_zeta_1_0_cv[t]/maximum(time_vec_zeta_1_0_cv)
end


# Specify where the constant confining stress data is loaded from
load_folder_chi_ccs = "../Data/constant_confining_stress_shear/zeta_0.5_chi_"
shared_posttag_integration_chi_ccs = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_chi_ccs = "_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_chi_ccs = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_0_5_chi_"
shared_posttag_FEM_chi_ccs = "_p_200/"

load_folder_zeta_ccs = "../Data/constant_confining_stress_shear/zeta_"
shared_posttag_integration_zeta_ccs = "_chi_0.5_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_zeta_ccs = "_chi_0.5_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_zeta_ccs = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_"
shared_posttag_FEM_zeta_ccs = "_chi_0_5_p_200/"

# Load the results of the LSA for χ
mech_result_0_0_chi_ccs = load(load_folder_chi_ccs * "0.0" * shared_posttag_integration_chi_ccs)
loc_result_0_0_chi_ccs = load(load_folder_chi_ccs * "0.0" * shared_posttag_localisation_chi_ccs)
loc_truths_0_0_chi_ccs = loc_result_0_0_chi_ccs["loc_truth_res"]
Λ_0_0_chi_ccs = loc_result_0_0_chi_ccs["Λ_n_res"][1, :]
mech_result_0_5_chi_ccs = load(load_folder_chi_ccs * "0.5" * shared_posttag_integration_chi_ccs)
loc_result_0_5_chi_ccs = load(load_folder_chi_ccs * "0.5" * shared_posttag_localisation_chi_ccs)
loc_truths_0_5_chi_ccs = loc_result_0_5_chi_ccs["loc_truth_res"]
Λ_0_5_chi_ccs = loc_result_0_5_chi_ccs["Λ_n_res"][1, :]
mech_result_1_0_chi_ccs = load(load_folder_chi_ccs * "1.0" * shared_posttag_integration_chi_ccs)
loc_result_1_0_chi_ccs = load(load_folder_chi_ccs * "1.0" * shared_posttag_localisation_chi_ccs)
loc_truths_1_0_chi_ccs = loc_result_1_0_chi_ccs["loc_truth_res"]
Λ_1_0_chi_ccs = loc_result_1_0_chi_ccs["Λ_n_res"][1, :]
# Load the results of the LSA for ζ
mech_result_0_0_zeta_ccs = load(load_folder_zeta_ccs * "0.0" * shared_posttag_integration_zeta_ccs)
loc_result_0_0_zeta_ccs = load(load_folder_zeta_ccs * "0.0" * shared_posttag_localisation_zeta_ccs)
loc_truths_0_0_zeta_ccs = loc_result_0_0_zeta_ccs["loc_truth_res"]
Λ_0_0_zeta_ccs = loc_result_0_0_zeta_ccs["Λ_n_res"][1, :]
mech_result_0_5_zeta_ccs = load(load_folder_zeta_ccs * "0.5" * shared_posttag_integration_zeta_ccs)
loc_result_0_5_zeta_ccs = load(load_folder_zeta_ccs * "0.5" * shared_posttag_localisation_zeta_ccs)
loc_truths_0_5_zeta_ccs = loc_result_0_5_zeta_ccs["loc_truth_res"]
Λ_0_5_zeta_ccs = loc_result_0_5_zeta_ccs["Λ_n_res"][1, :]
mech_result_1_0_zeta_ccs = load(load_folder_zeta_ccs * "1.0" * shared_posttag_integration_zeta_ccs)
loc_result_1_0_zeta_ccs = load(load_folder_zeta_ccs * "1.0" * shared_posttag_localisation_zeta_ccs)
loc_truths_1_0_zeta_ccs = loc_result_1_0_zeta_ccs["loc_truth_res"]
Λ_1_0_zeta_ccs = loc_result_1_0_zeta_ccs["Λ_n_res"][1, :]

# Load the results of the finite element simulations for χ
fitting_results_chi_0_0_ccs = load(load_folder_FEM_chi_ccs * "0_0" * shared_posttag_FEM_chi_ccs * "fitting_results.jld2")
fitting_results_chi_0_5_ccs = load(load_folder_FEM_chi_ccs * "0_5" * shared_posttag_FEM_chi_ccs * "fitting_results.jld2")
fitting_results_chi_1_0_ccs = load(load_folder_FEM_chi_ccs * "1_0" * shared_posttag_FEM_chi_ccs * "fitting_results.jld2")
processed_file_chi_0_0_ccs = load(load_folder_FEM_chi_ccs * "0_0" * shared_posttag_FEM_chi_ccs * "processed_file.jld2")
processed_file_chi_0_5_ccs = load(load_folder_FEM_chi_ccs * "0_5" * shared_posttag_FEM_chi_ccs * "processed_file.jld2")
processed_file_chi_1_0_ccs = load(load_folder_FEM_chi_ccs * "1_0" * shared_posttag_FEM_chi_ccs * "processed_file.jld2")

# Load the results of the finite element simulations for ζ
fitting_results_zeta_0_0_ccs = load(load_folder_FEM_zeta_ccs * "0_0" * shared_posttag_FEM_zeta_ccs * "fitting_results.jld2")
fitting_results_zeta_0_5_ccs = load(load_folder_FEM_zeta_ccs * "0_5" * shared_posttag_FEM_zeta_ccs * "fitting_results.jld2")
fitting_results_zeta_1_0_ccs = load(load_folder_FEM_zeta_ccs * "1_0" * shared_posttag_FEM_zeta_ccs * "fitting_results.jld2")
processed_file_zeta_0_0_ccs = load(load_folder_FEM_zeta_ccs * "0_0" * shared_posttag_FEM_zeta_ccs * "processed_file.jld2")
processed_file_zeta_0_5_ccs = load(load_folder_FEM_zeta_ccs * "0_5" * shared_posttag_FEM_zeta_ccs * "processed_file.jld2")
processed_file_zeta_1_0_ccs = load(load_folder_FEM_zeta_ccs * "1_0" * shared_posttag_FEM_zeta_ccs * "processed_file.jld2")


# Post-process the localisation results to find the first point where the localisation is true
loc_0_instant_chi_ccs = findfirst(loc_truths_0_0_chi_ccs .== true)
loc_0_5_instant_chi_ccs = findfirst(loc_truths_0_5_chi_ccs .== true)
loc_1_instant_chi_ccs = findfirst(loc_truths_1_0_chi_ccs .== true)
loc_0_instant_zeta_ccs = findfirst(loc_truths_0_0_zeta_ccs .== true)
loc_0_5_instant_zeta_ccs = findfirst(loc_truths_0_5_zeta_ccs .== true)
loc_1_instant_zeta_ccs = findfirst(loc_truths_1_0_zeta_ccs .== true)


# Post-process the FEM results for χ to find the first point where we can reasonably assume that the localisation is true, and also the point at which the boundaries are taken to be interfering in the fitting
band_thickness_chi_0_0_B_ccs = π./fitting_results_chi_0_0_ccs["fitted_params_B"][1, :]
band_thickness_chi_0_0_γ_ccs = π./fitting_results_chi_0_0_ccs["fitted_params_γ"][1, :]
band_thickness_chi_0_5_B_ccs = π./fitting_results_chi_0_5_ccs["fitted_params_B"][1, :]
band_thickness_chi_0_5_γ_ccs = π./fitting_results_chi_0_5_ccs["fitted_params_γ"][1, :]
band_thickness_chi_1_0_B_ccs = π./fitting_results_chi_1_0_ccs["fitted_params_B"][1, :]
band_thickness_chi_1_0_γ_ccs = π./fitting_results_chi_1_0_ccs["fitted_params_γ"][1, :]
initial_thickness_chi_0_0_B_ccs = band_thickness_chi_0_0_B_ccs[5]
initial_thickness_chi_0_0_γ_ccs = band_thickness_chi_0_0_γ_ccs[5]
initial_thickness_chi_0_5_B_ccs = band_thickness_chi_0_5_B_ccs[5]
initial_thickness_chi_0_5_γ_ccs = band_thickness_chi_0_5_γ_ccs[5]
initial_thickness_chi_1_0_B_ccs = band_thickness_chi_1_0_B_ccs[5]
initial_thickness_chi_1_0_γ_ccs = band_thickness_chi_1_0_γ_ccs[5]
time_vec_chi_0_0_ccs = processed_file_chi_0_0_ccs["time_vec"]
time_vec_chi_0_5_ccs = processed_file_chi_0_5_ccs["time_vec"]
time_vec_chi_1_0_ccs = processed_file_chi_1_0_ccs["time_vec"]
Δγ_FEM_chi_0_0_ccs = zeros(length(time_vec_chi_0_0_ccs))
Δγ_FEM_chi_0_5_ccs = zeros(length(time_vec_chi_0_5_ccs))
Δγ_FEM_chi_1_0_ccs = zeros(length(time_vec_chi_1_0_ccs))
for t in eachindex(time_vec_chi_0_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_0_ccs[t] = 0.2*time_vec_chi_0_0_ccs[t]/maximum(time_vec_chi_0_0_ccs)
end
for t in eachindex(time_vec_chi_0_5_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_5_ccs[t] = 0.2*time_vec_chi_0_5_ccs[t]/maximum(time_vec_chi_0_5_ccs)
end
for t in eachindex(time_vec_chi_1_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_1_0_ccs[t] = 0.2*time_vec_chi_1_0_ccs[t]/maximum(time_vec_chi_1_0_ccs)
end
# We find the points at which the boundaries are interfering in the fitting (we know for χ=1 that this does not occur)
last_point_chi_0_0_B_ccs = findfirst(band_thickness_chi_0_0_B_ccs[2:end] .>= 50.0)
last_point_chi_0_0_γ_ccs = findfirst(band_thickness_chi_0_0_γ_ccs[2:end] .>= 50.0)
last_point_chi_0_5_B_ccs = findfirst(band_thickness_chi_0_5_B_ccs[2:end] .>= 50.0)
last_point_chi_0_5_γ_ccs = findfirst(band_thickness_chi_0_5_γ_ccs[2:end] .>= 50.0)


# Post-process the FEM results for ζ to find the first point where we can reasonably assume that the localisation is true
band_thickness_zeta_0_0_B_ccs = π./fitting_results_zeta_0_0_ccs["fitted_params_B"][1, :]
band_thickness_zeta_0_0_γ_ccs = π./fitting_results_zeta_0_0_ccs["fitted_params_γ"][1, :]
band_thickness_zeta_0_5_B_ccs = π./fitting_results_zeta_0_5_ccs["fitted_params_B"][1, :]
band_thickness_zeta_0_5_γ_ccs = π./fitting_results_zeta_0_5_ccs["fitted_params_γ"][1, :]
band_thickness_zeta_1_0_B_ccs = π./fitting_results_zeta_1_0_ccs["fitted_params_B"][1, :]
band_thickness_zeta_1_0_γ_ccs = π./fitting_results_zeta_1_0_ccs["fitted_params_γ"][1, :]
initial_thickness_zeta_0_0_B_ccs = band_thickness_zeta_0_0_B_ccs[5]
initial_thickness_zeta_0_0_γ_ccs = band_thickness_zeta_0_0_γ_ccs[5]
initial_thickness_zeta_0_5_B_ccs = band_thickness_zeta_0_5_B_ccs[5]
initial_thickness_zeta_0_5_γ_ccs = band_thickness_zeta_0_5_γ_ccs[5]
initial_thickness_zeta_1_0_B_ccs = band_thickness_zeta_1_0_B_ccs[5]
initial_thickness_zeta_1_0_γ_ccs = band_thickness_zeta_1_0_γ_ccs[5]
time_vec_zeta_0_0_ccs = processed_file_zeta_0_0_ccs["time_vec"]
time_vec_zeta_0_5_ccs = processed_file_zeta_0_5_ccs["time_vec"]
time_vec_zeta_1_0_ccs = processed_file_zeta_1_0_ccs["time_vec"]
Δγ_FEM_zeta_0_0_ccs = zeros(length(time_vec_zeta_0_0_ccs))
Δγ_FEM_zeta_0_5_ccs = zeros(length(time_vec_zeta_0_5_ccs))
Δγ_FEM_zeta_1_0_ccs = zeros(length(time_vec_zeta_1_0_ccs))
for t in eachindex(time_vec_zeta_0_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_0_ccs[t] = 0.2*time_vec_zeta_0_0_ccs[t]/maximum(time_vec_zeta_0_0_ccs)
end
for t in eachindex(time_vec_zeta_0_5_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_5_ccs[t] = 0.2*time_vec_zeta_0_5_ccs[t]/maximum(time_vec_zeta_0_5_ccs)
end
for t in eachindex(time_vec_zeta_1_0_ccs)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_1_0_ccs[t] = 0.2*time_vec_zeta_1_0_ccs[t]/maximum(time_vec_zeta_1_0_ccs)
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.55*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# Prepare data for bar charts - constant volume
# LSA data
lsa_cv_labels = [L"$\zeta=0.5,\,\chi_0=0.0$", L"$\zeta=0.5,\,\chi_0=0.5$", L"$\zeta=0.5,\,\chi_0=1.0$", L"$\zeta=0.0,\,\chi_0=0.5$", L"$\zeta=1.0,\,\chi_0=0.5$"]
lsa_cv_values = [
    Λ_0_0_chi_cv[loc_0_instant_chi_cv]/2,
    Λ_0_5_chi_cv[loc_0_5_instant_chi_cv]/2,
    Λ_1_0_chi_cv[loc_1_instant_chi_cv]/2,
    Λ_0_0_zeta_cv[loc_0_instant_zeta_cv]/2,
    Λ_1_0_zeta_cv[loc_1_instant_zeta_cv]/2
]

# FEM B data
fem_B_cv_values = [
    initial_thickness_chi_0_0_B_cv,
    initial_thickness_chi_0_5_B_cv,
    initial_thickness_chi_1_0_B_cv,
    initial_thickness_zeta_0_0_B_cv,
    initial_thickness_zeta_1_0_B_cv
]

# FEM γ data
fem_γ_cv_values = [
    initial_thickness_chi_0_0_γ_cv,
    initial_thickness_chi_0_5_γ_cv,
    initial_thickness_chi_1_0_γ_cv,
    initial_thickness_zeta_0_0_γ_cv,
    initial_thickness_zeta_1_0_γ_cv
]

# Prepare data for bar charts - constant confining stress
lsa_ccs_values = [
    Λ_0_0_chi_ccs[loc_0_instant_chi_ccs]/2,
    Λ_0_5_chi_ccs[loc_0_5_instant_chi_ccs]/2,
    Λ_1_0_chi_ccs[loc_1_instant_chi_ccs]/2,
    Λ_0_0_zeta_ccs[loc_0_instant_zeta_ccs]/2,
    Λ_1_0_zeta_ccs[loc_1_instant_zeta_ccs]/2
]

fem_B_ccs_values = [
    initial_thickness_chi_0_0_B_ccs,
    initial_thickness_chi_0_5_B_ccs,
    initial_thickness_chi_1_0_B_ccs,
    initial_thickness_zeta_0_0_B_ccs,
    initial_thickness_zeta_1_0_B_ccs
]

fem_γ_ccs_values = [
    initial_thickness_chi_0_0_γ_ccs,
    initial_thickness_chi_0_5_γ_ccs,
    initial_thickness_chi_1_0_γ_ccs,
    initial_thickness_zeta_0_0_γ_ccs,
    initial_thickness_zeta_1_0_γ_ccs
]

# Set up bar positions
x_pos = collect(1:5)
bar_width = 0.25

# Plot constant volume bar chart
ax0 = plt.subplot(121)
bars1 = ax0.bar(x_pos .- bar_width, lsa_cv_values, bar_width, color=colour_map(colour_vec[1]), label=L"$\textrm{LSA}$", alpha=0.8)
bars2 = ax0.bar(x_pos, fem_B_cv_values, bar_width, color=colour_map(colour_vec[3]), label=L"$\textrm{FEM }(B)$", alpha=0.8)
bars3 = ax0.bar(x_pos .+ bar_width, fem_γ_cv_values, bar_width, color=colour_map(colour_vec[5]), label=L"$\textrm{FEM }(\gamma_{21}^{p})$", alpha=0.8)

ax0.set_xticks(x_pos)
ax0.set_xticklabels([L"$\zeta=0.5$" * "\n" * L"$\chi_0=0.0$", L"$\zeta=0.5$" * "\n" * L"$\chi_0=0.5$", L"$\zeta=0.5$" * "\n" * L"$\chi_0=1.0$", L"$\zeta=0.0$" * "\n" * L"$\chi_0=0.5$", L"$\zeta=1.0$" * "\n" * L"$\chi_0=0.5$"], fontsize=8)
ax0.set_ylim(0, 17)
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"(a)", transform=ax0.transAxes, fontsize=10)

# Plot constant confining stress bar chart
ax1 = plt.subplot(122)
bars4 = ax1.bar(x_pos .- bar_width, lsa_ccs_values, bar_width, color=colour_map(colour_vec[1]), alpha=0.8)
bars5 = ax1.bar(x_pos, fem_B_ccs_values, bar_width, color=colour_map(colour_vec[3]), alpha=0.8)
bars6 = ax1.bar(x_pos .+ bar_width, fem_γ_ccs_values, bar_width, color=colour_map(colour_vec[5]), alpha=0.8)

ax1.set_xticks(x_pos)
ax1.set_xticklabels([L"$\zeta=0.5$" * "\n" * L"$\chi_0=0.0$", L"$\zeta=0.5$" * "\n" * L"$\chi_0=0.5$", L"$\zeta=0.5$" * "\n" * L"$\chi_0=1.0$", L"$\zeta=0.0$" * "\n" * L"$\chi_0=0.5$", L"$\zeta=1.0$" * "\n" * L"$\chi_0=0.5$"], fontsize=8)
ax1.set_ylim(0, 17)
ax1.set_ylabel(L"\textrm{Band thickness (mm)}")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"(b)", transform=ax1.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.9)
fig.legend([bars1[1], bars2[1], bars3[1]], [L"$\textrm{LSA}$", L"$\textrm{FEM }(B)$", L"$\textrm{FEM }(\gamma_{21}^{p})$"], loc=9, ncol=3, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save it
plt.savefig(figure_filename)