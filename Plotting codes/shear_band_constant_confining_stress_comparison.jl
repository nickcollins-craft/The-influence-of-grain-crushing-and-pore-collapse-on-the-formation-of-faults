#= This is a code to compare the localisation predictions of the LSA and the inferred values from the FEM when varying χ under constant confining stress =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/discussion/"
figure_filename = figure_folder * "shear_band_comparison_constant_confining_stress.pdf"

# Specify where the data is loaded from
load_folder_chi = "../Data/constant_confining_stress_shear/zeta_0.5_chi_"
shared_posttag_integration_chi = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_chi = "_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_chi = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_0_5_chi_"
shared_posttag_FEM_chi = "_p_200/"

load_folder_zeta = "../Data/constant_confining_stress_shear/zeta_"
shared_posttag_integration_zeta = "_chi_0.5_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation_zeta = "_chi_0.5_p_initial_200.0/Lambda_n_results.jld2"
load_folder_FEM_zeta = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_"
shared_posttag_FEM_zeta = "_chi_0_5_p_200/"

# Load the results of the LSA for χ
mech_result_0_0_chi = load(load_folder_chi * "0.0" * shared_posttag_integration_chi)
loc_result_0_0_chi = load(load_folder_chi * "0.0" * shared_posttag_localisation_chi)
loc_truths_0_0_chi = loc_result_0_0_chi["loc_truth_res"]
Λ_0_0_chi = loc_result_0_0_chi["Λ_n_res"][1, :]
mech_result_0_5_chi = load(load_folder_chi * "0.5" * shared_posttag_integration_chi)
loc_result_0_5_chi = load(load_folder_chi * "0.5" * shared_posttag_localisation_chi)
loc_truths_0_5_chi = loc_result_0_5_chi["loc_truth_res"]
Λ_0_5_chi = loc_result_0_5_chi["Λ_n_res"][1, :]
mech_result_1_0_chi = load(load_folder_chi * "1.0" * shared_posttag_integration_chi)
loc_result_1_0_chi = load(load_folder_chi * "1.0" * shared_posttag_localisation_chi)
loc_truths_1_0_chi = loc_result_1_0_chi["loc_truth_res"]
Λ_1_0_chi = loc_result_1_0_chi["Λ_n_res"][1, :]
# Load the results of the LSA for ζ
mech_result_0_0_zeta = load(load_folder_zeta * "0.0" * shared_posttag_integration_zeta)
loc_result_0_0_zeta = load(load_folder_zeta * "0.0" * shared_posttag_localisation_zeta)
loc_truths_0_0_zeta = loc_result_0_0_zeta["loc_truth_res"]
Λ_0_0_zeta = loc_result_0_0_zeta["Λ_n_res"][1, :]
mech_result_0_5_zeta = load(load_folder_zeta * "0.5" * shared_posttag_integration_zeta)
loc_result_0_5_zeta = load(load_folder_zeta * "0.5" * shared_posttag_localisation_zeta)
loc_truths_0_5_zeta = loc_result_0_5_zeta["loc_truth_res"]
Λ_0_5_zeta = loc_result_0_5_zeta["Λ_n_res"][1, :]
mech_result_1_0_zeta = load(load_folder_zeta * "1.0" * shared_posttag_integration_zeta)
loc_result_1_0_zeta = load(load_folder_zeta * "1.0" * shared_posttag_localisation_zeta)
loc_truths_1_0_zeta = loc_result_1_0_zeta["loc_truth_res"]
Λ_1_0_zeta = loc_result_1_0_zeta["Λ_n_res"][1, :]

# Load the results of the finite element simulations for χ
fitting_results_chi_0_0 = load(load_folder_FEM_chi * "0_0" * shared_posttag_FEM_chi * "fitting_results.jld2")
fitting_results_chi_0_5 = load(load_folder_FEM_chi * "0_5" * shared_posttag_FEM_chi * "fitting_results.jld2")
fitting_results_chi_1_0 = load(load_folder_FEM_chi * "1_0" * shared_posttag_FEM_chi * "fitting_results.jld2")
processed_file_chi_0_0 = load(load_folder_FEM_chi * "0_0" * shared_posttag_FEM_chi * "processed_file.jld2")
processed_file_chi_0_5 = load(load_folder_FEM_chi * "0_5" * shared_posttag_FEM_chi * "processed_file.jld2")
processed_file_chi_1_0 = load(load_folder_FEM_chi * "1_0" * shared_posttag_FEM_chi * "processed_file.jld2")

# Load the results of the finite element simulations for ζ
fitting_results_zeta_0_0 = load(load_folder_FEM_zeta * "0_0" * shared_posttag_FEM_zeta * "fitting_results.jld2")
fitting_results_zeta_0_5 = load(load_folder_FEM_zeta * "0_5" * shared_posttag_FEM_zeta * "fitting_results.jld2")
fitting_results_zeta_1_0 = load(load_folder_FEM_zeta * "1_0" * shared_posttag_FEM_zeta * "fitting_results.jld2")
processed_file_zeta_0_0 = load(load_folder_FEM_zeta * "0_0" * shared_posttag_FEM_zeta * "processed_file.jld2")
processed_file_zeta_0_5 = load(load_folder_FEM_zeta * "0_5" * shared_posttag_FEM_zeta * "processed_file.jld2")
processed_file_zeta_1_0 = load(load_folder_FEM_zeta * "1_0" * shared_posttag_FEM_zeta * "processed_file.jld2")


# Post-process the localisation results to find the first point where the localisation is true
loc_0_instant_chi = findfirst(loc_truths_0_0_chi .== true)
loc_0_5_instant_chi = findfirst(loc_truths_0_5_chi .== true)
loc_1_instant_chi = findfirst(loc_truths_1_0_chi .== true)
loc_0_instant_zeta = findfirst(loc_truths_0_0_zeta .== true)
loc_0_5_instant_zeta = findfirst(loc_truths_0_5_zeta .== true)
loc_1_instant_zeta = findfirst(loc_truths_1_0_zeta .== true)


# Post-process the FEM results for χ to find the first point where we can reasonably assume that the localisation is true, and also the point at which the boundaries are taken to be interfering in the fitting
band_thickness_chi_0_0_B = π./fitting_results_chi_0_0["fitted_params_B"][1, :]
band_thickness_chi_0_0_γ = π./fitting_results_chi_0_0["fitted_params_γ"][1, :]
band_thickness_chi_0_5_B = π./fitting_results_chi_0_5["fitted_params_B"][1, :]
band_thickness_chi_0_5_γ = π./fitting_results_chi_0_5["fitted_params_γ"][1, :]
band_thickness_chi_1_0_B = π./fitting_results_chi_1_0["fitted_params_B"][1, :]
band_thickness_chi_1_0_γ = π./fitting_results_chi_1_0["fitted_params_γ"][1, :]
initial_thickness_chi_0_0_B = band_thickness_chi_0_0_B[5]
initial_thickness_chi_0_0_γ = band_thickness_chi_0_0_γ[5]
initial_thickness_chi_0_5_B = band_thickness_chi_0_5_B[5]
initial_thickness_chi_0_5_γ = band_thickness_chi_0_5_γ[5]
initial_thickness_chi_1_0_B = band_thickness_chi_1_0_B[5]
initial_thickness_chi_1_0_γ = band_thickness_chi_1_0_γ[5]
time_vec_chi_0_0 = processed_file_chi_0_0["time_vec"]
time_vec_chi_0_5 = processed_file_chi_0_5["time_vec"]
time_vec_chi_1_0 = processed_file_chi_1_0["time_vec"]
Δγ_FEM_chi_0_0 = zeros(length(time_vec_chi_0_0))
Δγ_FEM_chi_0_5 = zeros(length(time_vec_chi_0_5))
Δγ_FEM_chi_1_0 = zeros(length(time_vec_chi_1_0))
for t in eachindex(time_vec_chi_0_0)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_0[t] = 0.2*time_vec_chi_0_0[t]/maximum(time_vec_chi_0_0)
end
for t in eachindex(time_vec_chi_0_5)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_0_5[t] = 0.2*time_vec_chi_0_5[t]/maximum(time_vec_chi_0_5)
end
for t in eachindex(time_vec_chi_1_0)
    # Get the total strain increment at this time step
    Δγ_FEM_chi_1_0[t] = 0.2*time_vec_chi_1_0[t]/maximum(time_vec_chi_1_0)
end
# We find the points at which the boundaries are interfering in the fitting (we know for χ=1 that this does not occur)
last_point_chi_0_0_B = findfirst(band_thickness_chi_0_0_B[2:end] .>= 50.0)
last_point_chi_0_0_γ = findfirst(band_thickness_chi_0_0_γ[2:end] .>= 50.0)
last_point_chi_0_5_B = findfirst(band_thickness_chi_0_5_B[2:end] .>= 50.0)
last_point_chi_0_5_γ = findfirst(band_thickness_chi_0_5_γ[2:end] .>= 50.0)


# Post-process the FEM results for ζ to find the first point where we can reasonably assume that the localisation is true
band_thickness_zeta_0_0_B = π./fitting_results_zeta_0_0["fitted_params_B"][1, :]
band_thickness_zeta_0_0_γ = π./fitting_results_zeta_0_0["fitted_params_γ"][1, :]
band_thickness_zeta_0_5_B = π./fitting_results_zeta_0_5["fitted_params_B"][1, :]
band_thickness_zeta_0_5_γ = π./fitting_results_zeta_0_5["fitted_params_γ"][1, :]
band_thickness_zeta_1_0_B = π./fitting_results_zeta_1_0["fitted_params_B"][1, :]
band_thickness_zeta_1_0_γ = π./fitting_results_zeta_1_0["fitted_params_γ"][1, :]
initial_thickness_zeta_0_0_B = band_thickness_zeta_0_0_B[5]
initial_thickness_zeta_0_0_γ = band_thickness_zeta_0_0_γ[5]
initial_thickness_zeta_0_5_B = band_thickness_zeta_0_5_B[5]
initial_thickness_zeta_0_5_γ = band_thickness_zeta_0_5_γ[5]
initial_thickness_zeta_1_0_B = band_thickness_zeta_1_0_B[5]
initial_thickness_zeta_1_0_γ = band_thickness_zeta_1_0_γ[5]
time_vec_zeta_0_0 = processed_file_zeta_0_0["time_vec"]
time_vec_zeta_0_5 = processed_file_zeta_0_5["time_vec"]
time_vec_zeta_1_0 = processed_file_zeta_1_0["time_vec"]
Δγ_FEM_zeta_0_0 = zeros(length(time_vec_zeta_0_0))
Δγ_FEM_zeta_0_5 = zeros(length(time_vec_zeta_0_5))
Δγ_FEM_zeta_1_0 = zeros(length(time_vec_zeta_1_0))
for t in eachindex(time_vec_zeta_0_0)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_0[t] = 0.2*time_vec_zeta_0_0[t]/maximum(time_vec_zeta_0_0)
end
for t in eachindex(time_vec_zeta_0_5)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_0_5[t] = 0.2*time_vec_zeta_0_5[t]/maximum(time_vec_zeta_0_5)
end
for t in eachindex(time_vec_zeta_1_0)
    # Get the total strain increment at this time step
    Δγ_FEM_zeta_1_0[t] = 0.2*time_vec_zeta_1_0[t]/maximum(time_vec_zeta_1_0)
end
# We find the points at which the boundaries are interfering in the fitting (we know for ζ=1 that this does not occur)
last_point_zeta_0_0_B = findfirst(band_thickness_zeta_0_0_B[2:end] .>= 50.0)
last_point_zeta_0_0_γ = findfirst(band_thickness_zeta_0_0_γ[2:end] .>= 50.0)
last_point_zeta_0_5_B = findfirst(band_thickness_zeta_0_5_B[2:end] .>= 50.0)
last_point_zeta_0_5_γ = findfirst(band_thickness_zeta_0_5_γ[2:end] .>= 50.0)
    

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.95


# Plot initial shear band thickness varying χ
ax0 = plt.subplot(221)
ax0.scatter(mech_result_0_0_chi["γ_t_accumulated_res"][1, 2, loc_0_instant_chi], Λ_0_0_chi[loc_0_instant_chi]./2, s=20, color=colour_map(colour_vec[1]), marker="o", label=L"$\textrm{LSA }\chi_{0}=0.0$")
ax0.scatter(mech_result_0_5_chi["γ_t_accumulated_res"][1, 2, loc_0_5_instant_chi], Λ_0_5_chi[loc_0_5_instant_chi]./2, s=20, color=colour_map(colour_vec[3]), marker="o", label=L"$\textrm{LSA }\chi_{0}=0.5$")
ax0.scatter(mech_result_1_0_chi["γ_t_accumulated_res"][1, 2, loc_1_instant_chi], Λ_1_0_chi[loc_1_instant_chi]./2, s=20, color=colour_map(colour_vec[5]), marker="o", label=L"$\textrm{LSA }\chi_{0}=1.0$")
ax0.scatter(Δγ_FEM_chi_0_0[5], initial_thickness_chi_0_0_B, s=20, color=colour_map(colour_vec[1]), marker="s", label=L"$\textrm{FEM }\chi_{0}=0.0$ ($B$)")
ax0.scatter(Δγ_FEM_chi_0_5[5], initial_thickness_chi_0_5_B, s=20, color=colour_map(colour_vec[3]), marker="s", label=L"$\textrm{FEM }\chi_{0}=0.5$ ($B$)")
ax0.scatter(Δγ_FEM_chi_1_0[5], initial_thickness_chi_1_0_B, s=20, color=colour_map(colour_vec[5]), marker="s", label=L"$\textrm{FEM }\chi_{0}=1.0$ ($B$)")
ax0.scatter(Δγ_FEM_chi_0_0[5], initial_thickness_chi_0_0_γ, s=20, color=colour_map(colour_vec[1]), marker="^", label=L"$\textrm{FEM }\chi_{0}=0.0$ ($\gamma_{21}^{p}$)")
ax0.scatter(Δγ_FEM_chi_0_5[5], initial_thickness_chi_0_5_γ, s=20, color=colour_map(colour_vec[3]), marker="^", label=L"$\textrm{FEM }\chi_{0}=0.5$ ($\gamma_{21}^{p}$)")
ax0.scatter(Δγ_FEM_chi_1_0[5], initial_thickness_chi_1_0_γ, s=20, color=colour_map(colour_vec[5]), marker="^", label=L"$\textrm{FEM }\chi_{0}=1.0$ ($\gamma_{21}^{p}$)")
ax0.set_xlim(0.0, 2.5*Δγ_FEM_chi_0_0[5])
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 15)
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"(a)", transform=ax0.transAxes, fontsize=10)
ax0.legend(loc="upper right", fontsize=8)

# Plot final shear band thickness varying χ
ax1 = plt.subplot(222)
ax1.scatter(Δγ_FEM_chi_0_0[last_point_chi_0_0_B], band_thickness_chi_0_0_B[last_point_chi_0_0_B], s=20, color=colour_map(colour_vec[1]), marker="s", label=L"$\textrm{FEM }\chi_{0}=0.0$ ($B$)")
ax1.scatter(Δγ_FEM_chi_0_5[last_point_chi_0_5_B], band_thickness_chi_0_5_B[last_point_chi_0_5_B], s=20, color=colour_map(colour_vec[3]), marker="s", label=L"$\textrm{FEM }\chi_{0}=0.5$ ($B$)")
ax1.scatter(Δγ_FEM_chi_1_0[end], band_thickness_chi_1_0_B[end], s=20, color=colour_map(colour_vec[5]), marker="s", label=L"$\textrm{FEM }\chi_{0}=1.0$ ($B$)")
ax1.scatter(Δγ_FEM_chi_0_0[last_point_chi_0_0_γ], band_thickness_chi_0_0_γ[last_point_chi_0_0_γ], s=20, color=colour_map(colour_vec[1]), marker="^", label=L"$\textrm{FEM }\chi_{0}=0.0$ ($\gamma_{21}^{p}$)")
ax1.scatter(Δγ_FEM_chi_0_5[last_point_chi_0_5_γ], band_thickness_chi_0_5_γ[last_point_chi_0_5_γ], s=20, color=colour_map(colour_vec[3]), marker="^", label=L"$\textrm{FEM }\chi_{0}=0.5$ ($\gamma_{21}^{p}$)")
ax1.scatter(Δγ_FEM_chi_1_0[end], band_thickness_chi_1_0_γ[end], s=20, color=colour_map(colour_vec[5]), marker="^", label=L"$\textrm{FEM }\chi_{0}=1.0$ ($\gamma_{21}^{p}$)")
ax1.set_xlim(0.0, 2.5*Δγ_FEM_chi_0_0[end])
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 54)
ax1.set_ylabel(L"\textrm{Band thickness (mm)}")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"(b)", transform=ax1.transAxes, fontsize=10)
ax1.legend(loc="upper right", fontsize=8)

# Plot initial shear band thickness varying ζ
ax2 = plt.subplot(223)
ax2.scatter(mech_result_0_0_zeta["γ_t_accumulated_res"][1, 2, loc_0_instant_zeta], Λ_0_0_zeta[loc_0_instant_zeta]./2, s=20, color=colour_map(colour_vec[1]), marker="o", label=L"$\textrm{LSA }\zeta=0.0$")
ax2.scatter(mech_result_0_5_zeta["γ_t_accumulated_res"][1, 2, loc_0_5_instant_zeta], Λ_0_5_zeta[loc_0_5_instant_zeta]./2, s=20, color=colour_map(colour_vec[3]), marker="o", label=L"$\textrm{LSA }\zeta=0.5$")
ax2.scatter(mech_result_1_0_zeta["γ_t_accumulated_res"][1, 2, loc_1_instant_zeta], Λ_1_0_zeta[loc_1_instant_zeta]./2, s=20, color=colour_map(colour_vec[5]), marker="o", label=L"$\textrm{LSA }\zeta=1.0$")
ax2.scatter(Δγ_FEM_zeta_0_0[5], initial_thickness_zeta_0_0_B, s=20, color=colour_map(colour_vec[1]), marker="s", label=L"$\textrm{FEM }\zeta=0.0$ ($B$)")
ax2.scatter(Δγ_FEM_zeta_0_5[5], initial_thickness_zeta_0_5_B, s=20, color=colour_map(colour_vec[3]), marker="s", label=L"$\textrm{FEM }\zeta=0.5$ ($B$)")
ax2.scatter(Δγ_FEM_zeta_1_0[5], initial_thickness_zeta_1_0_B, s=20, color=colour_map(colour_vec[5]), marker="s", label=L"$\textrm{FEM }\zeta=1.0$ ($B$)")
ax2.scatter(Δγ_FEM_zeta_0_0[5], initial_thickness_zeta_0_0_γ, s=20, color=colour_map(colour_vec[1]), marker="^", label=L"$\textrm{FEM }\zeta=0.0$ ($\gamma_{21}^{p}$)")
ax2.scatter(Δγ_FEM_zeta_0_5[5], initial_thickness_zeta_0_5_γ, s=20, color=colour_map(colour_vec[3]), marker="^", label=L"$\textrm{FEM }\zeta=0.5$ ($\gamma_{21}^{p}$)")
ax2.scatter(Δγ_FEM_zeta_1_0[5], initial_thickness_zeta_1_0_γ, s=20, color=colour_map(colour_vec[5]), marker="^", label=L"$\textrm{FEM }\zeta=1.0$ ($\gamma_{21}^{p}$)")
ax2.set_xlim(0.0, 2.5*Δγ_FEM_zeta_0_0[5])
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 16.5)
ax2.set_ylabel(L"\textrm{Band thickness (mm)}")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"(c)", transform=ax2.transAxes, fontsize=10)
ax2.legend(loc="upper right", fontsize=8)

# Plot final shear band thickness varying ζ
ax3 = plt.subplot(224)
ax3.scatter(Δγ_FEM_zeta_0_0[last_point_zeta_0_0_B], band_thickness_zeta_0_0_B[last_point_zeta_0_0_B], s=20, color=colour_map(colour_vec[1]), marker="s", label=L"$\textrm{FEM }\zeta=0.0$ ($B$)")
ax3.scatter(Δγ_FEM_zeta_0_5[last_point_zeta_0_5_B], band_thickness_zeta_0_5_B[last_point_zeta_0_5_B], s=20, color=colour_map(colour_vec[3]), marker="s", label=L"$\textrm{FEM }\zeta=0.5$ ($B$)")
ax3.scatter(Δγ_FEM_zeta_1_0[end], band_thickness_zeta_1_0_B[end], s=20, color=colour_map(colour_vec[5]), marker="s", label=L"$\textrm{FEM }\zeta=1.0$ ($B$)")
ax3.scatter(Δγ_FEM_zeta_0_0[last_point_zeta_0_0_γ], band_thickness_zeta_0_0_γ[last_point_zeta_0_0_γ], s=20, color=colour_map(colour_vec[1]), marker="^", label=L"$\textrm{FEM }\zeta=0.0$ ($\gamma_{21}^{p}$)")
ax3.scatter(Δγ_FEM_zeta_0_5[last_point_zeta_0_5_γ], band_thickness_zeta_0_5_γ[last_point_zeta_0_5_γ], s=20, color=colour_map(colour_vec[3]), marker="^", label=L"$\textrm{FEM }\zeta=0.5$ ($\gamma_{21}^{p}$)")
ax3.scatter(Δγ_FEM_zeta_1_0[end], band_thickness_zeta_1_0_γ[end], s=20, color=colour_map(colour_vec[5]), marker="^", label=L"$\textrm{FEM }\zeta=1.0$ ($\gamma_{21}^{p}$)")
ax3.set_xlim(0.0, 2.5*Δγ_FEM_zeta_0_0[end])
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(0, 51)
ax3.set_ylabel(L"\textrm{Band thickness (mm)}")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"(d)", transform=ax3.transAxes, fontsize=10)
ax3.legend(loc="upper right", fontsize=8)

# Tighten the layout
plt.tight_layout()

# Save it
plt.savefig(figure_filename)