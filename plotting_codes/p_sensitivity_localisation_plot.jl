#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to compare the localisation behaviours of the new model and the original model while varying the values of p =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "results")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "p_sensitivity_localisation.pdf")

# Specify where the constant volume data is loaded from
load_folder_nonlinear_cv = joinpath(project_root, "data", "constant_volume_shear", "zeta_0.5_chi_0.5_p_initial_")
load_folder_original_cv = joinpath(project_root, "data", "constant_volume_shear", "original", "omega_45.0_p_initial_")
shared_posttag_integration = "/integration_results.jld2"
shared_posttag_localisation = "/Lambda_n_results.jld2"

# Load the results of the new model
mech_result_nonlinear_cv_200 = load(load_folder_nonlinear_cv * "200.0" * shared_posttag_integration)
loc_result_nonlinear_cv_200 = load(load_folder_nonlinear_cv * "200.0" * shared_posttag_localisation)
loc_truths_nonlinear_cv_200 = loc_result_nonlinear_cv_200["loc_truth_res"]
Λ_nonlinear_cv_200 = loc_result_nonlinear_cv_200["Λ_n_res"][1, :]
eigenvector_product_nonlinear_cv_200 = loc_result_nonlinear_cv_200["eigenvector_orientation_product"]
mech_result_nonlinear_cv_100 = load(load_folder_nonlinear_cv * "100.0" * shared_posttag_integration)
loc_result_nonlinear_cv_100 = load(load_folder_nonlinear_cv * "100.0" * shared_posttag_localisation)
loc_truths_nonlinear_cv_100 = loc_result_nonlinear_cv_100["loc_truth_res"]
Λ_nonlinear_cv_100 = loc_result_nonlinear_cv_100["Λ_n_res"][1, :]
eigenvector_product_nonlinear_cv_100 = loc_result_nonlinear_cv_100["eigenvector_orientation_product"]
mech_result_nonlinear_cv_300 = load(load_folder_nonlinear_cv * "300.0" * shared_posttag_integration)
loc_result_nonlinear_cv_300 = load(load_folder_nonlinear_cv * "300.0" * shared_posttag_localisation)
loc_truths_nonlinear_cv_300 = loc_result_nonlinear_cv_300["loc_truth_res"]
Λ_nonlinear_cv_300 = loc_result_nonlinear_cv_300["Λ_n_res"][1, :]
eigenvector_product_nonlinear_cv_300 = loc_result_nonlinear_cv_300["eigenvector_orientation_product"]
# Load the results of the original model
mech_result_original_cv_200 = load(load_folder_original_cv * "200.0" * shared_posttag_integration)
loc_result_original_cv_200 = load(load_folder_original_cv * "200.0" * shared_posttag_localisation)
loc_truths_original_cv_200 = loc_result_original_cv_200["loc_truth_res"]
Λ_original_cv_200 = loc_result_original_cv_200["Λ_n_res"][1, :]
eigenvector_product_original_cv_200 = loc_result_original_cv_200["eigenvector_orientation_product"]
mech_result_original_cv_100 = load(load_folder_original_cv * "100.0" * shared_posttag_integration)
loc_result_original_cv_100 = load(load_folder_original_cv * "100.0" * shared_posttag_localisation)
loc_truths_original_cv_100 = loc_result_original_cv_100["loc_truth_res"]
Λ_original_cv_100 = loc_result_original_cv_100["Λ_n_res"][1, :]
eigenvector_product_original_cv_100 = loc_result_original_cv_100["eigenvector_orientation_product"]
mech_result_original_cv_300 = load(load_folder_original_cv * "300.0" * shared_posttag_integration)
loc_result_original_cv_300 = load(load_folder_original_cv * "300.0" * shared_posttag_localisation)
loc_truths_original_cv_300 = loc_result_original_cv_300["loc_truth_res"]
Λ_original_cv_300 = loc_result_original_cv_300["Λ_n_res"][1, :]
eigenvector_product_original_cv_300 = loc_result_original_cv_300["eigenvector_orientation_product"]


# Specify where the constant confining stress data is loaded from
load_folder_nonlinear_ccs = joinpath(project_root, "data", "constant_confining_stress_shear", "zeta_0.5_chi_0.5_p_initial_")
load_folder_original_ccs = joinpath(project_root, "data", "constant_confining_stress_shear", "original", "omega_45.0_p_initial_")
shared_posttag_integration = "/integration_results.jld2"
shared_posttag_localisation = "/Lambda_n_results.jld2"

# Load the results of the new model
mech_result_nonlinear_ccs_200 = load(load_folder_nonlinear_ccs * "200.0" * shared_posttag_integration)
loc_result_nonlinear_ccs_200 = load(load_folder_nonlinear_ccs * "200.0" * shared_posttag_localisation)
loc_truths_nonlinear_ccs_200 = loc_result_nonlinear_ccs_200["loc_truth_res"]
Λ_nonlinear_ccs_200 = loc_result_nonlinear_ccs_200["Λ_n_res"][1, :]
eigenvector_product_nonlinear_ccs_200 = loc_result_nonlinear_ccs_200["eigenvector_orientation_product"]
mech_result_nonlinear_ccs_100 = load(load_folder_nonlinear_ccs * "100.0" * shared_posttag_integration)
loc_result_nonlinear_ccs_100 = load(load_folder_nonlinear_ccs * "100.0" * shared_posttag_localisation)
loc_truths_nonlinear_ccs_100 = loc_result_nonlinear_ccs_100["loc_truth_res"]
Λ_nonlinear_ccs_100 = loc_result_nonlinear_ccs_100["Λ_n_res"][1, :]
eigenvector_product_nonlinear_ccs_100 = loc_result_nonlinear_ccs_100["eigenvector_orientation_product"]
mech_result_nonlinear_ccs_300 = load(load_folder_nonlinear_ccs * "300.0" * shared_posttag_integration)
loc_result_nonlinear_ccs_300 = load(load_folder_nonlinear_ccs * "300.0" * shared_posttag_localisation)
loc_truths_nonlinear_ccs_300 = loc_result_nonlinear_ccs_300["loc_truth_res"]
Λ_nonlinear_ccs_300 = loc_result_nonlinear_ccs_300["Λ_n_res"][1, :]
eigenvector_product_nonlinear_ccs_300 = loc_result_nonlinear_ccs_300["eigenvector_orientation_product"]
# Load the results of the original model
mech_result_original_ccs_200 = load(load_folder_original_ccs * "200.0" * shared_posttag_integration)
loc_result_original_ccs_200 = load(load_folder_original_ccs * "200.0" * shared_posttag_localisation)
loc_truths_original_ccs_200 = loc_result_original_ccs_200["loc_truth_res"]
Λ_original_ccs_200 = loc_result_original_ccs_200["Λ_n_res"][1, :]
eigenvector_product_original_ccs_200 = loc_result_original_ccs_200["eigenvector_orientation_product"]
mech_result_original_ccs_100 = load(load_folder_original_ccs * "100.0" * shared_posttag_integration)
loc_result_original_ccs_100 = load(load_folder_original_ccs * "100.0" * shared_posttag_localisation)
loc_truths_original_ccs_100 = loc_result_original_ccs_100["loc_truth_res"]
Λ_original_ccs_100 = loc_result_original_ccs_100["Λ_n_res"][1, :]
eigenvector_product_original_ccs_100 = loc_result_original_ccs_100["eigenvector_orientation_product"]
mech_result_original_ccs_300 = load(load_folder_original_ccs * "300.0" * shared_posttag_integration)
loc_result_original_ccs_300 = load(load_folder_original_ccs * "300.0" * shared_posttag_localisation)
loc_truths_original_ccs_300 = loc_result_original_ccs_300["loc_truth_res"]
Λ_original_ccs_300 = loc_result_original_ccs_300["Λ_n_res"][1, :]
eigenvector_product_original_ccs_300 = loc_result_original_ccs_300["eigenvector_orientation_product"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.65*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.905

# Plot Λ vs γ12 for constant volume
ax0 = plt.subplot(221)
ax0.plot(mech_result_nonlinear_cv_100["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_100], Λ_nonlinear_cv_100[loc_truths_nonlinear_cv_100]./2, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$p_{0}=100$ MPa")
ax0.plot(mech_result_nonlinear_cv_200["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_200], Λ_nonlinear_cv_200[loc_truths_nonlinear_cv_200]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$p_{0}=200$ MPa")
ax0.plot(mech_result_nonlinear_cv_300["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_300], Λ_nonlinear_cv_300[loc_truths_nonlinear_cv_300]./2, color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$p_{0}=300$ MPa")
ax0.plot(mech_result_original_cv_100["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_100], Λ_original_cv_100[loc_truths_original_cv_100]./2, color=colour_map(colour_vec[4]), linestyle=line_split[2], label=L"$p_{0}=100$ MPa")
ax0.plot(mech_result_original_cv_200["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_200], Λ_original_cv_200[loc_truths_original_cv_200]./2, color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$p_{0}=200$ MPa")
ax0.plot(mech_result_original_cv_300["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_300], Λ_original_cv_300[loc_truths_original_cv_300]./2, color=colour_map(colour_vec[6]), linestyle=line_split[2], label=L"$p_{0}=300$ MPa")
ax0.set_xlim(0.0, 0.065)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 32)
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)
ax0.set_title(L"$\textrm{Constant volume shear}$", fontsize=10)

# Plot the eigenvector orientation product vs γ12 for constant volume
ax1 = plt.subplot(222)
ax1.plot(mech_result_nonlinear_cv_100["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_100], eigenvector_product_nonlinear_cv_100[loc_truths_nonlinear_cv_100], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_cv_200["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_200], eigenvector_product_nonlinear_cv_200[loc_truths_nonlinear_cv_200], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_cv_300["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_cv_300], eigenvector_product_nonlinear_cv_300[loc_truths_nonlinear_cv_300], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax1.plot(mech_result_original_cv_100["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_100], eigenvector_product_original_cv_100[loc_truths_original_cv_100], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax1.plot(mech_result_original_cv_200["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_200], eigenvector_product_original_cv_200[loc_truths_original_cv_200], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.plot(mech_result_original_cv_300["γ_t_accumulated_res"][1, 2, loc_truths_original_cv_300], eigenvector_product_original_cv_300[loc_truths_original_cv_300], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.065)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 0.75)
ax1.set_ylabel(L"$n_{i}g_{i}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)
ax1.set_title(L"$\textrm{Constant volume shear}$", fontsize=10)

# Plot Λ vs γ12 for constant confining stress
ax2 = plt.subplot(223)
ax2.plot(mech_result_nonlinear_ccs_100["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_100], Λ_nonlinear_ccs_100[loc_truths_nonlinear_ccs_100]./2, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_ccs_200["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_200], Λ_nonlinear_ccs_200[loc_truths_nonlinear_ccs_200]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_ccs_300["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_300], Λ_nonlinear_ccs_300[loc_truths_nonlinear_ccs_300]./2, color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_result_original_ccs_100["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_100], Λ_original_ccs_100[loc_truths_original_ccs_100]./2, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(mech_result_original_ccs_200["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_200], Λ_original_ccs_200[loc_truths_original_ccs_200]./2, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.plot(mech_result_original_ccs_300["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_300], Λ_original_ccs_300[loc_truths_original_ccs_300]./2, color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.065)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 100)
ax2.set_ylabel(L"\textrm{Band thickness (mm)}")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)
ax2.set_title(L"$\textrm{Constant confining stress shear}$", fontsize=10)

# Plot the eigenvector orientation product vs γ12
ax3 = plt.subplot(224)
ax3.plot(mech_result_nonlinear_ccs_100["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_100], eigenvector_product_nonlinear_ccs_100[loc_truths_nonlinear_ccs_100], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_ccs_200["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_200], eigenvector_product_nonlinear_ccs_200[loc_truths_nonlinear_ccs_200], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_ccs_300["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_ccs_300], eigenvector_product_nonlinear_ccs_300[loc_truths_nonlinear_ccs_300], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax3.plot(mech_result_original_ccs_100["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_100], eigenvector_product_original_ccs_100[loc_truths_original_ccs_100], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax3.plot(mech_result_original_ccs_200["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_200], eigenvector_product_original_ccs_200[loc_truths_original_ccs_200], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.plot(mech_result_original_ccs_300["γ_t_accumulated_res"][1, 2, loc_truths_original_ccs_300], eigenvector_product_original_ccs_300[loc_truths_original_ccs_300], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax3.set_xlim(0.0, 0.065)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(0, 0.85)
ax3.set_ylabel(L"$n_{i}g_{i}$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)
ax3.set_title(L"$\textrm{Constant confining stress shear}$", fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.775)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false, title=L"$\textrm{New model}\qquad\qquad\,\,\,\,\textrm{Original model}$", title_fontsize=10, alignment="left")

# Save the figure
plt.savefig(figure_filename)