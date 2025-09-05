#= This is a code to compare the localisation behaviours of the new model and the original model while varying the values of χ and ω =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../images/sensitivity_analysis/"
figure_filename = figure_folder * "chi_sensitivity_localisation.pdf"

# Specify where the constant volume data is loaded from
load_folder_nonlinear_constant_volume = "../data/constant_volume_shear/zeta_0.5_chi_"
load_folder_original_constant_volume = "../data/constant_volume_shear/original/omega_"
shared_posttag_integration = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation = "_p_initial_200.0/Lambda_n_results.jld2"

# Load the results of the new model
mech_result_nonlinear_constant_volume_0_5 = load(load_folder_nonlinear_constant_volume * "0.5" * shared_posttag_integration)
loc_result_nonlinear_constant_volume_0_5 = load(load_folder_nonlinear_constant_volume * "0.5" * shared_posttag_localisation)
loc_truths_nonlinear_constant_volume_0_5 = loc_result_nonlinear_constant_volume_0_5["loc_truth_res"]
Λ_nonlinear_constant_volume_0_5 = loc_result_nonlinear_constant_volume_0_5["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_volume_0_5 = loc_result_nonlinear_constant_volume_0_5["eigenvector_orientation_product"]
mech_result_nonlinear_constant_volume_0_0 = load(load_folder_nonlinear_constant_volume * "0.0" * shared_posttag_integration)
loc_result_nonlinear_constant_volume_0_0 = load(load_folder_nonlinear_constant_volume * "0.0" * shared_posttag_localisation)
loc_truths_nonlinear_constant_volume_0_0 = loc_result_nonlinear_constant_volume_0_0["loc_truth_res"]
Λ_nonlinear_constant_volume_0_0 = loc_result_nonlinear_constant_volume_0_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_volume_0_0 = loc_result_nonlinear_constant_volume_0_0["eigenvector_orientation_product"]
mech_result_nonlinear_constant_volume_1_0 = load(load_folder_nonlinear_constant_volume * "1.0" * shared_posttag_integration)
loc_result_nonlinear_constant_volume_1_0 = load(load_folder_nonlinear_constant_volume * "1.0" * shared_posttag_localisation)
loc_truths_nonlinear_constant_volume_1_0 = loc_result_nonlinear_constant_volume_1_0["loc_truth_res"]
Λ_nonlinear_constant_volume_1_0 = loc_result_nonlinear_constant_volume_1_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_volume_1_0 = loc_result_nonlinear_constant_volume_1_0["eigenvector_orientation_product"]
# Get the results of the original model
mech_result_original_constant_volume_45 = load(load_folder_original_constant_volume * "45.0" * shared_posttag_integration)
loc_result_original_constant_volume_45 = load(load_folder_original_constant_volume * "45.0" * shared_posttag_localisation)
loc_truths_original_constant_volume_45 = loc_result_original_constant_volume_45["loc_truth_res"]
Λ_original_constant_volume_45 = loc_result_original_constant_volume_45["Λ_n_res"][1, :]
eigenvector_product_original_constant_volume_45 = loc_result_original_constant_volume_45["eigenvector_orientation_product"]
mech_result_original_constant_volume_0 = load(load_folder_original_constant_volume * "0.0" * shared_posttag_integration)
loc_result_original_constant_volume_0 = load(load_folder_original_constant_volume * "0.0" * shared_posttag_localisation)
loc_truths_original_constant_volume_0 = loc_result_original_constant_volume_0["loc_truth_res"]
Λ_original_constant_volume_0 = loc_result_original_constant_volume_0["Λ_n_res"][1, :]
eigenvector_product_original_constant_volume_0 = loc_result_original_constant_volume_0["eigenvector_orientation_product"]
mech_result_original_constant_volume_90 = load(load_folder_original_constant_volume * "90.0" * shared_posttag_integration)
loc_result_original_constant_volume_90 = load(load_folder_original_constant_volume * "90.0" * shared_posttag_localisation)
loc_truths_original_constant_volume_90 = loc_result_original_constant_volume_90["loc_truth_res"]
Λ_original_constant_volume_90 = loc_result_original_constant_volume_90["Λ_n_res"][1, :]
eigenvector_product_original_constant_volume_90 = loc_result_original_constant_volume_90["eigenvector_orientation_product"]


# Specify where the constant confining stress data is loaded from
load_folder_nonlinear_constant_confining_stress = "../data/constant_confining_stress_shear/zeta_0.5_chi_"
load_folder_original_constant_confining_stress = "../data/constant_confining_stress_shear/original/omega_"
shared_posttag_integration = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation = "_p_initial_200.0/Lambda_n_results.jld2"

# Load the results of the new model
mech_result_nonlinear_constant_confining_stress_0_5 = load(load_folder_nonlinear_constant_confining_stress * "0.5" * shared_posttag_integration)
loc_result_nonlinear_constant_confining_stress_0_5 = load(load_folder_nonlinear_constant_confining_stress * "0.5" * shared_posttag_localisation)
loc_truths_nonlinear_constant_confining_stress_0_5 = loc_result_nonlinear_constant_confining_stress_0_5["loc_truth_res"]
Λ_nonlinear_constant_confining_stress_0_5 = loc_result_nonlinear_constant_confining_stress_0_5["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_confining_stress_0_5 = loc_result_nonlinear_constant_confining_stress_0_5["eigenvector_orientation_product"]
mech_result_nonlinear_constant_confining_stress_0_0 = load(load_folder_nonlinear_constant_confining_stress * "0.0" * shared_posttag_integration)
loc_result_nonlinear_constant_confining_stress_0_0 = load(load_folder_nonlinear_constant_confining_stress * "0.0" * shared_posttag_localisation)
loc_truths_nonlinear_constant_confining_stress_0_0 = loc_result_nonlinear_constant_confining_stress_0_0["loc_truth_res"]
Λ_nonlinear_constant_confining_stress_0_0 = loc_result_nonlinear_constant_confining_stress_0_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_confining_stress_0_0 = loc_result_nonlinear_constant_confining_stress_0_0["eigenvector_orientation_product"]
mech_result_nonlinear_constant_confining_stress_1_0 = load(load_folder_nonlinear_constant_confining_stress * "1.0" * shared_posttag_integration)
loc_result_nonlinear_constant_confining_stress_1_0 = load(load_folder_nonlinear_constant_confining_stress * "1.0" * shared_posttag_localisation)
loc_truths_nonlinear_constant_confining_stress_1_0 = loc_result_nonlinear_constant_confining_stress_1_0["loc_truth_res"]
Λ_nonlinear_constant_confining_stress_1_0 = loc_result_nonlinear_constant_confining_stress_1_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_constant_confining_stress_1_0 = loc_result_nonlinear_constant_confining_stress_1_0["eigenvector_orientation_product"]
# Get the results of the original model
mech_result_original_constant_confining_stress_45 = load(load_folder_original_constant_confining_stress * "45.0" * shared_posttag_integration)
loc_result_original_constant_confining_stress_45 = load(load_folder_original_constant_confining_stress * "45.0" * shared_posttag_localisation)
loc_truths_original_constant_confining_stress_45 = loc_result_original_constant_confining_stress_45["loc_truth_res"]
Λ_original_constant_confining_stress_45 = loc_result_original_constant_confining_stress_45["Λ_n_res"][1, :]
eigenvector_product_original_constant_confining_stress_45 = loc_result_original_constant_confining_stress_45["eigenvector_orientation_product"]
mech_result_original_constant_confining_stress_0 = load(load_folder_original_constant_confining_stress * "0.0" * shared_posttag_integration)
loc_result_original_constant_confining_stress_0 = load(load_folder_original_constant_confining_stress * "0.0" * shared_posttag_localisation)
loc_truths_original_constant_confining_stress_0 = loc_result_original_constant_confining_stress_0["loc_truth_res"]
Λ_original_constant_confining_stress_0 = loc_result_original_constant_confining_stress_0["Λ_n_res"][1, :]
eigenvector_product_original_constant_confining_stress_0 = loc_result_original_constant_confining_stress_0["eigenvector_orientation_product"]
mech_result_original_constant_confining_stress_90 = load(load_folder_original_constant_confining_stress * "90.0" * shared_posttag_integration)
loc_result_original_constant_confining_stress_90 = load(load_folder_original_constant_confining_stress * "90.0" * shared_posttag_localisation)
loc_truths_original_constant_confining_stress_90 = loc_result_original_constant_confining_stress_90["loc_truth_res"]
Λ_original_constant_confining_stress_90 = loc_result_original_constant_confining_stress_90["Λ_n_res"][1, :]
eigenvector_product_original_constant_confining_stress_90 = loc_result_original_constant_confining_stress_90["eigenvector_orientation_product"]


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
text_y_pos = 0.915

# Plot Λ vs γ12 for constant volume
ax0 = plt.subplot(221)
ax0.plot(mech_result_nonlinear_constant_volume_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_0_0], Λ_nonlinear_constant_volume_0_0[loc_truths_nonlinear_constant_volume_0_0]./2, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi_{0}=0.0$")
ax0.plot(mech_result_nonlinear_constant_volume_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_0_5], Λ_nonlinear_constant_volume_0_5[loc_truths_nonlinear_constant_volume_0_5]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\chi_{0}=0.5$")
ax0.plot(mech_result_nonlinear_constant_volume_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_1_0], Λ_nonlinear_constant_volume_1_0[loc_truths_nonlinear_constant_volume_1_0]./2, color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\chi_{0}=1.0$")
ax0.plot(mech_result_original_constant_volume_90["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_90], Λ_original_constant_volume_90[loc_truths_original_constant_volume_90]./2, color=colour_map(colour_vec[4]), linestyle=line_split[2], label=L"$\bar{\omega}=90^{\circ}$")
ax0.plot(mech_result_original_constant_volume_45["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_45], Λ_original_constant_volume_45[loc_truths_original_constant_volume_45]./2, color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$\bar{\omega}=45^{\circ}$")
ax0.plot(mech_result_original_constant_volume_0["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_0], Λ_original_constant_volume_0[loc_truths_original_constant_volume_0]./2, color=colour_map(colour_vec[6]), linestyle=line_split[2], label=L"$\bar{\omega}=0^{\circ}$")
ax0.set_xlim(0.0, 0.05)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 26)
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot the eigenvector orientation product vs γ12 for constant volume
ax1 = plt.subplot(222)
ax1.plot(mech_result_nonlinear_constant_volume_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_0_0], eigenvector_product_nonlinear_constant_volume_0_0[loc_truths_nonlinear_constant_volume_0_0], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_constant_volume_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_0_5], eigenvector_product_nonlinear_constant_volume_0_5[loc_truths_nonlinear_constant_volume_0_5], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_constant_volume_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_volume_1_0], eigenvector_product_nonlinear_constant_volume_1_0[loc_truths_nonlinear_constant_volume_1_0], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax1.plot(mech_result_original_constant_volume_90["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_90], eigenvector_product_original_constant_volume_90[loc_truths_original_constant_volume_90], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax1.plot(mech_result_original_constant_volume_45["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_45], eigenvector_product_original_constant_volume_45[loc_truths_original_constant_volume_45], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.plot(mech_result_original_constant_volume_0["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_volume_0], eigenvector_product_original_constant_volume_0[loc_truths_original_constant_volume_0], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.05)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 0.9)
ax1.set_ylabel(L"$n_{i}g_{i}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot Λ vs γ12 for constant confining stress
ax2 = plt.subplot(223)
ax2.plot(mech_result_nonlinear_constant_confining_stress_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_0_0], Λ_nonlinear_constant_confining_stress_0_0[loc_truths_nonlinear_constant_confining_stress_0_0]./2, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_constant_confining_stress_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_0_5], Λ_nonlinear_constant_confining_stress_0_5[loc_truths_nonlinear_constant_confining_stress_0_5]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_constant_confining_stress_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_1_0], Λ_nonlinear_constant_confining_stress_1_0[loc_truths_nonlinear_constant_confining_stress_1_0]./2, color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_result_original_constant_confining_stress_90["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_90], Λ_original_constant_confining_stress_90[loc_truths_original_constant_confining_stress_90]./2, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(mech_result_original_constant_confining_stress_45["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_45], Λ_original_constant_confining_stress_45[loc_truths_original_constant_confining_stress_45]./2, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.plot(mech_result_original_constant_confining_stress_0["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_0], Λ_original_constant_confining_stress_0[loc_truths_original_constant_confining_stress_0]./2, color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.1)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 100)
ax2.set_ylabel(L"\textrm{Band thickness (mm)}")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot the eigenvector orientation product vs γ12
ax3 = plt.subplot(224)
ax3.plot(mech_result_nonlinear_constant_confining_stress_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_0_0], eigenvector_product_nonlinear_constant_confining_stress_0_0[loc_truths_nonlinear_constant_confining_stress_0_0], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_constant_confining_stress_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_0_5], eigenvector_product_nonlinear_constant_confining_stress_0_5[loc_truths_nonlinear_constant_confining_stress_0_5], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_constant_confining_stress_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_constant_confining_stress_1_0], eigenvector_product_nonlinear_constant_confining_stress_1_0[loc_truths_nonlinear_constant_confining_stress_1_0], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax3.plot(mech_result_original_constant_confining_stress_90["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_90], eigenvector_product_original_constant_confining_stress_90[loc_truths_original_constant_confining_stress_90], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax3.plot(mech_result_original_constant_confining_stress_45["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_45], eigenvector_product_original_constant_confining_stress_45[loc_truths_original_constant_confining_stress_45], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.plot(mech_result_original_constant_confining_stress_0["γ_t_accumulated_res"][1, 2, loc_truths_original_constant_confining_stress_0], eigenvector_product_original_constant_confining_stress_0[loc_truths_original_constant_confining_stress_0], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax3.set_xlim(0.0, 0.1)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(0, 1.0)
ax3.set_ylabel(L"$n_{i}g_{i}$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.825)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false, title=L"\textrm{New model}\qquad\textrm{Original model}", title_fontsize=10, alignment="left")

# Save it
if !isdir(figure_folder)
    mkpath(figure_folder)
end
plt.savefig(figure_filename)