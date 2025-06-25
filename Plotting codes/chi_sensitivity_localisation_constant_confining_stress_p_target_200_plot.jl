#= This is a code to compare the mechanical and localisation behaviours of the new model and the original model while varying the values of χ and ω =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/sensitivity_analysis/"
figure_filename = figure_folder * "chi_sensitivity_constant_confining_stress_shear_p_initial_200.0_localisation.pdf"

# Specify where the data is loaded from
load_folder_nonlinear = "../Data/constant_confining_stress_shear/zeta_0.5_chi_"
load_folder_original = "../Data/constant_confining_stress_shear/original/omega_"
shared_posttag_integration = "_p_initial_200.0/integration_results.jld2"
shared_posttag_localisation = "_p_initial_200.0/Lambda_n_results.jld2"

# Load the results of the new model
mech_result_nonlinear_0_5 = load(load_folder_nonlinear * "0.5" * shared_posttag_integration)
loc_result_nonlinear_0_5 = load(load_folder_nonlinear * "0.5" * shared_posttag_localisation)
loc_truths_nonlinear_0_5 = loc_result_nonlinear_0_5["loc_truth_res"]
Λ_nonlinear_0_5 = loc_result_nonlinear_0_5["Λ_n_res"][1, :]
eigenvector_product_nonlinear_0_5 = loc_result_nonlinear_0_5["eigenvector_orientation_product"]
mech_result_nonlinear_0_0 = load(load_folder_nonlinear * "0.0" * shared_posttag_integration)
loc_result_nonlinear_0_0 = load(load_folder_nonlinear * "0.0" * shared_posttag_localisation)
loc_truths_nonlinear_0_0 = loc_result_nonlinear_0_0["loc_truth_res"]
Λ_nonlinear_0_0 = loc_result_nonlinear_0_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_0_0 = loc_result_nonlinear_0_0["eigenvector_orientation_product"]
mech_result_nonlinear_1_0 = load(load_folder_nonlinear * "1.0" * shared_posttag_integration)
loc_result_nonlinear_1_0 = load(load_folder_nonlinear * "1.0" * shared_posttag_localisation)
loc_truths_nonlinear_1_0 = loc_result_nonlinear_1_0["loc_truth_res"]
Λ_nonlinear_1_0 = loc_result_nonlinear_1_0["Λ_n_res"][1, :]
eigenvector_product_nonlinear_1_0 = loc_result_nonlinear_1_0["eigenvector_orientation_product"]
# Get the results of the original model
mech_result_original_45 = load(load_folder_original * "45.0" * shared_posttag_integration)
loc_result_original_45 = load(load_folder_original * "45.0" * shared_posttag_localisation)
loc_truths_original_45 = loc_result_original_45["loc_truth_res"]
Λ_original_45 = loc_result_original_45["Λ_n_res"][1, :]
eigenvector_product_original_45 = loc_result_original_45["eigenvector_orientation_product"]
mech_result_original_0 = load(load_folder_original * "0.0" * shared_posttag_integration)
loc_result_original_0 = load(load_folder_original * "0.0" * shared_posttag_localisation)
loc_truths_original_0 = loc_result_original_0["loc_truth_res"]
Λ_original_0 = loc_result_original_0["Λ_n_res"][1, :]
eigenvector_product_original_0 = loc_result_original_0["eigenvector_orientation_product"]
mech_result_original_90 = load(load_folder_original * "90.0" * shared_posttag_integration)
loc_result_original_90 = load(load_folder_original * "90.0" * shared_posttag_localisation)
loc_truths_original_90 = loc_result_original_90["loc_truth_res"]
Λ_original_90 = loc_result_original_90["Λ_n_res"][1, :]
eigenvector_product_original_90 = loc_result_original_90["eigenvector_orientation_product"]



# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot Λ vs γ12
ax0 = plt.subplot(121)
ax0.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_0_0], Λ_nonlinear_0_0[loc_truths_nonlinear_0_0]./2, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi_{0}=0.0$")
ax0.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_0_5], Λ_nonlinear_0_5[loc_truths_nonlinear_0_5]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\chi_{0}=0.5$")
ax0.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_1_0], Λ_nonlinear_1_0[loc_truths_nonlinear_1_0]./2, color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\chi_{0}=1.0$")
ax0.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, loc_truths_original_0], Λ_original_0[loc_truths_original_0]./2, color=colour_map(colour_vec[4]), linestyle=line_split[2], label=L"$\bar{\omega}=0^{\circ}$")
ax0.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, loc_truths_original_45], Λ_original_45[loc_truths_original_45]./2, color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$\bar{\omega}=45^{\circ}$")
ax0.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, loc_truths_original_90], Λ_original_90[loc_truths_original_90]./2, color=colour_map(colour_vec[6]), linestyle=line_split[2], label=L"$\bar{\omega}=90^{\circ}$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 100)
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot the eigenvector orieentation product vs γ12
ax2 = plt.subplot(122)
ax2.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_0_0], eigenvector_product_nonlinear_0_0[loc_truths_nonlinear_0_0], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_0_5], eigenvector_product_nonlinear_0_5[loc_truths_nonlinear_0_5], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, loc_truths_nonlinear_1_0], eigenvector_product_nonlinear_1_0[loc_truths_nonlinear_1_0], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, loc_truths_original_0], eigenvector_product_original_0[loc_truths_original_0], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, loc_truths_original_45], eigenvector_product_original_45[loc_truths_original_45], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, loc_truths_original_90], eigenvector_product_original_90[loc_truths_original_90], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 0.85)
ax2.set_ylabel(L"$n_{i}g_{i}$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax2.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.85)
fig.legend(loc=9, ncol=6, borderaxespad=0.)

# Save it
plt.savefig(figure_filename)