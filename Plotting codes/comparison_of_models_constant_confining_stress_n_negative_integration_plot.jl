#= This is a code to compare the mechanical and localisation behaviours of the original CBM model and the new model when the new model is set up to best match the old one =#

using FileIO
using PyPlot
using LaTeXStrings
#THIS JUST HERE WHILE I'M TESTING"
using LinearAlgebra


# Give the name of the file to save the figure as
figure_folder = "../Images/model_comparison/"
figure_filename = figure_folder * "constant_confining_stress_shear_comparison_n_negative.pdf"

# Specify where the data is loaded from
load_folder = "../Data/constant_confining_stress_shear/"
original_shared_pretag = "original/omega_"
original_shared_posttag_integration = "_p_frac_0.3/integration_results.jld2"
original_shared_posttag_localisation = "_p_frac_0.3/Lambda_n_negative_results.jld2"
new_shared_pretag = "n_epsilon_0.0_n_phi_0.0_zeta_0.0_chi_"
new_shared_posttag_integration = "_p_initial_120.1/integration_results.jld2"
new_shared_posttag_localisation = "_p_initial_120.1/Lambda_n_negative_results.jld2"

# Load the originals
mech_original_0 = load(load_folder * original_shared_pretag * "0.0" * original_shared_posttag_integration)
mech_original_45 = load(load_folder * original_shared_pretag * "45.0" * original_shared_posttag_integration)
mech_original_90 = load(load_folder * original_shared_pretag * "90.0" * original_shared_posttag_integration)
loc_original_0 = load(load_folder * original_shared_pretag * "0.0" * original_shared_posttag_localisation)
loc_original_45 = load(load_folder * original_shared_pretag * "45.0" * original_shared_posttag_localisation)
loc_original_90 = load(load_folder * original_shared_pretag * "90.0" * original_shared_posttag_localisation)
# Load the new model
mech_new_0 = load(load_folder * new_shared_pretag * "0.0" * new_shared_posttag_integration)
mech_new_0_5 = load(load_folder * new_shared_pretag * "0.5" * new_shared_posttag_integration)
mech_new_1 = load(load_folder * new_shared_pretag * "1.0" * new_shared_posttag_integration)
loc_new_0 = load(load_folder * new_shared_pretag * "0.0" * new_shared_posttag_localisation)
loc_new_0_5 = load(load_folder * new_shared_pretag * "0.5" * new_shared_posttag_localisation)
loc_new_1 = load(load_folder * new_shared_pretag * "1.0" * new_shared_posttag_localisation)


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=4, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# Plot τ12 vs γ12
ax0 = plt.subplot(421)
ax0.plot(mech_original_0["γtotres"][1, 2, :], mech_original_0["τres"][1, 2, :], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\textrm{Original }\bar{\omega}=0$")
ax0.plot(mech_new_1["γtotres"][1, 2, :], mech_new_1["τres"][1, 2, :], color=colour_map(colour_vec[1]), linestyle=line_split[2], label=L"$\textrm{New }\chi=1$")
ax0.plot(mech_original_45["γtotres"][1, 2, :], mech_original_45["τres"][1, 2, :], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\textrm{Original }\bar{\omega}=\pi/4$")
ax0.plot(mech_new_0_5["γtotres"][1, 2, :], mech_new_0_5["τres"][1, 2, :], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\textrm{New }\chi=0.5$")
ax0.plot(mech_original_90["γtotres"][1, 2, :], mech_original_90["τres"][1, 2, :], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\textrm{Original }\bar{\omega}=\pi/2$")
ax0.plot(mech_new_0["γtotres"][1, 2, :], mech_new_0["τres"][1, 2, :], color=colour_map(colour_vec[3]), linestyle=line_split[2], label=L"$\textrm{New }\chi=0$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
#ax0.set_ylim(0, 95)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
ax1.plot(mech_original_0["γtotres"][1, 2, :], mech_original_0["pres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_new_1["γtotres"][1, 2, :], mech_new_1["pres"], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax1.plot(mech_original_45["γtotres"][1, 2, :], mech_original_45["pres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(mech_new_0_5["γtotres"][1, 2, :], mech_new_0_5["pres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.plot(mech_original_90["γtotres"][1, 2, :], mech_original_90["pres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax1.plot(mech_new_0["γtotres"][1, 2, :], mech_new_0["pres"], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
#ax1.set_ylim(0, 135)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
ax2.plot(mech_original_0["γtotres"][1, 2, :], mech_original_0["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_new_1["γtotres"][1, 2, :], mech_new_1["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax2.plot(mech_original_45["γtotres"][1, 2, :], mech_original_45["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_new_0_5["γtotres"][1, 2, :], mech_new_0_5["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax2.plot(mech_original_90["γtotres"][1, 2, :], mech_original_90["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_new_0["γtotres"][1, 2, :], mech_new_0["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
#ax2.set_ylim(0, 205)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
ax3.plot(mech_original_0["pres"], mech_original_0["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_new_1["pres"], mech_new_1["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax3.plot(mech_original_45["pres"], mech_original_45["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(mech_new_0_5["pres"], mech_new_0_5["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.plot(mech_original_90["pres"], mech_original_90["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax3.plot(mech_new_0["pres"], mech_new_0["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[2])
#ax3.set_xlim(0.0, 125)
ax3.set_xlabel(L"$p$ (MPa)")
#ax3.set_ylim(0, 195)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
ax4.plot(mech_original_0["γtotres"][1, 2, :], mech_original_0["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(mech_new_1["γtotres"][1, 2, :], mech_new_1["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax4.plot(mech_original_45["γtotres"][1, 2, :], mech_original_45["Bres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax4.plot(mech_new_0_5["γtotres"][1, 2, :], mech_new_0_5["Bres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax4.plot(mech_original_90["γtotres"][1, 2, :], mech_original_90["Bres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax4.plot(mech_new_0["γtotres"][1, 2, :], mech_new_0["Bres"], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.01, 1.0)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot Λ vs γ12
ax5 = plt.subplot(426)
ax5.plot(mech_original_0["γtotres"][1, 2, loc_original_0["loc_truth_res"]], loc_original_0["Λ_n_res"][1, loc_original_0["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.plot(mech_new_1["γtotres"][1, 2, loc_new_1["loc_truth_res"]], loc_new_1["Λ_n_res"][1, loc_new_1["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax5.plot(mech_original_45["γtotres"][1, 2, loc_original_45["loc_truth_res"]], loc_original_45["Λ_n_res"][1, loc_original_45["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax5.plot(mech_new_0_5["γtotres"][1, 2, loc_new_0_5["loc_truth_res"]], loc_new_0_5["Λ_n_res"][1, loc_new_0_5["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax5.plot(mech_original_90["γtotres"][1, 2, loc_original_90["loc_truth_res"]], loc_original_90["Λ_n_res"][1, loc_original_90["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax5.plot(mech_new_0["γtotres"][1, 2, loc_new_0["loc_truth_res"]], loc_new_0["Λ_n_res"][1, loc_new_0["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0, 20)
ax5.set_ylabel(L"$\Lambda$ (mm)")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot n1 vs γ12
ax6 = plt.subplot(427)
ax6.plot(mech_original_0["γtotres"][1, 2, loc_original_0["loc_truth_res"]], loc_original_0["Λ_n_res"][2, loc_original_0["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax6.plot(mech_new_1["γtotres"][1, 2, loc_new_1["loc_truth_res"]], loc_new_1["Λ_n_res"][2, loc_new_1["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax6.plot(mech_original_45["γtotres"][1, 2, loc_original_45["loc_truth_res"]], loc_original_45["Λ_n_res"][2, loc_original_45["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax6.plot(mech_new_0_5["γtotres"][1, 2, loc_new_0_5["loc_truth_res"]], loc_new_0_5["Λ_n_res"][2, loc_new_0_5["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax6.plot(mech_original_90["γtotres"][1, 2, loc_original_90["loc_truth_res"]], loc_original_90["Λ_n_res"][2, loc_original_90["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax6.plot(mech_new_0["γtotres"][1, 2, loc_new_0["loc_truth_res"]], loc_new_0["Λ_n_res"][2, loc_new_0["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(-0.05, 1.0)
ax6.set_ylabel(L"$n_{1}$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot n_i*g_i vs γ12
ax7 = plt.subplot(428)
ax7.plot(mech_original_0["γtotres"][1, 2, loc_original_0["loc_truth_res"]], loc_original_0["eigenvector_orientation_product"][loc_original_0["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax7.plot(mech_new_1["γtotres"][1, 2, loc_new_1["loc_truth_res"]], loc_new_1["eigenvector_orientation_product"][loc_new_1["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[2])
ax7.plot(mech_original_45["γtotres"][1, 2, loc_original_45["loc_truth_res"]], loc_original_45["eigenvector_orientation_product"][loc_original_45["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax7.plot(mech_new_0_5["γtotres"][1, 2, loc_new_0_5["loc_truth_res"]], loc_new_0_5["eigenvector_orientation_product"][loc_new_0_5["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax7.plot(mech_original_90["γtotres"][1, 2, loc_original_90["loc_truth_res"]], loc_original_90["eigenvector_orientation_product"][loc_original_90["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax7.plot(mech_new_0["γtotres"][1, 2, loc_new_0["loc_truth_res"]], loc_new_0["eigenvector_orientation_product"][loc_new_0["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[2])
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_ylim(-1.0, 1.0)
ax7.set_ylabel(L"$n_{i}g_{i}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()
# Create the space and make the legend
fig.subplots_adjust(top=0.93)
fig.legend(loc=9, ncol=3, borderaxespad=0.)

# Save it
#plt.savefig(figure_filename)