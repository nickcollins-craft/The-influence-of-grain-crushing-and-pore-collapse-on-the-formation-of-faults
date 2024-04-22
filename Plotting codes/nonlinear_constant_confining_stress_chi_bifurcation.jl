#= This is a code to plot the outputs of the constant confining stress localisation analyses and save the figure for sensitivity on the initial relative porosity =#

using FileIO
using PyPlot
using LaTeXStrings

load_folder = "../Data/constant_confining_stress_shear/nonlinear/chi_"
load_filename_chi_0_0_mech = load_folder * "0.0_p_frac_0.3/integration_results.jld2"
load_filename_chi_1_0_mech = load_folder * "1.0_p_frac_0.3/integration_results.jld2"
load_filename_chi_0_5_mech = "../Data/constant_confining_stress_shear/nonlinear/calibrated_p_frac_0.3/integration_results.jld2"
load_filename_chi_0_0_bif_pos = load_folder * "0.0_p_frac_0.3/Lambda_n_positive_results.jld2"
load_filename_chi_1_0_bif_pos = load_folder * "1.0_p_frac_0.3/Lambda_n_positive_results.jld2"
load_filename_chi_0_5_bif_pos = "../Data/constant_confining_stress_shear/nonlinear/calibrated_p_frac_0.3/Lambda_n_positive_results.jld2"
load_filename_chi_0_0_bif_neg = load_folder * "0.0_p_frac_0.3/Lambda_n_negative_results.jld2"
load_filename_chi_1_0_bif_neg = load_folder * "1.0_p_frac_0.3/Lambda_n_negative_results.jld2"
load_filename_chi_0_5_bif_neg = "../Data/constant_confining_stress_shear/nonlinear/calibrated_p_frac_0.3/Lambda_n_negative_results.jld2"

figure_folder = "../Images/constant_confining_stress/"
figure_filename = figure_folder * "nonlinear_chi_sensitivity_bifurcation.pdf"

int_res_0_0 = load(load_filename_chi_0_0_mech)
int_res_1_0 = load(load_filename_chi_1_0_mech)
int_res_0_5 = load(load_filename_chi_0_5_mech)
bif_res_0_0_pos = load(load_filename_chi_0_0_bif_pos)
bif_res_1_0_pos = load(load_filename_chi_1_0_bif_pos)
bif_res_0_5_pos = load(load_filename_chi_0_5_bif_pos)
bif_res_0_0_neg = load(load_filename_chi_0_0_bif_neg)
bif_res_1_0_neg = load(load_filename_chi_1_0_bif_neg)
bif_res_0_5_neg = load(load_filename_chi_0_5_bif_neg)

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.91

# Plot Λ
ax0 = plt.subplot(221)
ax0.plot(int_res_0_0["γtotres"][1, 2, bif_res_0_0_pos["loc_truth_res"]], bif_res_0_0_pos["Λ_n_res"][1, bif_res_0_0_pos["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\chi_{0}=0.0,n_{2}\geq0$")
ax0.plot(int_res_0_5["γtotres"][1, 2, bif_res_0_5_pos["loc_truth_res"]], bif_res_0_5_pos["Λ_n_res"][1, bif_res_0_5_pos["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi_{0}=0.5,n_{2}\geq0$")
ax0.plot(int_res_1_0["γtotres"][1, 2, bif_res_1_0_pos["loc_truth_res"]], bif_res_1_0_pos["Λ_n_res"][1, bif_res_1_0_pos["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[3], label=L"$\chi_{0}=1.0,n_{2}\geq0$")
ax0.plot(int_res_0_0["γtotres"][1, 2, bif_res_0_0_neg["loc_truth_res"]], bif_res_0_0_neg["Λ_n_res"][1, bif_res_0_0_neg["loc_truth_res"]], color=colour_map(colour_vec[5]), linestyle=line_split[5], label=L"$\chi_{0}=0.0,n_{2}\leq0$")
ax0.plot(int_res_0_5["γtotres"][1, 2, bif_res_0_5_neg["loc_truth_res"]], bif_res_0_5_neg["Λ_n_res"][1, bif_res_0_5_neg["loc_truth_res"]], color=colour_map(colour_vec[4]), linestyle=line_split[4], label=L"$\chi_{0}=0.5,n_{2}\leq0$")
ax0.plot(int_res_1_0["γtotres"][1, 2, bif_res_1_0_neg["loc_truth_res"]], bif_res_1_0_neg["Λ_n_res"][1, bif_res_1_0_neg["loc_truth_res"]], color=colour_map(colour_vec[6]), linestyle=line_split[6], label=L"$\chi_{0}=1.0,n_{2}\leq0$")
ax0.set_xlim(0.0, 0.2)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 20)
ax0.set_ylabel(L"$\Lambda$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot n_1
ax1 = plt.subplot(222)
ax1.plot(int_res_0_0["γtotres"][1, 2, bif_res_0_0_pos["loc_truth_res"]], bif_res_0_0_pos["Λ_n_res"][2, bif_res_0_0_pos["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.plot(int_res_0_5["γtotres"][1, 2, bif_res_0_5_pos["loc_truth_res"]], bif_res_0_5_pos["Λ_n_res"][2, bif_res_0_5_pos["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(int_res_1_0["γtotres"][1, 2, bif_res_1_0_pos["loc_truth_res"]], bif_res_1_0_pos["Λ_n_res"][2, bif_res_1_0_pos["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(int_res_0_0["γtotres"][1, 2, bif_res_0_0_neg["loc_truth_res"]], bif_res_0_0_neg["Λ_n_res"][2, bif_res_0_0_neg["loc_truth_res"]], color=colour_map(colour_vec[5]), linestyle=line_split[5])
ax1.plot(int_res_0_5["γtotres"][1, 2, bif_res_0_5_neg["loc_truth_res"]], bif_res_0_5_neg["Λ_n_res"][2, bif_res_0_5_neg["loc_truth_res"]], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax1.plot(int_res_1_0["γtotres"][1, 2, bif_res_1_0_neg["loc_truth_res"]], bif_res_1_0_neg["Λ_n_res"][2, bif_res_1_0_neg["loc_truth_res"]], color=colour_map(colour_vec[6]), linestyle=line_split[6])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 1.15)
ax1.set_ylabel(L"$n_{1}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot Re(β)
ax2 = plt.subplot(223)
ax2.plot(int_res_0_0["γtotres"][1, 2, :], bif_res_0_0_pos["real_part_res"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax2.plot(int_res_0_5["γtotres"][1, 2, :], bif_res_0_5_pos["real_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(int_res_1_0["γtotres"][1, 2, :], bif_res_1_0_pos["real_part_res"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(int_res_0_0["γtotres"][1, 2, :], bif_res_0_0_neg["real_part_res"], color=colour_map(colour_vec[5]), linestyle=line_split[5])
ax2.plot(int_res_0_5["γtotres"][1, 2, :], bif_res_0_5_neg["real_part_res"], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax2.plot(int_res_1_0["γtotres"][1, 2, :], bif_res_1_0_neg["real_part_res"], color=colour_map(colour_vec[6]), linestyle=line_split[6])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(-5E5, 6E7)
ax2.set_ylabel(L"$\Re(\beta)$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot Im(β)
ax3 = plt.subplot(224)
ax3.plot(int_res_0_0["γtotres"][1, 2, :], bif_res_0_0_pos["imaginary_part_res"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.plot(int_res_0_5["γtotres"][1, 2, :], bif_res_0_5_pos["imaginary_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(int_res_1_0["γtotres"][1, 2, :], bif_res_1_0_pos["imaginary_part_res"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(int_res_0_0["γtotres"][1, 2, :], bif_res_0_0_neg["imaginary_part_res"], color=colour_map(colour_vec[5]), linestyle=line_split[5])
ax3.plot(int_res_0_5["γtotres"][1, 2, :], bif_res_0_5_neg["imaginary_part_res"], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax3.plot(int_res_1_0["γtotres"][1, 2, :], bif_res_1_0_neg["imaginary_part_res"], color=colour_map(colour_vec[6]), linestyle=line_split[6])
ax3.set_xlim(0.0, 0.2)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(-0.0007, 0.0007)
ax3.set_ylabel(L"$\Im(\beta)$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Create the space and make the legend
fig.subplots_adjust(top=0.86)
fig.legend(loc=9, ncol=3, borderaxespad=0.)

# Save it
plt.savefig(figure_filename) 