#= This is a code to plot the outputs of the constant confining_stress localisation analyses and save the figure for sensitivity on the initial confining stress =#

using FileIO
using PyPlot
using LaTeXStrings

load_folder = "../Data/constant_confining_stress_shear/linear/calibrated_p_frac_0."
load_filename_p_0_3_mech = load_folder * "3/integration_results.jld2"
load_filename_p_0_7_mech = load_folder * "7/integration_results.jld2"
load_filename_p_0_3_bif_pos = load_folder * "3/Lambda_n_positive_results.jld2"
load_filename_p_0_7_bif_pos = load_folder * "7/Lambda_n_positive_results.jld2"
load_filename_p_0_3_bif_neg = load_folder * "3/Lambda_n_negative_results.jld2"
load_filename_p_0_7_bif_neg = load_folder * "7/Lambda_n_negative_results.jld2"

figure_folder = "../Images/constant_confining_stress/"
figure_filename = figure_folder * "linear_p_sensitivity_bifurcation.pdf"

int_res_0_3 = load(load_filename_p_0_3_mech)
int_res_0_7 = load(load_filename_p_0_7_mech)
bif_res_0_3_pos = load(load_filename_p_0_3_bif_pos)
bif_res_0_7_pos = load(load_filename_p_0_7_bif_pos)
bif_res_0_3_neg = load(load_filename_p_0_3_bif_neg)
bif_res_0_7_neg = load(load_filename_p_0_7_bif_neg)

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.91

# Plot Λ
ax0 = plt.subplot(221)
ax0.plot(int_res_0_3["γtotres"][2, 1, bif_res_0_3_pos["loc_truth_res"]], bif_res_0_3_pos["Λ_n_res"][1, bif_res_0_3_pos["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$p_{0}=0.3p^{\textrm{crush}},n_{2}\geq0$")
ax0.plot(int_res_0_7["γtotres"][2, 1, bif_res_0_7_pos["loc_truth_res"]], bif_res_0_7_pos["Λ_n_res"][1, bif_res_0_7_pos["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$p_{0}=0.7p^{\textrm{crush}},n_{2}\geq0$")
ax0.plot(int_res_0_3["γtotres"][2, 1, bif_res_0_3_neg["loc_truth_res"]], bif_res_0_3_neg["Λ_n_res"][1, bif_res_0_3_neg["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[3], label=L"$p_{0}=0.3p^{\textrm{crush}},n_{2}\leq0$")
ax0.plot(int_res_0_7["γtotres"][2, 1, bif_res_0_7_neg["loc_truth_res"]], bif_res_0_7_neg["Λ_n_res"][1, bif_res_0_7_neg["loc_truth_res"]], color=colour_map(colour_vec[4]), linestyle=line_split[4], label=L"$p_{0}=0.7p^{\textrm{crush}},n_{2}\leq0$")
ax0.set_xlim(-0.0075, 0.2)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 65)
ax0.set_ylabel(L"$\Lambda$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot n_1
ax1 = plt.subplot(222)
ax1.plot(int_res_0_3["γtotres"][2, 1, bif_res_0_3_pos["loc_truth_res"]], bif_res_0_3_pos["Λ_n_res"][2, bif_res_0_3_pos["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(int_res_0_7["γtotres"][2, 1, bif_res_0_7_pos["loc_truth_res"]], bif_res_0_7_pos["Λ_n_res"][2, bif_res_0_7_pos["loc_truth_res"]], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.plot(int_res_0_3["γtotres"][2, 1, bif_res_0_3_neg["loc_truth_res"]], bif_res_0_3_neg["Λ_n_res"][2, bif_res_0_3_neg["loc_truth_res"]], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(int_res_0_7["γtotres"][2, 1, bif_res_0_7_neg["loc_truth_res"]], bif_res_0_7_neg["Λ_n_res"][2, bif_res_0_7_neg["loc_truth_res"]], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 1.15)
ax1.set_ylabel(L"$n_{1}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot Re(β)
ax2 = plt.subplot(223)
ax2.plot(int_res_0_3["γtotres"][2, 1, :], bif_res_0_3_pos["real_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(int_res_0_7["γtotres"][2, 1, :], bif_res_0_7_pos["real_part_res"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax2.plot(int_res_0_3["γtotres"][2, 1, :], bif_res_0_3_neg["real_part_res"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(int_res_0_7["γtotres"][2, 1, :], bif_res_0_7_neg["real_part_res"], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(-1E12, 6.5E14)
ax2.set_ylabel(L"$\Re(\beta)$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot Im(β)
ax3 = plt.subplot(224)
ax3.plot(int_res_0_3["γtotres"][2, 1, :], bif_res_0_3_pos["imaginary_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(int_res_0_7["γtotres"][2, 1, :], bif_res_0_7_pos["imaginary_part_res"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.plot(int_res_0_3["γtotres"][2, 1, :], bif_res_0_3_neg["imaginary_part_res"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(int_res_0_7["γtotres"][2, 1, :], bif_res_0_7_neg["imaginary_part_res"], color=colour_map(colour_vec[4]), linestyle=line_split[4])
ax3.set_xlim(0.0, 0.2)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(-0.00001, 0.00001)
ax3.set_ylabel(L"$\Im(\beta)$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Create the space and make the legend
fig.subplots_adjust(top=0.86)
fig.legend(loc=9, ncol=2, borderaxespad=0.)

# Save it
plt.savefig(figure_filename) 