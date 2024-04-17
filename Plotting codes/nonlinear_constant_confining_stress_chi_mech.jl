#= This is a code to plot the outputs of the constant confining stress integrations and save the figure for sensitivity on the initial relative porosity =#

using FileIO
using PyPlot
using LaTeXStrings

load_folder = "../Data/constant_confining_stress_shear/nonlinear/chi_"
load_filename_chi_0_0 = load_folder * "0.0_p_frac_0.3/integration_results.jld2"
load_filename_chi_1_0 = load_folder * "1.0_p_frac_0.3/integration_results.jld2"
load_filename_chi_0_5 = "../Data/constant_confining_stress_shear/nonlinear/calibrated_p_frac_0.3/integration_results.jld2"

figure_folder = "../Images/constant_confining_stress/"
figure_filename = figure_folder * "nonlinear_chi_sensitivity_mechanical.pdf"

int_res_0_5 = load(load_filename_chi_0_5)
int_res_0_0 = load(load_filename_chi_0_0)
int_res_1_0 = load(load_filename_chi_1_0)

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=3, ncols=2, figsize=(width_in_inches, 0.75*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.875

# Plot the B
ax0 = plt.subplot(321)
ax0.plot(int_res_0_0["γtotres"][2, 1, :], int_res_0_0["Bres"], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\chi_{0}=0.0$")
ax0.plot(int_res_0_5["γtotres"][2, 1, :], int_res_0_5["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi_{0}=0.5$")
ax0.plot(int_res_1_0["γtotres"][2, 1, :], int_res_1_0["Bres"], color=colour_map(colour_vec[3]), linestyle=line_split[3], label=L"$\chi_{0}=1.0$")
ax0.set_xlim(0.0, 0.2)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 0.75)
ax0.set_ylabel(L"$B$")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot the tau
ax1 = plt.subplot(322)
ax1.plot(int_res_0_0["γtotres"][2, 1, :], int_res_0_0["τres"][2, 1, :], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.plot(int_res_0_5["γtotres"][2, 1, :], int_res_0_5["τres"][2, 1, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(int_res_1_0["γtotres"][2, 1, :], int_res_1_0["τres"][2, 1, :], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 475)
ax1.set_ylabel(L"$\tau_{12} \quad (\textrm{MPa})$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot the phi
ax2 = plt.subplot(323)
ax2.plot(int_res_0_0["γtotres"][2, 1, :], int_res_0_0["φres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax2.plot(int_res_0_5["γtotres"][2, 1, :], int_res_0_5["φres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(int_res_1_0["γtotres"][2, 1, :], int_res_1_0["φres"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 0.75)
ax2.set_ylabel(L"$\phi$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot the chi
ax3 = plt.subplot(324)
ax3.plot(int_res_0_0["γtotres"][2, 1, :], int_res_0_0["χres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.plot(int_res_0_5["γtotres"][2, 1, :], int_res_0_5["χres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(int_res_1_0["γtotres"][2, 1, :], int_res_1_0["χres"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.set_xlim(0.0, 0.2)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
ax3.set_ylim(0, 1.2)
ax3.set_ylabel(L"$\chi$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot the q
ax4 = plt.subplot(325)
ax4.plot(int_res_0_0["γtotres"][2, 1, :], int_res_0_0["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax4.plot(int_res_0_5["γtotres"][2, 1, :], int_res_0_5["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(int_res_1_0["γtotres"][2, 1, :], int_res_1_0["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(0, 825)
ax4.set_ylabel(L"$q \quad (\textrm{MPa})$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot the q vs p
ax5 = plt.subplot(326)
ax5.plot(int_res_0_0["pres"], int_res_0_0["qres"], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax5.plot(int_res_0_5["pres"], int_res_0_5["qres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.plot(int_res_1_0["pres"], int_res_1_0["qres"], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.set_xlim(0, 500)
ax5.set_xlabel(L"$p \quad (\textrm{MPa})$")
ax5.set_ylim(0, 750)
ax5.set_ylabel(L"$q \quad (\textrm{MPa})$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Create the space and make the legend
fig.subplots_adjust(top=0.93)
fig.legend(loc=9, ncol=3, borderaxespad=0.)

# Save it
plt.savefig(figure_filename) 