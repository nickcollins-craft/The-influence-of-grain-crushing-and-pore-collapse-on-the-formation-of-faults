#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to compare the mechanical behaviour of the new and old model varying χ and ω under constant confining stress =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "sensitivity_analysis")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "chi_sensitivity_constant_confining_stress_shear_p_initial_200.0.pdf")

# Specify where the data is loaded from
load_folder_nonlinear = joinpath(project_root, "data", "constant_confining_stress_shear", "zeta_0.5_chi_")
load_folder_original = joinpath(project_root, "data", "constant_confining_stress_shear", "original", "omega_")
shared_posttag_integration = "_p_initial_200.0/integration_results.jld2"

# Load the results of the new model
mech_result_nonlinear_0_5 = load(load_folder_nonlinear * "0.5" * shared_posttag_integration)
mech_result_nonlinear_0_0 = load(load_folder_nonlinear * "0.0" * shared_posttag_integration)
mech_result_nonlinear_1_0 = load(load_folder_nonlinear * "1.0" * shared_posttag_integration)
# Load the results of the original model
mech_result_original_45 = load(load_folder_original * "45.0" * shared_posttag_integration)
mech_result_original_0 = load(load_folder_original * "0.0" * shared_posttag_integration)
mech_result_original_90 = load(load_folder_original * "90.0" * shared_posttag_integration)

# Work out the apparent dilation coefficient
γ_s_p_dot_nonlinear_0_5 = mech_result_nonlinear_0_5["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_0_5 = mech_result_nonlinear_0_5["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_0_5 = ε_v_p_dot_nonlinear_0_5./γ_s_p_dot_nonlinear_0_5
γ_s_p_dot_nonlinear_0_0 = mech_result_nonlinear_0_0["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_0_0 = mech_result_nonlinear_0_0["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_0_0 = ε_v_p_dot_nonlinear_0_0./γ_s_p_dot_nonlinear_0_0
γ_s_p_dot_nonlinear_1_0 = mech_result_nonlinear_1_0["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_1_0 = mech_result_nonlinear_1_0["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_1_0 = ε_v_p_dot_nonlinear_1_0./γ_s_p_dot_nonlinear_1_0
# Work out the apparent dilation coefficient for the original model
γ_s_p_dot_original_45 = mech_result_original_45["γ_s_p_dot_res"]
ε_v_p_dot_original_45 = mech_result_original_45["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_45 = ε_v_p_dot_original_45./γ_s_p_dot_original_45
γ_s_p_dot_original_0 = mech_result_original_0["γ_s_p_dot_res"]
ε_v_p_dot_original_0 = mech_result_original_0["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_0 = ε_v_p_dot_original_0./γ_s_p_dot_original_0
γ_s_p_dot_original_90 = mech_result_original_90["γ_s_p_dot_res"]
ε_v_p_dot_original_90 = mech_result_original_90["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_90 = ε_v_p_dot_original_90./γ_s_p_dot_original_90


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=4, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot τ12 vs γ12
ax0 = plt.subplot(421)
ax0.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["τres"][1, 2, :], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi_{0}=0.0$")
ax0.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["τres"][1, 2, :], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\chi_{0}=0.5$")
ax0.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["τres"][1, 2, :], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\chi_{0}=1.0$")
ax0.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, :], mech_result_original_90["τres"][1, 2, :], color=colour_map(colour_vec[4]), linestyle=line_split[2],label=L"$\bar{\omega}=90.0^\circ$")
ax0.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, :], mech_result_original_45["τres"][1, 2, :], color=colour_map(colour_vec[5]), linestyle=line_split[2],label=L"$\bar{\omega}=45.0^\circ$")
ax0.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, :], mech_result_original_0["τres"][1, 2, :], color=colour_map(colour_vec[6]), linestyle=line_split[2],label=L"$\bar{\omega}=0.0^\circ$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 235)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
ax1.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["pres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["pres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["pres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax1.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, :], mech_result_original_90["pres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax1.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, :], mech_result_original_45["pres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, :], mech_result_original_0["pres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 230)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
ax2.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["q_e_res"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["q_e_res"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, :], mech_result_original_90["qres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, :], mech_result_original_45["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, :], mech_result_original_0["qres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 400)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
ax3.plot(mech_result_nonlinear_0_0["pres"], mech_result_nonlinear_0_0["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_0_5["pres"], mech_result_nonlinear_0_5["q_e_res"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_1_0["pres"], mech_result_nonlinear_1_0["q_e_res"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax3.plot(mech_result_original_90["pres"], mech_result_original_90["qres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax3.plot(mech_result_original_45["pres"], mech_result_original_45["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.plot(mech_result_original_0["pres"], mech_result_original_0["qres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax3.set_xlim(0.0, 210)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0, 400)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
ax4.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["Bres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax4.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["Bres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax4.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, :], mech_result_original_90["Bres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax4.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, :], mech_result_original_45["Bres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax4.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, :], mech_result_original_0["Bres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.005, 1.0)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot φ vs γ12
ax5 = plt.subplot(426)
ax5.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["φres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["φres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax5.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["φres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0.745, 0.82)
ax5.set_ylabel(L"$\phi$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot χ vs γ12
ax6 = plt.subplot(427)
ax6.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_0["χres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax6.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_0_5["χres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax6.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_1_0["χres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(-0.05, 1.15)
ax6.set_ylabel(L"$\chi$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot apparent dilation coefficient vs γ12
ax7 = plt.subplot(428)
ax7.plot(mech_result_nonlinear_0_0["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_0_0, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax7.plot(mech_result_nonlinear_0_5["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_0_5, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax7.plot(mech_result_nonlinear_1_0["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_1_0, color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax7.plot(mech_result_original_90["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_90, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax7.plot(mech_result_original_45["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_45, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax7.plot(mech_result_original_0["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_0, color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_ylim(-0.005, 2.5)
ax7.set_ylabel(L"$\dot{\varepsilon}_{v}^{p}/\dot{\gamma}_{s}^{p}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.91)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false, title=L"\textrm{New model}\qquad\textrm{Original model}", title_fontsize=10, alignment="left")

# Save the figure
plt.savefig(figure_filename)