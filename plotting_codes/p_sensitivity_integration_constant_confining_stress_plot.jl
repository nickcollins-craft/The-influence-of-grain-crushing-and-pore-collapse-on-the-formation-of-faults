#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to compare the mechanical behaviour of the new and old model and varying p =#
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
figure_filename = joinpath(figure_dir, "p_sensitivity_constant_confining_stress_shear.pdf")

# Specify where the data is loaded from
load_folder_nonlinear = joinpath(project_root, "data", "constant_confining_stress_shear", "zeta_0.5_chi_0.5_p_initial_")
load_folder_original = joinpath(project_root, "data", "constant_confining_stress_shear", "original", "omega_45.0_p_initial_")
shared_posttag_integration = "/integration_results.jld2"

# Load the results of the new model for different p values
mech_result_nonlinear_100 = load(load_folder_nonlinear * "100.0" * shared_posttag_integration)
mech_result_nonlinear_200 = load(load_folder_nonlinear * "200.0" * shared_posttag_integration)
mech_result_nonlinear_300 = load(load_folder_nonlinear * "300.0" * shared_posttag_integration)
# Load the results of the original model for different p values
mech_result_original_100 = load(load_folder_original * "100.0" * shared_posttag_integration)
mech_result_original_200 = load(load_folder_original * "200.0" * shared_posttag_integration)
mech_result_original_300 = load(load_folder_original * "300.0" * shared_posttag_integration)

# Work out the apparent dilation coefficient for the new model
γ_s_p_dot_nonlinear_100 = mech_result_nonlinear_100["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_100 = mech_result_nonlinear_100["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_100 = ε_v_p_dot_nonlinear_100./γ_s_p_dot_nonlinear_100
γ_s_p_dot_nonlinear_200 = mech_result_nonlinear_200["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_200 = mech_result_nonlinear_200["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_200 = ε_v_p_dot_nonlinear_200./γ_s_p_dot_nonlinear_200
γ_s_p_dot_nonlinear_300 = mech_result_nonlinear_300["γ_s_p_dot_res"]
ε_v_p_dot_nonlinear_300 = mech_result_nonlinear_300["ε_v_p_dot_res"]
apparent_dilation_coefficient_nonlinear_300 = ε_v_p_dot_nonlinear_300./γ_s_p_dot_nonlinear_300
# Work out the apparent dilation coefficient for the original model
γ_s_p_dot_original_100 = mech_result_original_100["γ_s_p_dot_res"]
ε_v_p_dot_original_100 = mech_result_original_100["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_100 = ε_v_p_dot_original_100./γ_s_p_dot_original_100
γ_s_p_dot_original_200 = mech_result_original_200["γ_s_p_dot_res"]
ε_v_p_dot_original_200 = mech_result_original_200["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_200 = ε_v_p_dot_original_200./γ_s_p_dot_original_200
γ_s_p_dot_original_300 = mech_result_original_300["γ_s_p_dot_res"]
ε_v_p_dot_original_300 = mech_result_original_300["ε_v_p_dot_res"]
apparent_dilation_coefficient_original_300 = ε_v_p_dot_original_300./γ_s_p_dot_original_300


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
text_x_pos = 0.008
text_y_pos = 0.915

# Plot τ12 vs γ12
ax0 = plt.subplot(421)
ax0.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["τres"][1, 2, :], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$p_{0}=100$ MPa")
ax0.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["τres"][1, 2, :], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$p_{0}=200$ MPa")
ax0.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["τres"][1, 2, :], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$p_{0}=300$ MPa")
ax0.plot(mech_result_original_100["γ_t_accumulated_res"][1, 2, :], mech_result_original_100["τres"][1, 2, :], color=colour_map(colour_vec[4]), linestyle=line_split[2], label=L"$p_{0}=100$ MPa")
ax0.plot(mech_result_original_200["γ_t_accumulated_res"][1, 2, :], mech_result_original_200["τres"][1, 2, :], color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$p_{0}=200$ MPa")
ax0.plot(mech_result_original_300["γ_t_accumulated_res"][1, 2, :], mech_result_original_300["τres"][1, 2, :], color=colour_map(colour_vec[6]), linestyle=line_split[2], label=L"$p_{0}=300$ MPa")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 310)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
ax1.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["pres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["pres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["pres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax1.plot(mech_result_original_100["γ_t_accumulated_res"][1, 2, :], mech_result_original_100["pres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax1.plot(mech_result_original_200["γ_t_accumulated_res"][1, 2, :], mech_result_original_200["pres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.plot(mech_result_original_300["γ_t_accumulated_res"][1, 2, :], mech_result_original_300["pres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 340)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
ax2.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["q_e_res"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["q_e_res"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax2.plot(mech_result_original_100["γ_t_accumulated_res"][1, 2, :], mech_result_original_100["qres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(mech_result_original_200["γ_t_accumulated_res"][1, 2, :], mech_result_original_200["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.plot(mech_result_original_300["γ_t_accumulated_res"][1, 2, :], mech_result_original_300["qres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 525)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
ax3.plot(mech_result_nonlinear_100["pres"], mech_result_nonlinear_100["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_200["pres"], mech_result_nonlinear_200["q_e_res"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(mech_result_nonlinear_300["pres"], mech_result_nonlinear_300["q_e_res"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax3.plot(mech_result_original_100["pres"], mech_result_original_100["qres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax3.plot(mech_result_original_200["pres"], mech_result_original_200["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.plot(mech_result_original_300["pres"], mech_result_original_300["qres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax3.set_xlim(0.0, 305)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0, 525)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
ax4.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["Bres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax4.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["Bres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax4.plot(mech_result_original_100["γ_t_accumulated_res"][1, 2, :], mech_result_original_100["Bres"], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax4.plot(mech_result_original_200["γ_t_accumulated_res"][1, 2, :], mech_result_original_200["Bres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax4.plot(mech_result_original_300["γ_t_accumulated_res"][1, 2, :], mech_result_original_300["Bres"], color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.005, 1.0)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot φ vs γ12
ax5 = plt.subplot(426)
ax5.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["φres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["φres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax5.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["φres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0.774, 0.83)
ax5.set_ylabel(L"$\phi$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot χ vs γ12
ax6 = plt.subplot(427)
ax6.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_100["χres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax6.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_200["χres"], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax6.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], mech_result_nonlinear_300["χres"], color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(-0.005, 0.575)
ax6.set_ylabel(L"$\chi$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot apparent dilation coefficient vs γ12
ax7 = plt.subplot(428)
ax7.plot(mech_result_nonlinear_100["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_100, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax7.plot(mech_result_nonlinear_200["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_200, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax7.plot(mech_result_nonlinear_300["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_nonlinear_300, color=colour_map(colour_vec[3]), linestyle=line_split[1])
ax7.plot(mech_result_original_100["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_100, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax7.plot(mech_result_original_200["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_200, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax7.plot(mech_result_original_300["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficient_original_300, color=colour_map(colour_vec[6]), linestyle=line_split[2])
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_ylim(-0.05, 5.0)
ax7.set_ylabel(L"$\dot{\varepsilon}_{v}^{p}/\dot{\gamma}_{s}^{p}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.91)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false, title=L"$\textrm{New model}\qquad\qquad\,\,\textrm{Original model}$", title_fontsize=10, alignment="left")

# Save the figure
plt.savefig(figure_filename)