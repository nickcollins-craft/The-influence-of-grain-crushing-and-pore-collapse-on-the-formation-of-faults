#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot cross-sections of the permeability ratio for the extreme and central systems at several strain increments =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "discussion")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "permeability_cross_section.pdf")

# Specify where the data is loaded from
load_folder_cv = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_")
load_folder_ccs = joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_")
shared_posttag = "/processed_file.jld2"


# Constant volume p 200 χ 0.5
volume_chi_0_5 = load(load_folder_cv * "chi_0_5_p_200" * shared_posttag)
volume_permeability_chi_0_5 = volume_chi_0_5["permeability"]
volume_time_vec_chi_0_5 = volume_chi_0_5["time_vec"]
volume_chi_0_5_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_chi_0_5)
volume_chi_0_5_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_chi_0_5)
volume_chi_0_5_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_chi_0_5)
x_volume_chi_0_5 = collect(range(-50/2, 50/2, size(volume_permeability_chi_0_5, 1)))

# Constant confining stress p 200 χ 0.5
stress_chi_0_5 = load(load_folder_ccs * "chi_0_5_p_200" * shared_posttag)
stress_permeability_chi_0_5 = stress_chi_0_5["permeability"]
stress_time_vec_chi_0_5 = stress_chi_0_5["time_vec"]
stress_chi_0_5_time_index_0_25 = findfirst(x -> x >= 0.25, stress_time_vec_chi_0_5)
stress_chi_0_5_time_index_0_5 = findfirst(x -> x >= 0.5, stress_time_vec_chi_0_5)
stress_chi_0_5_time_index_0_75 = findfirst(x -> x >= 0.75, stress_time_vec_chi_0_5)
x_stress_chi_0_5 = collect(range(-50/2, 50/2, size(stress_permeability_chi_0_5, 1)))

# Constant volume p 200 χ 0.0
volume_chi_0_0 = load(load_folder_cv * "chi_0_0_p_200" * shared_posttag)
volume_permeability_chi_0_0 = volume_chi_0_0["permeability"]
volume_time_vec_chi_0_0 = volume_chi_0_0["time_vec"]
volume_chi_0_0_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_chi_0_0)
volume_chi_0_0_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_chi_0_0)
volume_chi_0_0_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_chi_0_0)
x_volume_chi_0_0 = collect(range(-50/2, 50/2, size(volume_permeability_chi_0_0, 1)))

# Constant confining stress p 200 χ 0.0
stress_chi_0_0 = load(load_folder_ccs * "chi_0_0_p_200" * shared_posttag)
stress_permeability_chi_0_0 = stress_chi_0_0["permeability"]
stress_time_vec_chi_0_0 = stress_chi_0_0["time_vec"]
stress_chi_0_0_time_index_0_25 = findfirst(x -> x >= 0.25, stress_time_vec_chi_0_0)
stress_chi_0_0_time_index_0_5 = findfirst(x -> x >= 0.5, stress_time_vec_chi_0_0)
stress_chi_0_0_time_index_0_75 = findfirst(x -> x >= 0.75, stress_time_vec_chi_0_0)
x_stress_chi_0_0 = collect(range(-50/2, 50/2, size(stress_permeability_chi_0_0, 1)))

# Constant volume p 200 χ 1.0
volume_chi_1_0 = load(load_folder_cv * "chi_1_0_p_200" * shared_posttag)
volume_permeability_chi_1_0 = volume_chi_1_0["permeability"]
volume_time_vec_chi_1_0 = volume_chi_1_0["time_vec"]
volume_chi_1_0_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_chi_1_0)
volume_chi_1_0_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_chi_1_0)
volume_chi_1_0_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_chi_1_0)
x_volume_chi_1_0 = collect(range(-50/2, 50/2, size(volume_permeability_chi_1_0, 1)))

# Constant confining stress p 200 χ 1.0
stress_chi_1_0 = load(load_folder_ccs * "chi_1_0_p_200" * shared_posttag)
stress_permeability_chi_1_0 = stress_chi_1_0["permeability"]
stress_time_vec_chi_1_0 = stress_chi_1_0["time_vec"]
stress_chi_1_0_time_index_0_25 = findfirst(x -> x >= 0.25, stress_time_vec_chi_1_0)
stress_chi_1_0_time_index_0_5 = findfirst(x -> x >= 0.5, stress_time_vec_chi_1_0)
stress_chi_1_0_time_index_0_75 = findfirst(x -> x >= 0.75, stress_time_vec_chi_1_0)
x_stress_chi_1_0 = collect(range(-50/2, 50/2, size(stress_permeability_chi_1_0, 1)))

# Constant volume p 100 χ 0.5
volume_p_100 = load(load_folder_cv * "chi_0_5_p_100" * shared_posttag)
volume_permeability_p_100 = volume_p_100["permeability"]
volume_time_vec_p_100 = volume_p_100["time_vec"]
volume_p_100_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_p_100)
volume_p_100_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_p_100)
volume_p_100_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_p_100)
x_volume_p_100 = collect(range(-50/2, 50/2, size(volume_permeability_p_100, 1)))

# Constant confining stress p 100 χ 0.5
stress_p_100 = load(load_folder_ccs * "chi_0_5_p_100" * shared_posttag)
stress_permeability_p_100 = stress_p_100["permeability"]
stress_time_vec_p_100 = stress_p_100["time_vec"]
stress_p_100_time_index_0_25 = findfirst(x -> x >= 0.25, stress_time_vec_p_100)
stress_p_100_time_index_0_5 = findfirst(x -> x >= 0.5, stress_time_vec_p_100)
stress_p_100_time_index_0_75 = findfirst(x -> x >= 0.75, stress_time_vec_p_100)
x_stress_p_100 = collect(range(-50/2, 50/2, size(stress_permeability_p_100, 1)))

# Constant volume p 300 χ 0.5
volume_p_300 = load(load_folder_cv * "chi_0_5_p_300" * shared_posttag)
volume_permeability_p_300 = volume_p_300["permeability"]
volume_time_vec_p_300 = volume_p_300["time_vec"]
volume_p_300_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_p_300)
volume_p_300_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_p_300)
volume_p_300_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_p_300)
x_volume_p_300 = collect(range(-50/2, 50/2, size(volume_permeability_p_300, 1)))

# Constant confining stress p 300 χ 0.5
stress_p_300 = load(load_folder_ccs * "chi_0_5_p_300" * shared_posttag)
stress_permeability_p_300 = stress_p_300["permeability"]
stress_time_vec_p_300 = stress_p_300["time_vec"]
stress_p_300_time_index_0_25 = findfirst(x -> x >= 0.25, stress_time_vec_p_300)
stress_p_300_time_index_0_5 = findfirst(x -> x >= 0.5, stress_time_vec_p_300)
stress_p_300_time_index_0_75 = findfirst(x -> x >= 0.75, stress_time_vec_p_300)
x_stress_p_300 = collect(range(-50/2, 50/2, size(stress_permeability_p_300, 1)))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=5, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("plasma")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.885

# Constant volume p 200 χ 0.5
ax0 = plt.subplot(521)
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, 1], color=colour_map(0.0), label=L"\Delta\gamma_{21}=0.0")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_25], color=colour_map(0.25), label=L"$\Delta\gamma_{21}=0.05$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_5], color=colour_map(0.5), label=L"$\Delta\gamma_{21}=0.1$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_75], color=colour_map(0.75), label=L"$\Delta\gamma_{21}=0.15$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, end], color=colour_map(1.0), label=L"$\Delta\gamma_{21}=0.2$")
ax0.set_yscale("log")
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylim(0.00001, 10)
ax0.set_ylabel(L"$\mathcal{R}$")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)
axins0 = ax0.inset_axes([12.5, 0.0002, 10.0, 0.4], xlim=(5, 20), ylim=(0.85, 1.125), transform=ax0.transData)
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, 1], color=colour_map(0.0))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_p_300_time_index_0_25], color=colour_map(0.25))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_p_300_time_index_0_5], color=colour_map(0.5))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_p_300_time_index_0_75], color=colour_map(0.75))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, end], color=colour_map(1.0))
axins0.tick_params(labelsize=6)
ax0.indicate_inset_zoom(axins0, edgecolor="black")

# Constant confining stress p 200 χ 0.5
ax1 = plt.subplot(522)
ax1.plot(x_stress_chi_0_5, stress_permeability_chi_0_5[:, 1], color=colour_map(0.0))
ax1.plot(x_stress_chi_0_5, stress_permeability_chi_0_5[:, stress_chi_0_5_time_index_0_25], color=colour_map(0.25))
ax1.plot(x_stress_chi_0_5, stress_permeability_chi_0_5[:, stress_chi_0_5_time_index_0_5], color=colour_map(0.5))
ax1.plot(x_stress_chi_0_5, stress_permeability_chi_0_5[:, stress_chi_0_5_time_index_0_75], color=colour_map(0.75))
ax1.plot(x_stress_chi_0_5, stress_permeability_chi_0_5[:, end], color=colour_map(1.0))
ax1.set_yscale("log")
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylim(0.00001, 10)
ax1.set_ylabel(L"$\mathcal{R}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)

# Constant volume p 200 χ 0.0
ax2 = plt.subplot(523)
ax2.plot(x_volume_chi_0_0, volume_permeability_chi_0_0[:, 1], color=colour_map(0.0))
ax2.plot(x_volume_chi_0_0, volume_permeability_chi_0_0[:, volume_chi_0_0_time_index_0_25], color=colour_map(0.25))
ax2.plot(x_volume_chi_0_0, volume_permeability_chi_0_0[:, volume_chi_0_0_time_index_0_5], color=colour_map(0.5))
ax2.plot(x_volume_chi_0_0, volume_permeability_chi_0_0[:, volume_chi_0_0_time_index_0_75], color=colour_map(0.75))
ax2.plot(x_volume_chi_0_0, volume_permeability_chi_0_0[:, end], color=colour_map(1.0))
ax2.set_yscale("log")
ax2.set_xlim(-25, 25)
ax2.set_xlabel(L"$x$ (mm)")
ax2.set_ylim(0.00001, 10)
ax2.set_ylabel(L"$\mathcal{R}$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="black")
ax2.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=0.0$", fontsize=10)

# Constant confining stress p 200 χ 0.0
ax3 = plt.subplot(524)
ax3.plot(x_stress_chi_0_0, stress_permeability_chi_0_0[:, 1], color=colour_map(0.0))
ax3.plot(x_stress_chi_0_0, stress_permeability_chi_0_0[:, stress_chi_0_0_time_index_0_25], color=colour_map(0.25))
ax3.plot(x_stress_chi_0_0, stress_permeability_chi_0_0[:, stress_chi_0_0_time_index_0_5], color=colour_map(0.5))
ax3.plot(x_stress_chi_0_0, stress_permeability_chi_0_0[:, stress_chi_0_0_time_index_0_75], color=colour_map(0.75))
ax3.plot(x_stress_chi_0_0, stress_permeability_chi_0_0[:, end], color=colour_map(1.0))
ax3.set_yscale("log")
ax3.set_xlim(-25, 25)
ax3.set_xlabel(L"$x$ (mm)")
ax3.set_ylim(0.00001, 10)
ax3.set_ylabel(L"$\mathcal{R}$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10, color="black")
ax3.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=0.0$", fontsize=10)

# Constant volume p 200 χ 1.0
ax4 = plt.subplot(525)
ax4.plot(x_volume_chi_1_0, volume_permeability_chi_1_0[:, 1], color=colour_map(0.0))
ax4.plot(x_volume_chi_1_0, volume_permeability_chi_1_0[:, volume_chi_1_0_time_index_0_25], color=colour_map(0.25))
ax4.plot(x_volume_chi_1_0, volume_permeability_chi_1_0[:, volume_chi_1_0_time_index_0_5], color=colour_map(0.5))
ax4.plot(x_volume_chi_1_0, volume_permeability_chi_1_0[:, volume_chi_1_0_time_index_0_75], color=colour_map(0.75))
ax4.plot(x_volume_chi_1_0, volume_permeability_chi_1_0[:, end], color=colour_map(1.0))
ax4.set_yscale("log")
ax4.set_xlim(-25, 25)
ax4.set_xlabel(L"$x$ (mm)")
ax4.set_ylim(0.00001, 10)
ax4.set_ylabel(L"$\mathcal{R}$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10, color="black")
ax4.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=1.0$", fontsize=10)

# Constant confining stress p 200 χ 1.0
ax5 = plt.subplot(526)
ax5.plot(x_stress_chi_0_0, stress_permeability_chi_1_0[:, 1], color=colour_map(0.0))
ax5.plot(x_stress_chi_0_0, stress_permeability_chi_1_0[:, stress_chi_0_0_time_index_0_25], color=colour_map(0.25))
ax5.plot(x_stress_chi_0_0, stress_permeability_chi_1_0[:, stress_chi_0_0_time_index_0_5], color=colour_map(0.5))
ax5.plot(x_stress_chi_0_0, stress_permeability_chi_1_0[:, stress_chi_0_0_time_index_0_75], color=colour_map(0.75))
ax5.plot(x_stress_chi_0_0, stress_permeability_chi_1_0[:, end], color=colour_map(1.0))
ax5.set_yscale("log")
ax5.set_xlim(-25, 25)
ax5.set_xlabel(L"$x$ (mm)")
ax5.set_ylim(0.00001, 10)
ax5.set_ylabel(L"$\mathcal{R}$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10, color="black")
ax5.set_title(L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=1.0$", fontsize=10)

# Constant volume p 100 χ 0.5
ax6 = plt.subplot(527)
ax6.plot(x_volume_p_100, volume_permeability_p_100[:, 1], color=colour_map(0.0))
ax6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_100_time_index_0_25], color=colour_map(0.25))
ax6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_100_time_index_0_5], color=colour_map(0.5))
ax6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_100_time_index_0_75], color=colour_map(0.75))
ax6.plot(x_volume_p_100, volume_permeability_p_100[:, end], color=colour_map(1.0))
ax6.set_yscale("log")
ax6.set_xlim(-25, 25)
ax6.set_xlabel(L"$x$ (mm)")
ax6.set_ylim(0.00001, 10)
ax6.set_ylabel(L"$\mathcal{R}$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10, color="black")
ax6.set_title(L"$p_{0}=100\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)
axins6 = ax6.inset_axes([12.5, 0.0002, 10.0, 0.4], xlim=(7.5, 20), ylim=(0.9, 1.06), transform=ax6.transData)
axins6.plot(x_volume_p_100, volume_permeability_p_100[:, 1], color=colour_map(0.0))
axins6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_300_time_index_0_25], color=colour_map(0.25))
axins6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_300_time_index_0_5], color=colour_map(0.5))
axins6.plot(x_volume_p_100, volume_permeability_p_100[:, volume_p_300_time_index_0_75], color=colour_map(0.75))
axins6.plot(x_volume_p_100, volume_permeability_p_100[:, end], color=colour_map(1.0))
axins6.tick_params(labelsize=6)
ax6.indicate_inset_zoom(axins6, edgecolor="black")

# Constant confining stress p 100 χ 0.5
ax7 = plt.subplot(528)
ax7.plot(x_stress_p_100, stress_permeability_p_100[:, 1], color=colour_map(0.0))
ax7.plot(x_stress_p_100, stress_permeability_p_100[:, stress_p_100_time_index_0_25], color=colour_map(0.25))
ax7.plot(x_stress_p_100, stress_permeability_p_100[:, stress_p_100_time_index_0_5], color=colour_map(0.5))
ax7.plot(x_stress_p_100, stress_permeability_p_100[:, stress_p_100_time_index_0_75], color=colour_map(0.75))
ax7.plot(x_stress_p_100, stress_permeability_p_100[:, end], color=colour_map(1.0))
ax7.set_yscale("log")
ax7.set_xlim(-25, 25)
ax7.set_xlabel(L"$x$ (mm)")
ax7.set_ylim(0.00001, 10)
ax7.set_ylabel(L"$\mathcal{R}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10, color="black")
ax7.set_title(L"$p_{0}=100\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)

# Constant volume p 300 χ 0.5
ax8 = plt.subplot(529)
ax8.plot(x_volume_p_300, volume_permeability_p_300[:, 1], color=colour_map(0.0))
ax8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_25], color=colour_map(0.25))
ax8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_5], color=colour_map(0.5))
ax8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_75], color=colour_map(0.75))
ax8.plot(x_volume_p_300, volume_permeability_p_300[:, end], color=colour_map(1.0))
ax8.set_yscale("log")
ax8.set_xlim(-25, 25)
ax8.set_xlabel(L"$x$ (mm)")
ax8.set_ylim(0.00001, 10)
ax8.set_ylabel(L"$\mathcal{R}$")
ax8.minorticks_on()
ax8.text(text_x_pos, text_y_pos, L"$(i)$", transform=ax8.transAxes, fontsize=10, color="black")
ax8.set_title(L"$p_{0}=300\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)
axins8 = ax8.inset_axes([12.5, 0.0001, 10.0, 0.4], xlim=(7.5, 22.5), ylim=(0.35, 1.1), transform=ax8.transData)
axins8.plot(x_volume_p_300, volume_permeability_p_300[:, 1], color=colour_map(0.0))
axins8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_25], color=colour_map(0.25))
axins8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_5], color=colour_map(0.5))
axins8.plot(x_volume_p_300, volume_permeability_p_300[:, volume_p_300_time_index_0_75], color=colour_map(0.75))
axins8.plot(x_volume_p_300, volume_permeability_p_300[:, end], color=colour_map(1.0))
axins8.tick_params(labelsize=6)
ax8.indicate_inset_zoom(axins8, edgecolor="black")

# Constant confining stress p 300 χ 0.5
ax9 = plt.subplot(5, 2, 10)
ax9.plot(x_stress_p_300, stress_permeability_p_300[:, 1], color=colour_map(0.0))
ax9.plot(x_stress_p_300, stress_permeability_p_300[:, stress_p_300_time_index_0_25], color=colour_map(0.25))
ax9.plot(x_stress_p_300, stress_permeability_p_300[:, stress_p_300_time_index_0_5], color=colour_map(0.5))
ax9.plot(x_stress_p_300, stress_permeability_p_300[:, stress_p_300_time_index_0_75], color=colour_map(0.75))
ax9.plot(x_stress_p_300, stress_permeability_p_300[:, end], color=colour_map(1.0))
ax9.set_yscale("log")
ax9.set_xlim(-25, 25)
ax9.set_xlabel(L"$x$ (mm)")
ax9.set_ylim(0.00001, 10)
ax9.set_ylabel(L"$\mathcal{R}$")
ax9.minorticks_on()
ax9.text(text_x_pos, text_y_pos, L"$(j)$", transform=ax9.transAxes, fontsize=10, color="black")
ax9.set_title(L"$p_{0}=300\textrm{ MPa},\,\chi_{0}=0.5$", fontsize=10)

# Tighten the layout
plt.tight_layout()


# Add a legend
fig.subplots_adjust(top=0.95)
fig.legend(loc=9, ncol=5, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save the figure
plt.savefig(figure_filename)