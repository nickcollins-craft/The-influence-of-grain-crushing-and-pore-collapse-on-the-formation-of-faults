#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot cross-sections of the permeability ratio for the ζ=1, p=100 MPa system at several strain increments =#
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
figure_filename = joinpath(figure_dir, "permeability_cross_section_zeta_1_constant_volume.pdf")

# Specify where the data is loaded from
file_name = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_1_0_chi_0_5_p_100/processed_file.jld2")


# Constant volume p 200 χ 0.5
volume_chi_0_5 = load(file_name)
volume_permeability_chi_0_5 = volume_chi_0_5["permeability"]
volume_time_vec_chi_0_5 = volume_chi_0_5["time_vec"]
volume_chi_0_5_time_index_0_25 = findfirst(x -> x >= 0.25, volume_time_vec_chi_0_5)
volume_chi_0_5_time_index_0_5 = findfirst(x -> x >= 0.5, volume_time_vec_chi_0_5)
volume_chi_0_5_time_index_0_75 = findfirst(x -> x >= 0.75, volume_time_vec_chi_0_5)
x_volume_chi_0_5 = collect(range(-50/2, 50/2, size(volume_permeability_chi_0_5, 1)))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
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
ax0 = plt.subplot(111)
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, 1], color=colour_map(0.0), label=L"\Delta\gamma_{21}=0.0")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_25], color=colour_map(0.25), label=L"$\Delta\gamma_{21}=0.05$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_5], color=colour_map(0.5), label=L"$\Delta\gamma_{21}=0.1$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_75], color=colour_map(0.75), label=L"$\Delta\gamma_{21}=0.15$")
ax0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, end], color=colour_map(1.0), label=L"$\Delta\gamma_{21}=0.2$")
ax0.set_yscale("log")
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylim(0.00003, 3)
ax0.set_ylabel(L"$\mathcal{R}$")
ax0.minorticks_on()
ax0.legend(loc=3, fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)
axins0 = ax0.inset_axes([10.0, 0.0001, 12.5, 0.3], xlim=(0.25, 15), ylim=(0.95, 1.3), transform=ax0.transData)
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, 1], color=colour_map(0.0))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_25], color=colour_map(0.25))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_5], color=colour_map(0.5))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, volume_chi_0_5_time_index_0_75], color=colour_map(0.75))
axins0.plot(x_volume_chi_0_5, volume_permeability_chi_0_5[:, end], color=colour_map(1.0))
axins0.tick_params(labelsize=10)
ax0.indicate_inset_zoom(axins0, edgecolor="black")

# Tighten the layout
plt.tight_layout()

# Save the figure
plt.savefig(figure_filename)