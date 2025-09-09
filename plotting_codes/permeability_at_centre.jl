#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot the evolution of the permeability ratio for all systems at the centre of the system =#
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
figure_filename = joinpath(figure_dir, "permeability_at_centre.pdf")

# Specify where the data is loaded from
load_folder_cv = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_")
load_folder_ccs = joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_chi_")
shared_posttag = "/processed_file.jld2"


# Constant volume p 200 χ 0.5
volume_chi_0_5 = load(load_folder_cv * "0_5_p_200" * shared_posttag)
volume_permeability_chi_0_5 = minimum(volume_chi_0_5["permeability"], dims=1)[1, :]
volume_strain_vec_chi_0_5 = 0.2*volume_chi_0_5["time_vec"]

# Constant confining stress p 200 χ 0.5
stress_chi_0_5 = load(load_folder_ccs * "0_5_p_200" * shared_posttag)
stress_permeability_chi_0_5 = minimum(stress_chi_0_5["permeability"], dims=1)[1, :]
stress_strain_vec_chi_0_5 = 0.2*stress_chi_0_5["time_vec"]

# Constant volume p 200 χ 0.0
volume_chi_0_0 = load(load_folder_cv * "0_0_p_200" * shared_posttag)
volume_permeability_chi_0_0 = minimum(volume_chi_0_0["permeability"], dims=1)[1, :]
volume_strain_vec_chi_0_0 = 0.2*volume_chi_0_0["time_vec"]

# Constant confining stress p 200 χ 0.5
stress_chi_0_0 = load(load_folder_ccs * "0_0_p_200" * shared_posttag)
stress_permeability_chi_0_0 = minimum(stress_chi_0_0["permeability"], dims=1)[1, :]
stress_strain_vec_chi_0_0 = 0.2*stress_chi_0_0["time_vec"]

# Constant volume p 200 χ 1.0
volume_chi_1_0 = load(load_folder_cv * "1_0_p_200" * shared_posttag)
volume_permeability_chi_1_0 = minimum(volume_chi_1_0["permeability"], dims=1)[1, :]
volume_strain_vec_chi_1_0 = 0.2*volume_chi_1_0["time_vec"]

# Constant confining stress p 200 χ 1.0
stress_chi_1_0 = load(load_folder_ccs * "1_0_p_200" * shared_posttag)
stress_permeability_chi_1_0 = minimum(stress_chi_1_0["permeability"], dims=1)[1, :]
stress_strain_vec_chi_1_0 = 0.2*stress_chi_1_0["time_vec"]

# Constant volume p 100 χ 0.5
volume_p_100 = load(load_folder_cv * "0_5_p_100" * shared_posttag)
volume_permeability_p_100 = minimum(volume_p_100["permeability"], dims=1)[1, :]
volume_strain_vec_p_100 = 0.2*volume_p_100["time_vec"]

# Constant confining stress p 100 χ 0.5
stress_p_100 = load(load_folder_ccs * "0_5_p_100" * shared_posttag)
stress_permeability_p_100 = minimum(stress_p_100["permeability"], dims=1)[1, :]
stress_strain_vec_p_100 = 0.2*stress_p_100["time_vec"]

# Constant volume p 300 χ 0.5
volume_p_300 = load(load_folder_cv * "0_5_p_300" * shared_posttag)
volume_permeability_p_300 = minimum(volume_p_300["permeability"], dims=1)[1, :]
volume_strain_vec_p_300 = 0.2*volume_p_300["time_vec"]

# Constant confining stress p 300 χ 0.5
stress_p_300 = load(load_folder_ccs * "0_5_p_300" * shared_posttag)
stress_permeability_p_300 = minimum(stress_p_300["permeability"], dims=1)[1, :]
stress_strain_vec_p_300 = 0.2*stress_p_300["time_vec"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.6*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# Constant volume
ax0 = plt.subplot(121)
ax0.plot(volume_strain_vec_chi_0_0, volume_permeability_chi_0_0, color=colour_map(colour_vec[1]), label=L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=0.0$")
ax0.plot(volume_strain_vec_chi_0_5, volume_permeability_chi_0_5, color=colour_map(colour_vec[2]), label=L"p_{0}=200\textrm{ MPa},\,\chi_{0}=0.5")
ax0.plot(volume_strain_vec_chi_1_0, volume_permeability_chi_1_0, color=colour_map(colour_vec[3]), label=L"$p_{0}=200\textrm{ MPa},\,\chi_{0}=1.0$")
ax0.plot(volume_strain_vec_p_100, volume_permeability_p_100, color=colour_map(colour_vec[4]), label=L"$p_{0}=100\textrm{ MPa},\,\chi_{0}=0.5$")
ax0.plot(volume_strain_vec_p_300, volume_permeability_p_300, color=colour_map(colour_vec[5]), label=L"$p_{0}=300\textrm{ MPa},\,\chi_{0}=0.5$")
ax0.set_yscale("log")
ax0.set_xlim(0, 0.2)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0.00001, 4)
ax0.set_ylabel(L"$\mathcal{R}$")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")

# Constant confining stress
ax1 = plt.subplot(122)
ax1.plot(stress_strain_vec_chi_0_0, stress_permeability_chi_0_0, color=colour_map(colour_vec[1]))
ax1.plot(stress_strain_vec_chi_0_5, stress_permeability_chi_0_5, color=colour_map(colour_vec[2]))
ax1.plot(stress_strain_vec_chi_1_0, stress_permeability_chi_1_0, color=colour_map(colour_vec[3]))
ax1.plot(stress_strain_vec_p_100, stress_permeability_p_100, color=colour_map(colour_vec[4]))
ax1.plot(stress_strain_vec_p_300, stress_permeability_p_300, color=colour_map(colour_vec[5]))
ax1.set_yscale("log")
ax1.set_xlim(0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0.00001, 4)
ax1.set_ylabel(L"$\mathcal{R}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")

# Tighten the layout
plt.tight_layout()


# Add a legend
fig.subplots_adjust(top=0.825)
fig.legend(loc=9, ncol=3, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save the figure
plt.savefig(figure_filename)