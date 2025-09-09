#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot a representative comparison of the fitted cosine curve with the actual results of the finite element simulation =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "FEM")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
# Specify where the figure is saved
figure_filename = joinpath(figure_dir, "representative_cosine_fitting.pdf")

# Load the data from the JLD2 file
data_folder = joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_0_5_p_200")
fitting_data = load(joinpath(data_folder, "fitting_results.jld2"))
fem_result = load(joinpath(data_folder, "processed_file.jld2"))


# Make it easier to work with the data
x = fitting_data["x"]
B_fitted = fitting_data["B_fitted"]
γ_p_fitted = fitting_data["γ_p_fitted"]
B = fem_result["B"]
γ_p = abs.(fem_result["γ_p"][4, :, :])  # Extract the 21 entry


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(121)
ax0.plot(x, B[:, 20], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$B$")
ax0.plot(x, B_fitted[:, 20], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$B_{\textrm{fitted}}$")
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylabel(L"$B$")
ax0.set_ylim(-0.01, 0.435)
ax0.legend(loc="upper right", fontsize=10)
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.minorticks_on()

# Plot γ_p_21
ax1 = plt.subplot(122)
ax1.plot(x, γ_p[:, 20], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\gamma_{21}^{p}$")
ax1.plot(x, γ_p_fitted[:, 20], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\gamma_{21, \textrm{fitted}}^{p}$")
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylabel(L"$\dot{\gamma}_{21}$ (s)$^{-1}$")
ax1.set_ylim(-0.005, 0.19)
ax1.legend(loc="upper right", fontsize=10)
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.minorticks_on()

plt.tight_layout()

# Save the figure
plt.savefig(figure_filename)