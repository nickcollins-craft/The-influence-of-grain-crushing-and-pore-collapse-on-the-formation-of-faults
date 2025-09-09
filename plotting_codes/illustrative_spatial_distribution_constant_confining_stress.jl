#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot a representative comparison of the fitted cosine curve with the actual results of the finite element simulation =#
using FileIO
using JLD2
using PyPlot
using LaTeXStrings

script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "discussion")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "illustrative_spatial_distribution_constant_confining_stress.pdf")

# Load the data from the JLD2 file
load_folder = joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_chi_0_0_p_200")
fem_result = load(joinpath(load_folder, "processed_file.jld2"))


# Make it easier to work with the data
B = fem_result["B"]
γ_p = abs.(fem_result["γ_p"][4, :, :])  # Extract the 21 entry
γ_t = abs.(fem_result["γ_t"][4, :, :])  # Extract the 21 entry
time_vec = fem_result["time_vec"]
# Now get the strain rate
γ_t_dot = zeros(size(γ_t))
for t in eachindex(time_vec)[2:end]
    γ_t_dot[:, t] = (γ_t[:, t] - γ_t[:, t - 1])/(time_vec[t] - time_vec[t - 1])
end
x = collect(range(-50/2, 50/2, size(γ_p, 1)))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=1, ncols=3, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

time_index = 25  # The time index to plot, can be changed

# Plot B
ax0 = plt.subplot(131)
ax0.plot(x, B[:, time_index], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylabel(L"$B$")
ax0.set_ylim(-0.005, 0.0525)
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.minorticks_on()

# Plot γ_p_21
ax1 = plt.subplot(132)
ax1.plot(x, γ_p[:, time_index], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylabel(L"$\gamma_{21}^{p}$")
ax1.set_ylim(-0.005, 0.042)
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.minorticks_on()

# Plot γ_t_dot_21
ax2 = plt.subplot(133)
ax2.plot(x, γ_t_dot[:, time_index], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.set_xlim(-25, 25)
ax2.set_xlabel(L"$x$ (mm)")
ax2.set_ylabel(L"$\dot{\gamma}_{21}$ (s)$^{-1}$")
ax2.set_ylim(-0.005, 0.42)
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="black")
ax2.minorticks_on()

plt.tight_layout()

# Save the figure
plt.savefig(figure_filename)