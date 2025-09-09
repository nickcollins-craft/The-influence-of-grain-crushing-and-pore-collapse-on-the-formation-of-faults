#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to show how the shape of the yield surface of the new model changes with varying ζ =#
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
figure_filename = joinpath(figure_dir, "zeta_sensitivity_yield_surface.pdf")

# Specify where the data is loaded from
load_data = joinpath(project_root, "data", "yield_surface", "zeta_sensitivity", "zeta_varying_yield_surface_points.jld2")

# Load the points
yield_surface = load(load_data)

# Extract the points
yield_surface_points = yield_surface["yield_surface_points"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# New model, χ = 0.5, B = 0, vary ζ
ax0 = plt.subplot(111)
ax0.plot(yield_surface_points[1, 1, 1, :, 1], yield_surface_points[1, 1, 1, :, 2], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\zeta=0.0$")
ax0.plot(yield_surface_points[2, 1, 1, :, 1], yield_surface_points[2, 1, 1, :, 2], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\zeta=0.2$")
ax0.plot(yield_surface_points[3, 1, 1, :, 1], yield_surface_points[3, 1, 1, :, 2], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\zeta=0.4$")
ax0.plot(yield_surface_points[4, 1, 1, :, 1], yield_surface_points[4, 1, 1, :, 2], color=colour_map(colour_vec[4]), linestyle=line_split[1], label=L"$\zeta=0.6$")
ax0.plot(yield_surface_points[5, 1, 1, :, 1], yield_surface_points[5, 1, 1, :, 2], color=colour_map(colour_vec[5]), linestyle=line_split[1], label=L"$\zeta=0.8$")
ax0.plot(yield_surface_points[6, 1, 1, :, 1], yield_surface_points[6, 1, 1, :, 2], color=colour_map(colour_vec[6]), linestyle=line_split[1], label=L"$\zeta=1.0$")
ax0.set_xlim(0.0, 510.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 375.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.legend(loc="upper left", fontsize=10, ncols=2, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# Tighten the layout
plt.tight_layout()

# Save the figure
plt.savefig(figure_filename)
