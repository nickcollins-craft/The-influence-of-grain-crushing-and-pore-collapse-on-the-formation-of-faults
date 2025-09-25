#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to display how the yield surface changes as we vary B and χ, when using the calibrated values of the system =#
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
figure_filename = joinpath(figure_dir, "calibrated_yield_surface_varying_B_and_chi.pdf")

# Specify where the data is loaded from
load_folder = joinpath(project_root, "data", "yield_surface", "calibrated_values")
B_posttag = "B_varying_yield_surface_points.jld2"
chi_posttag = "chi_varying_yield_surface_points.jld2"

# Load the points
yield_surface_B = load(joinpath(load_folder, B_posttag))
yield_surface_chi = load(joinpath(load_folder, chi_posttag))

# Extract the points
yield_surface_B_points = yield_surface_B["yield_surface_points"]
yield_surface_chi_points = yield_surface_chi["yield_surface_points"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.325*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec_B = LinRange(0, 1, 7)
colour_vec_χ = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# New model, χ = 0.5, vary B
ax0 = plt.subplot(121)
ax0.plot(yield_surface_B_points[1, 1, 1, :, 1], yield_surface_B_points[1, 1, 1, :, 2], color=colour_map(colour_vec_B[1]), linestyle=line_split[1], label=L"$B=0.0$")
ax0.plot(yield_surface_B_points[1, 1, 2, :, 1], yield_surface_B_points[1, 1, 2, :, 2], color=colour_map(colour_vec_B[2]), linestyle=line_split[1], label=L"$B=0.1$")
ax0.plot(yield_surface_B_points[1, 1, 3, :, 1], yield_surface_B_points[1, 1, 3, :, 2], color=colour_map(colour_vec_B[3]), linestyle=line_split[1], label=L"$B=0.2$")
ax0.plot(yield_surface_B_points[1, 1, 4, :, 1], yield_surface_B_points[1, 1, 4, :, 2], color=colour_map(colour_vec_B[4]), linestyle=line_split[1], label=L"$B=0.3$")
ax0.plot(yield_surface_B_points[1, 1, 5, :, 1], yield_surface_B_points[1, 1, 5, :, 2], color=colour_map(colour_vec_B[5]), linestyle=line_split[1], label=L"$B=0.4$")
ax0.plot(yield_surface_B_points[1, 1, 6, :, 1], yield_surface_B_points[1, 1, 6, :, 2], color=colour_map(colour_vec_B[6]), linestyle=line_split[1], label=L"$B=0.5$")
ax0.plot(yield_surface_B_points[1, 1, 7, :, 1], yield_surface_B_points[1, 1, 7, :, 2], color=colour_map(colour_vec_B[7]), linestyle=line_split[1], label=L"$B=0.6$")
# Add an arrow to show the direction of increasing B
ax0.annotate("", xy=(500, 350), xytext=(150, 75), arrowprops=Dict("arrowstyle"=>"->", "lw"=>1.5))
ax0.text(170, 45, L"Increasing $B$", fontsize=10)
ax0.set_xlim(0.0, 600.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 525.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)
ax0.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# New model, B = 0, vary χ
ax1 = plt.subplot(122)
ax1.plot(yield_surface_chi_points[1, 1, 1, :, 1], yield_surface_chi_points[1, 1, 1, :, 2], color=colour_map(colour_vec_χ[1]), linestyle=line_split[1], label=L"$\chi=0.0$")
ax1.plot(yield_surface_chi_points[1, 2, 1, :, 1], yield_surface_chi_points[1, 2, 1, :, 2], color=colour_map(colour_vec_χ[2]), linestyle=line_split[1], label=L"$\chi=0.25$")
ax1.plot(yield_surface_chi_points[1, 3, 1, :, 1], yield_surface_chi_points[1, 3, 1, :, 2], color=colour_map(colour_vec_χ[3]), linestyle=line_split[1], label=L"$\chi=0.5$")
ax1.plot(yield_surface_chi_points[1, 4, 1, :, 1], yield_surface_chi_points[1, 4, 1, :, 2], color=colour_map(colour_vec_χ[4]), linestyle=line_split[1], label=L"$\chi=0.75$")
ax1.plot(yield_surface_chi_points[1, 5, 1, :, 1], yield_surface_chi_points[1, 5, 1, :, 2], color=colour_map(colour_vec_χ[5]), linestyle=line_split[1], label=L"$\chi=1.0$")
# Add an arrow to show the direction of increasing χ
ax1.annotate("", xy=(380, 300), xytext=(150, 75), arrowprops=Dict("arrowstyle"=>"->", "lw"=>1.5))
ax1.text(170, 45, L"Increasing $\chi$", fontsize=10)
ax1.set_xlim(0.0, 440.0)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0.0, 420.0)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)
ax1.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# Tighten the layout
plt.tight_layout()

# Save the figure
plt.savefig(figure_filename)
