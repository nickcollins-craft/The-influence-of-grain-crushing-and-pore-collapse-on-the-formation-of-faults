#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot the calibrated yield surfaces of the new and original Cosserat Breakage Mechanics models =#
using FileIO
using PyPlot
using LaTeXStrings
using JLD2
using CSV
using DataFrames


# Determine what we want to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "results")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "calibrated_yield_surface.pdf")
# Get the yield surface data
load_data_file = joinpath(project_root, "data", "yield_surface", "calibration_yield_surface", "yield_surface_points.jld2")
yield_surface_points = load(load_data_file)
p_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 1]
q_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 2]
# Get the yield surface data for the original calibration
load_data_file_original = joinpath(project_root, "data", "yield_surface", "original_calibration_yield_surface", "yield_surface_points.jld2")
yield_surface_points_original = load(load_data_file_original)
p_vals_original = yield_surface_points_original["yield_surface_points"][1, :, 1]
q_vals_original = yield_surface_points_original["yield_surface_points"][1, :, 2]

# Specify the experimental data from Baud et al. (2006), excepting the last point
p_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394]
q_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_Klein = (σ_1_vec + 2*σ_3_vec)/3
q_Klein = σ_1_vec - σ_3_vec

# Load the data from Klein et al. (2001) and process it
data = CSV.read(joinpath(project_root, "data", "experimental", "Klein_et_al_Fig_5_C_dash_and_C_star_and_P_star.csv"), DataFrame)
p_data = collect(data[:, 1])
q_data = collect(data[:, 2])


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")


# Plot the data points and the yield surface
ax0 = plt.subplot(111)
ax0.scatter(p_Baud, q_Baud, marker="o", color=colour_map(colour_vec[1]), label=L"\textrm{Baud et al. (2006)}")
ax0.scatter(p_Klein, q_Klein, marker="X", color=colour_map(colour_vec[1]), label=L"\textrm{Klein \& Reuschlé (2003)}")
ax0.scatter(p_data, q_data, marker="s", color=colour_map(colour_vec[1]), label=L"\textrm{Klein et al. (2001)}")
ax0.plot(p_vals, q_vals, color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"\textrm{New model yield surface}")
ax0.plot(p_vals_original, q_vals_original, color=colour_map(colour_vec[4]), linestyle=line_split[2], label=L"\textrm{Original model yield surface}")
ax0.set_xlim(0, 410)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0, 310)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.78)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save the figure
plt.savefig(figure_filename)