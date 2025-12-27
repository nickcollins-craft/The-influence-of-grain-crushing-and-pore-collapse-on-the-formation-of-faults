#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot some of the shear bands generated using the finite element method simulations as spatio-temporal plots =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "results")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "spatio_temporal_summary.png")

# Specify where the data is loaded from for each simulation
load_folders = [
    joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_0_0_p_200"),
    joinpath(project_root, "data", "FEM", "constant_confining_stress", "constant_confining_stress_zeta_0_5_chi_0_5_p_200"),
    joinpath(project_root, "data", "FEM", "constant_volume", "constant_volume_zeta_0_5_chi_0_5_p_100")
]
shared_posttag = "processed_file.jld2"


# Load the results from all simulations
fem_results = []
for folder in load_folders
    push!(fem_results, load(joinpath(folder, shared_posttag)))
end

# Process data for each simulation
processed_data = []
for (i, fem_result) in enumerate(fem_results)
    # Get the data that we want to plot
    B = fem_result["B"]
    γ_t = fem_result["γ_t"]
    φ = fem_result["φ"]
    time_vec = fem_result["time_vec"]
    
    # Cast γ_t to positive values
    γ_t = abs.(γ_t)
    
    # Get the time rate of change of γ_t
    γ_t_dot = zeros(size(γ_t))
    for t in 2:size(γ_t, 3)
        γ_t_dot[:, :, t] = (γ_t[:, :, t] - γ_t[:, :, t - 1])./(time_vec[t] - time_vec[t - 1])
    end
    
    # Special handling for zeta_1.0 simulation (third folder)
    if i == 3
        # Double the last entry to avoid the spurious values
        γ_t_dot[:, :, end] .= γ_t_dot[:, :, end - 1]
    end
    
    # Make the point grid
    x = collect(range(-50/2, 50/2, size(B, 1)))
    xx = zeros(size(B))
    yy = zeros(size(B))
    for i in 1:size(B, 2)
        xx[:, i] .= time_vec[i]
        yy[:, i] = x
    end
    
    push!(processed_data, (B=B, φ=φ, γ_t_dot=γ_t_dot, xx=xx, yy=yy, time_vec=time_vec))
end

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=3, ncols=3, figsize=(width_in_inches, 0.8*width_in_inches))
colour_map = get_cmap("plasma")

# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Column titles
col_titles = [L"$B$", L"$\phi$", L"$\dot{\gamma}_{21}$"]

# First row - constant volume χ = 1.0, p = 200
data1 = processed_data[1]

# Plot B
ax0 = plt.subplot(331)
p0 = ax0.pcolormesh(0.2*data1.xx, data1.yy, data1.B, vmin=0.0, vmax=maximum(data1.B), cmap=colour_map, shading="auto")
ax0.set_xlim(0, 0.2*maximum(data1.time_vec))
ax0.set_ylim(-25, 25)
ax0.minorticks_on()
ax0.set_title(col_titles[1], fontsize=10)
ax0.set_ylabel(L"$x$ (mm)")
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="white")
fig.colorbar(p0, ax=ax0)

# Plot φ
ax1 = plt.subplot(332)
p1 = ax1.pcolormesh(0.2*data1.xx, data1.yy, data1.φ, vmin=minimum(data1.φ), vmax=maximum(data1.φ), cmap=colour_map, shading="auto")
ax1.set_xlim(0, 0.2*maximum(data1.time_vec))
ax1.set_ylim(-25, 25)
ax1.minorticks_on()
ax1.set_title(col_titles[2], fontsize=10)
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="white")
fig.colorbar(p1, ax=ax1)

# Plot γ_t_dot
ax2 = plt.subplot(333)
p2 = ax2.pcolormesh(0.2*data1.xx, data1.yy, data1.γ_t_dot[4, :, :], vmin=0.0, vmax=maximum(data1.γ_t_dot[4, :, :]), cmap=colour_map, shading="auto")
ax2.set_xlim(0, 0.2*maximum(data1.time_vec))
ax2.set_ylim(-25, 25)
ax2.minorticks_on()
ax2.set_title(col_titles[3], fontsize=10)
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="white")
fig.colorbar(p2, ax=ax2)

# Second row - constant confining stress χ = 0.0, p = 200
data2 = processed_data[2]

# Plot B
ax3 = plt.subplot(334)
p3 = ax3.pcolormesh(0.2*data2.xx, data2.yy, data2.B, vmin=0.0, vmax=maximum(data2.B), cmap=colour_map, shading="auto")
ax3.set_xlim(0, 0.2*maximum(data2.time_vec))
ax3.set_ylim(-25, 25)
ax3.minorticks_on()
ax3.set_ylabel(L"$x$ (mm)")
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10, color="white")
fig.colorbar(p3, ax=ax3)

# Plot φ
ax4 = plt.subplot(335)
p4 = ax4.pcolormesh(0.2*data2.xx, data2.yy, data2.φ, vmin=minimum(data2.φ), vmax=maximum(data2.φ), cmap=colour_map, shading="auto")
ax4.set_xlim(0, 0.2*maximum(data2.time_vec))
ax4.set_ylim(-25, 25)
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10, color="white")
fig.colorbar(p4, ax=ax4)

# Plot γ_t_dot
ax5 = plt.subplot(336)
p5 = ax5.pcolormesh(0.2*data2.xx, data2.yy, data2.γ_t_dot[4, :, :], vmin=0.0, vmax=maximum(data2.γ_t_dot[4, :, :]), cmap=colour_map, shading="auto")
ax5.set_xlim(0, 0.2*maximum(data2.time_vec))
ax5.set_ylim(-25, 25)
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10, color="white")
fig.colorbar(p5, ax=ax5)

# Third row - constant volume χ = 0.5, p = 100
data3 = processed_data[3]

# Plot B
ax6 = plt.subplot(337)
p6 = ax6.pcolormesh(0.2*data3.xx, data3.yy, data3.B, vmin=0.0, vmax=maximum(data3.B), cmap=colour_map, shading="auto")
ax6.set_xlim(0, 0.2*maximum(data3.time_vec))
ax6.set_ylim(-25, 25)
ax6.minorticks_on()
ax6.set_xlabel(L"$\Delta\gamma_{21}$")
ax6.set_ylabel(L"$x$ (mm)")
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10, color="white")
fig.colorbar(p6, ax=ax6)

# Plot φ
ax7 = plt.subplot(338)
p7 = ax7.pcolormesh(0.2*data3.xx, data3.yy, data3.φ, vmin=minimum(data3.φ), vmax=maximum(data3.φ), cmap=colour_map, shading="auto")
ax7.set_xlim(0, 0.2*maximum(data3.time_vec))
ax7.set_ylim(-25, 25)
ax7.minorticks_on()
ax7.set_xlabel(L"$\Delta\gamma_{21}$")
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10, color="white")
fig.colorbar(p7, ax=ax7)

# Plot γ_t_dot
ax8 = plt.subplot(339)
p8 = ax8.pcolormesh(0.2*data3.xx, data3.yy, data3.γ_t_dot[4, :, :], vmin=0.0, vmax=maximum(data3.γ_t_dot[4, :, :]), cmap=colour_map, shading="auto")
ax8.set_xlim(0, 0.2*maximum(data3.time_vec))
ax8.set_ylim(-25, 25)
ax8.minorticks_on()
ax8.set_xlabel(L"$\Delta\gamma_{21}$")
ax8.text(text_x_pos, text_y_pos, L"$(i)$", transform=ax8.transAxes, fontsize=10, color="white")
fig.colorbar(p8, ax=ax8)

# Tighten the layout
plt.tight_layout()

# Save the figure
plt.savefig(figure_filename, dpi=300, bbox_inches="tight")
