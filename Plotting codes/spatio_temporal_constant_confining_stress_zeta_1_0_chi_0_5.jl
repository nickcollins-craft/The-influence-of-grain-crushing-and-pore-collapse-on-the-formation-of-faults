#= This is a code to generate a spatiotemporal plot of the simulation done with ζ=1 under constant confining stress =#

using FileIO
using PyPlot
using LaTeXStrings


# Specify where the data is loaded from
load_folder = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_1_0_chi_0_5_p_200/"
shared_posttag = "processed_file.jld2"

# Give the name of the file to save the figure as
figure_folder = "../Images/FEM/"
figure_filename = figure_folder * "spatio_temporal_constant_confining_stress_zeta_1_0_chi_0_5.png"

# Load the results of the new model
fem_result = load(load_folder * shared_posttag)

# Get the data that we want to plot
B = fem_result["B"]
γ_t = fem_result["γ_t"]
φ = fem_result["φ"]
χ = fem_result["χ"]
time_vec = fem_result["time_vec"]

# Cast γ_t to positive values
γ_t = abs.(γ_t)
# Get the time rate of change of γ_t
γ_t_dot = zeros(size(γ_t))
for t in 2:size(γ_t, 3)# - 1 # Add this because the last time step is tiny and produces a spurously large value
    γ_t_dot[:, :, t] = (γ_t[:, :, t] - γ_t[:, :, t - 1])./(time_vec[t] - time_vec[t - 1])
end
# Double the last entry to avoid the spurious values
#γ_t_dot[:, :, end] .= γ_t_dot[:, :, end - 1]

# Make the point grid
x = collect(range(-50/2, 50/2, size(B, 1)))
xx = zeros(size(B))
yy = zeros(size(B))
for i in 1:size(B, 2)
    xx[:, i] .= time_vec[i]
    yy[:, i] = x
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("plasma")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(221)
p0 = ax0.pcolormesh(xx, yy, B, vmin=0.0, vmax=maximum(B), cmap=colour_map, shading="auto")
ax0.set_xlim(0, maximum(time_vec))
ax0.set_xlabel(L"$t$ (s)")
ax0.set_ylim(-25, 25)
ax0.set_ylabel(L"$x$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="white")
ax0.set_title(L"$B$", fontsize=10)
fig.colorbar(p0, ax=ax0, label=L"$B$")

# Plot γ_t_dot
ax1 = plt.subplot(222)
p1 = ax1.pcolormesh(xx, yy, γ_t_dot[4, :, :], vmin=0.0, vmax=maximum(γ_t_dot[4, :, :]), cmap=colour_map, shading="auto")
ax1.set_xlim(0, maximum(time_vec))
ax1.set_xlabel(L"$t$ (s)")
ax1.set_ylim(-25, 25)
ax1.set_ylabel(L"$x$ (mm)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="white")
ax1.set_title(L"$\dot{\gamma}_{21}$", fontsize=10)
fig.colorbar(p1, ax=ax1, label=L"$\dot{\gamma}_{21}$")

# Plot φ
ax2 = plt.subplot(223)
p2 = ax2.pcolormesh(xx, yy, φ, vmin=minimum(φ), vmax=maximum(φ), cmap=colour_map, shading="auto")
ax2.set_xlim(0, maximum(time_vec))
ax2.set_xlabel(L"$t$ (s)")
ax2.set_ylim(-25, 25)
ax2.set_ylabel(L"$x$ (mm)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="white")
ax2.set_title(L"$\phi$", fontsize=10)
fig.colorbar(p2, ax=ax2, label=L"$\phi$")

# Plot χ
ax3 = plt.subplot(224)
p3 = ax3.pcolormesh(xx, yy, χ, vmin=minimum(χ), vmax=maximum(χ), cmap=colour_map, shading="auto")
ax3.set_xlim(0, maximum(time_vec))
ax3.set_xlabel(L"$t$ (s)")
ax3.set_ylim(-25, 25)
ax3.set_ylabel(L"$x$ (mm)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10, color="black")
ax3.set_title(L"$\chi$", fontsize=10)
fig.colorbar(p3, ax=ax3, label=L"$\chi$")

# Tighten the layout
plt.tight_layout()
plt.show()

# Save it
plt.savefig(figure_filename, dpi=300, bbox_inches="tight")