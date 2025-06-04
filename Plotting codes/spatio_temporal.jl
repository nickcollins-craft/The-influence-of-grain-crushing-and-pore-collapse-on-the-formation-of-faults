#= This is a code to compare the mechanical and localisation behaviours of the new model using the calibrated values =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
#figure_folder = "/home/ncollins/Desktop/"#"../Images/sensitivity_analysis/"
#figure_filename = figure_folder * "spatio_temporal_constant_confining_stress.pdf"

# Specify where the data is loaded from
load_folder = "/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"
#load_folder = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/calibrated_200_elements_with_elasticity/"
shared_posttag = "processed_file.jld2"

# Load the results of the new model
fem_result = load(load_folder * shared_posttag)

# Get the data that we want to plot
B = fem_result["B"]
B_bar = fem_result["B_bar"]
λ = fem_result["λ"]
γ_t = fem_result["γ_t"]
γ_p = fem_result["γ_p"]
γ_p_bar = fem_result["γ_p_bar"]
φ = fem_result["φ"]
φ_p_bar = fem_result["φ_p_bar"]
time_vec = fem_result["time_vec"]

# Cast γ_t and γ_p to positive values
γ_t = abs.(γ_t)
γ_p = abs.(γ_p)

# Process the data where required
B_dot = zeros(size(B))
γ_p_dot = zeros(size(γ_p))
φ_p_dot = zeros(size(φ_p_bar))
for t in 1:size(B, 2)
    for i in 1:size(B, 1)
        B_dot[i, t] = λ[i, t]*B_bar[i, t]
        γ_p_dot[:, i, t] = λ[i, t]*γ_p_bar[:, i, t]
        φ_p_dot[i, t] = λ[i, t]*φ_p_bar[i, t]
    end
end

# Cast γ_p_dot to positive values
γ_p_dot = abs.(γ_p_dot)

# Make the point grid
x = collect(range(-50/2, 50/2, size(B, 1)))
xx = zeros(size(B))
yy = zeros(size(B))
for i in 1:size(B, 2)
    xx[:, i] = x
    yy[:, i] .= time_vec[i]
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=4, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(421)
p0 = ax0.pcolormesh(xx, yy, B, vmin=0.0, vmax=maximum(B), cmap=colour_map, shading="auto")
ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylim(0, maximum(time_vec))
ax0.set_ylabel(L"$t$ (s)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="white")
ax0.set_title(L"$B$", fontsize=10)
fig.colorbar(p0, ax=ax0, label=L"$B$")

# Plot B_dot
ax1 = plt.subplot(422)
p1 = ax1.pcolormesh(xx, yy, B_dot, vmin=0.0, vmax=0.5, cmap=colour_map, shading="auto")
ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylim(0, maximum(time_vec))
ax1.set_ylabel(L"$t$ (s)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="white")
ax1.set_title(L"$\dot{B}$", fontsize=10)
fig.colorbar(p1, ax=ax1, label=L"$\dot{B}$ (s)$^{-1}$")

# Plot γ_t
ax2 = plt.subplot(423)
p2 = ax2.pcolormesh(xx, yy, γ_t[4, :, :], vmin=0.0, vmax=maximum(γ_t[4, :, :]), cmap=colour_map, shading="auto")
ax2.set_xlim(-25, 25)
ax2.set_xlabel(L"$x$ (mm)")
ax2.set_ylim(0, maximum(time_vec))
ax2.set_ylabel(L"$t$ (s)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="white")
ax2.set_title(L"$\gamma_{21}$", fontsize=10)
fig.colorbar(p2, ax=ax2, label=L"$\gamma$")

# Plot λ
ax3 = plt.subplot(424)
p3 = ax3.pcolormesh(xx, yy, λ, vmin=0.0, vmax=maximum(λ), cmap=colour_map, shading="auto")
ax3.set_xlim(-25, 25)
ax3.set_xlabel(L"$x$ (mm)")
ax3.set_ylim(0, maximum(time_vec))
ax3.set_ylabel(L"$t$ (s)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax3.transAxes, fontsize=10, color="white")
ax3.set_title(L"$\lambda$", fontsize=10)
fig.colorbar(p3, ax=ax3, label=L"$\lambda$ (s)$^{-1}$")

# Plot γ_p
ax4 = plt.subplot(425)
p4 = ax4.pcolormesh(xx, yy, γ_p[4, :, :], vmin=0.0, vmax=maximum(γ_p[4, :, :]), cmap=colour_map, shading="auto")
ax4.set_xlim(-25, 25)
ax4.set_xlabel(L"$x$ (mm)")
ax4.set_ylim(0, maximum(time_vec))
ax4.set_ylabel(L"$t$ (s)")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax4.transAxes, fontsize=10, color="white")
ax4.set_title(L"$\gamma^{p}_{21}$", fontsize=10)
fig.colorbar(p4, ax=ax4, label=L"$\gamma^{p}_{21}$")

# Plot γ_p_dot
ax5 = plt.subplot(426)
p5 = ax5.pcolormesh(xx, yy, γ_p_dot[4, :, :], vmin=0.0, vmax=maximum(γ_p_dot[4, :, :]), cmap=colour_map, shading="auto")
ax5.set_xlim(-25, 25)
ax5.set_xlabel(L"$x$ (mm)")
ax5.set_ylim(0, maximum(time_vec))
ax5.set_ylabel(L"$t$ (s)")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax5.transAxes, fontsize=10, color="white")
ax5.set_title(L"$\dot{\gamma}^{p}_{21}$", fontsize=10)
fig.colorbar(p5, ax=ax5, label=L"$\dot{\gamma}^{p}_{21}$ (s)$^{-1}$")

# Plot φ
ax6 = plt.subplot(427)
p6 = ax6.pcolormesh(xx, yy, φ, vmin=minimum(φ), vmax=maximum(φ), cmap=colour_map, shading="auto")
ax6.set_xlim(-25, 25)
ax6.set_xlabel(L"$x$ (mm)")
ax6.set_ylim(0, maximum(time_vec))
ax6.set_ylabel(L"$t$ (s)")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10, color="white")
ax6.set_title(L"$\phi$", fontsize=10)
fig.colorbar(p6, ax=ax6, label=L"$\phi$")

# Plot φ_p_dot
ax7 = plt.subplot(428)
p7 = ax7.pcolormesh(xx, yy, φ_p_dot, vmin=minimum(φ_p_dot), vmax=maximum(φ_p_dot), cmap=colour_map, shading="auto")
ax7.set_xlim(-25, 25)
ax7.set_xlabel(L"$x$ (mm)")
ax7.set_ylim(0, maximum(time_vec))
ax7.set_ylabel(L"$t$ (s)")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10, color="white")
ax7.set_title(L"$\dot{\phi}^{p}$", fontsize=10)
fig.colorbar(p7, ax=ax7, label=L"$\dot{\phi}^{p}$ (s)$^{-1}$")


# Tighten the layout
plt.tight_layout()
plt.show()

# Save it
#plt.savefig(figure_filename, dpi=300, bbox_inches="tight", pad_inches=0.1)