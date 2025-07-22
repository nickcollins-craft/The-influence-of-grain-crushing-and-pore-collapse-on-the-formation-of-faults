#= This is a code to generate spatiotemporal plots of the permeability ratio for all systems =#

using FileIO
using PyPlot
using LaTeXStrings


# Specify where the data is loaded from
load_folder_constant_volume = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_"
load_folder_constant_confining_stress = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_"
shared_posttag = "_p_200/processed_file.jld2"

# Give the name of the file to save the figure as
figure_folder = "../Images/discussion/"
figure_filename = figure_folder * "spatio_temporal_permeability.png"

# Constant volume zeta 0.5 chi 0.5
volume_chi_0_5 = load(load_folder_constant_volume * "0_5_chi_0_5" * shared_posttag)
volume_permeability_chi_0_5 = volume_chi_0_5["permeability"]
volume_time_vec_chi_0_5 = volume_chi_0_5["time_vec"]
x_volume_chi_0_5 = collect(range(-50/2, 50/2, size(volume_permeability_chi_0_5, 1)))
xx_volume_chi_0_5 = zeros(size(volume_permeability_chi_0_5))
yy_volume_chi_0_5 = zeros(size(volume_permeability_chi_0_5))
for i in 1:size(volume_permeability_chi_0_5, 2)
    xx_volume_chi_0_5[:, i] .= volume_time_vec_chi_0_5[i]
    yy_volume_chi_0_5[:, i] = x_volume_chi_0_5
end
# Constant confining stress zeta 0.5 chi 0.5
stress_chi_0_5 = load(load_folder_constant_confining_stress * "0_5_chi_0_5" * shared_posttag)
stress_permeability_chi_0_5 = stress_chi_0_5["permeability"]
stress_time_vec_chi_0_5 = stress_chi_0_5["time_vec"]
x_stress_chi_0_5 = collect(range(-50/2, 50/2, size(stress_permeability_chi_0_5, 1)))
xx_stress_chi_0_5 = zeros(size(stress_permeability_chi_0_5))
yy_stress_chi_0_5 = zeros(size(stress_permeability_chi_0_5))
for i in 1:size(stress_permeability_chi_0_5, 2)
    xx_stress_chi_0_5[:, i] .= stress_time_vec_chi_0_5[i]
    yy_stress_chi_0_5[:, i] = x_stress_chi_0_5
end

# Constant volume zeta 0.5 chi 0.0
volume_chi_0_0 = load(load_folder_constant_volume * "0_5_chi_0_0" * shared_posttag)
volume_permeability_chi_0_0 = volume_chi_0_0["permeability"]
volume_time_vec_chi_0_0 = volume_chi_0_0["time_vec"]
x_volume_chi_0_0 = collect(range(-50/2, 50/2, size(volume_permeability_chi_0_0, 1)))
xx_volume_chi_0_0 = zeros(size(volume_permeability_chi_0_0))
yy_volume_chi_0_0 = zeros(size(volume_permeability_chi_0_0))
for i in 1:size(volume_permeability_chi_0_0, 2)
    xx_volume_chi_0_0[:, i] .= volume_time_vec_chi_0_0[i]
    yy_volume_chi_0_0[:, i] = x_volume_chi_0_0
end
# Constant confining stress zeta 0.5 chi 0.0
stress_chi_0_0 = load(load_folder_constant_confining_stress * "0_5_chi_0_0" * shared_posttag)
stress_permeability_chi_0_0 = stress_chi_0_0["permeability"]
stress_time_vec_chi_0_0 = stress_chi_0_0["time_vec"]
x_stress_chi_0_0 = collect(range(-50/2, 50/2, size(stress_permeability_chi_0_0, 1)))
xx_stress_chi_0_0 = zeros(size(stress_permeability_chi_0_0))
yy_stress_chi_0_0 = zeros(size(stress_permeability_chi_0_0))
for i in 1:size(stress_permeability_chi_0_0, 2)
    xx_stress_chi_0_0[:, i] .= stress_time_vec_chi_0_0[i]
    yy_stress_chi_0_0[:, i] = x_stress_chi_0_0
end

# Constant volume zeta 0.5 chi 1.0
volume_chi_1_0 = load(load_folder_constant_volume * "0_5_chi_1_0" * shared_posttag)
volume_permeability_chi_1_0 = volume_chi_1_0["permeability"]
volume_time_vec_chi_1_0 = volume_chi_1_0["time_vec"]
x_volume_chi_1_0 = collect(range(-50/2, 50/2, size(volume_permeability_chi_1_0, 1)))
xx_volume_chi_1_0 = zeros(size(volume_permeability_chi_1_0))
yy_volume_chi_1_0 = zeros(size(volume_permeability_chi_1_0))
for i in 1:size(volume_permeability_chi_1_0, 2)
    xx_volume_chi_1_0[:, i] .= volume_time_vec_chi_1_0[i]
    yy_volume_chi_1_0[:, i] = x_volume_chi_1_0
end
# Constant confining stress zeta 0.5 chi 1.0
stress_chi_1_0 = load(load_folder_constant_confining_stress * "0_5_chi_1_0" * shared_posttag)
stress_permeability_chi_1_0 = stress_chi_1_0["permeability"]
stress_time_vec_chi_1_0 = stress_chi_1_0["time_vec"]
x_stress_chi_1_0 = collect(range(-50/2, 50/2, size(stress_permeability_chi_1_0, 1)))
xx_stress_chi_1_0 = zeros(size(stress_permeability_chi_1_0))
yy_stress_chi_1_0 = zeros(size(stress_permeability_chi_1_0))
for i in 1:size(stress_permeability_chi_1_0, 2)
    xx_stress_chi_1_0[:, i] .= stress_time_vec_chi_1_0[i]
    yy_stress_chi_1_0[:, i] = x_stress_chi_1_0
end

# Constant volume zeta 0.0 chi 0.5
volume_zeta_0_0 = load(load_folder_constant_volume * "0_0_chi_0_5" * shared_posttag)
volume_permeability_zeta_0_0 = volume_zeta_0_0["permeability"]
volume_time_vec_zeta_0_0 = volume_zeta_0_0["time_vec"]
x_volume_zeta_0_0 = collect(range(-50/2, 50/2, size(volume_permeability_zeta_0_0, 1)))
xx_volume_zeta_0_0 = zeros(size(volume_permeability_zeta_0_0))
yy_volume_zeta_0_0 = zeros(size(volume_permeability_zeta_0_0))
for i in 1:size(volume_permeability_zeta_0_0, 2)
    xx_volume_zeta_0_0[:, i] .= volume_time_vec_zeta_0_0[i]
    yy_volume_zeta_0_0[:, i] = x_volume_zeta_0_0
end
# Constant confining stress zeta 0.0 chi 0.5
stress_zeta_0_0 = load(load_folder_constant_confining_stress * "0_0_chi_0_5" * shared_posttag)
stress_permeability_zeta_0_0 = stress_zeta_0_0["permeability"]
stress_time_vec_zeta_0_0 = stress_zeta_0_0["time_vec"]
x_stress_zeta_0_0 = collect(range(-50/2, 50/2, size(stress_permeability_zeta_0_0, 1)))
xx_stress_zeta_0_0 = zeros(size(stress_permeability_zeta_0_0))
yy_stress_zeta_0_0 = zeros(size(stress_permeability_zeta_0_0))
for i in 1:size(stress_permeability_zeta_0_0, 2)
    xx_stress_zeta_0_0[:, i] .= stress_time_vec_zeta_0_0[i]
    yy_stress_zeta_0_0[:, i] = x_stress_zeta_0_0
end

# Constant volume zeta 1.0 chi 0.5
volume_zeta_1_0 = load(load_folder_constant_volume * "1_0_chi_0_5" * shared_posttag)
volume_permeability_zeta_1_0 = volume_zeta_1_0["permeability"]
volume_time_vec_zeta_1_0 = volume_zeta_1_0["time_vec"]
x_volume_zeta_1_0 = collect(range(-50/2, 50/2, size(volume_permeability_zeta_1_0, 1)))
xx_volume_zeta_1_0 = zeros(size(volume_permeability_zeta_1_0))
yy_volume_zeta_1_0 = zeros(size(volume_permeability_zeta_1_0))
for i in 1:size(volume_permeability_zeta_1_0, 2)
    xx_volume_zeta_1_0[:, i] .= volume_time_vec_zeta_1_0[i]
    yy_volume_zeta_1_0[:, i] = x_volume_zeta_1_0
end
# Constant confining stress zeta 1.0 chi 0.5
stress_zeta_1_0 = load(load_folder_constant_confining_stress * "1_0_chi_0_5" * shared_posttag)
stress_permeability_zeta_1_0 = stress_zeta_1_0["permeability"]
stress_time_vec_zeta_1_0 = stress_zeta_1_0["time_vec"]
x_stress_zeta_1_0 = collect(range(-50/2, 50/2, size(stress_permeability_zeta_1_0, 1)))
xx_stress_zeta_1_0 = zeros(size(stress_permeability_zeta_1_0))
yy_stress_zeta_1_0 = zeros(size(stress_permeability_zeta_1_0))
for i in 1:size(stress_permeability_zeta_1_0, 2)
    xx_stress_zeta_1_0[:, i] .= stress_time_vec_zeta_1_0[i]
    yy_stress_zeta_1_0[:, i] = x_stress_zeta_1_0
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=5, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("plasma")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.885

# Constant volume zeta 0.5 chi 0.5
ax0 = plt.subplot(521)
p0 = ax0.pcolormesh(xx_volume_chi_0_5, yy_volume_chi_0_5, volume_permeability_chi_0_5, vmin=minimum(volume_permeability_chi_0_5), vmax=maximum(volume_permeability_chi_0_5), norm=:log, cmap=colour_map, shading="auto")
ax0.set_xlim(0, maximum(volume_time_vec_chi_0_5))
ax0.set_xlabel(L"$t$ (s)")
ax0.set_ylim(-25, 25)
ax0.set_ylabel(L"$x$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.set_title(L"$\zeta=0.5,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p0, ax=ax0, label=L"$\mathcal{R}$")

# Constant confining stress zeta 0.5 chi 0.5
ax1 = plt.subplot(522)
p1 = ax1.pcolormesh(xx_stress_chi_0_5, yy_stress_chi_0_5, stress_permeability_chi_0_5, vmin=minimum(stress_permeability_chi_0_5), vmax=maximum(stress_permeability_chi_0_5), norm=:log, cmap=colour_map, shading="auto")
ax1.set_xlim(0, maximum(stress_time_vec_chi_0_5))
ax1.set_xlabel(L"$t$ (s)")
ax1.set_ylim(-25, 25)
ax1.set_ylabel(L"$x$ (mm)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.set_title(L"$\zeta=0.5,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p1, ax=ax1, label=L"$\mathcal{R}$")

# Constant volume zeta 0.5 chi 0.0
ax2 = plt.subplot(523)
p2 = ax2.pcolormesh(xx_volume_chi_0_0, yy_volume_chi_0_0, volume_permeability_chi_0_0, vmin=minimum(volume_permeability_chi_0_0), vmax=maximum(volume_permeability_chi_0_0), norm=:log, cmap=colour_map, shading="auto")
ax2.set_xlim(0, maximum(volume_time_vec_chi_0_0))
ax2.set_xlabel(L"$t$ (s)")
ax2.set_ylim(-25, 25)
ax2.set_ylabel(L"$x$ (mm)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10, color="black")
ax2.set_title(L"$\zeta=0.5,\,\chi_{0}=0.0$", fontsize=10)
fig.colorbar(p2, ax=ax2, label=L"$\mathcal{R}$")

# Constant confining stress zeta 0.5 chi 0.0
ax3 = plt.subplot(524)
p3 = ax3.pcolormesh(xx_stress_chi_0_0, yy_stress_chi_0_0, stress_permeability_chi_0_0, vmin=minimum(stress_permeability_chi_0_0), vmax=maximum(stress_permeability_chi_0_0), norm=:log, cmap=colour_map, shading="auto")
ax3.set_xlim(0, maximum(stress_time_vec_chi_0_0))
ax3.set_xlabel(L"$t$ (s)")
ax3.set_ylim(-25, 25)
ax3.set_ylabel(L"$x$ (mm)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10, color="black")
ax3.set_title(L"$\zeta=0.5,\,\chi_{0}=0.0$", fontsize=10)
fig.colorbar(p3, ax=ax3, label=L"$\mathcal{R}$")

# Constant volume zeta 0.5 chi 1.0
ax4 = plt.subplot(525)
p4 = ax4.pcolormesh(xx_volume_chi_1_0, yy_volume_chi_1_0, volume_permeability_chi_1_0, vmin=minimum(volume_permeability_chi_1_0), vmax=maximum(volume_permeability_chi_1_0), norm=:log, cmap=colour_map, shading="auto")
ax4.set_xlim(0, maximum(volume_time_vec_chi_1_0))
ax4.set_xlabel(L"$t$ (s)")
ax4.set_ylim(-25, 25)
ax4.set_ylabel(L"$x$ (mm)")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10, color="black")
ax4.set_title(L"$\zeta=0.5,\,\chi_{0}=1.0$", fontsize=10)
fig.colorbar(p4, ax=ax4, label=L"$\mathcal{R}$")

# Constant confining stress zeta 0.5 chi 1.0
ax5 = plt.subplot(526)
p5 = ax5.pcolormesh(xx_stress_chi_1_0, yy_stress_chi_1_0, stress_permeability_chi_1_0, vmin=minimum(stress_permeability_chi_1_0), vmax=maximum(stress_permeability_chi_1_0), norm=:log, cmap=colour_map, shading="auto")
ax5.set_xlim(0, maximum(stress_time_vec_chi_1_0))
ax5.set_xlabel(L"$t$ (s)")
ax5.set_ylim(-25, 25)
ax5.set_ylabel(L"$x$ (mm)")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10, color="black")
ax5.set_title(L"$\zeta=0.5,\,\chi_{0}=1.0$", fontsize=10)
fig.colorbar(p5, ax=ax5, label=L"$\mathcal{R}$")

# Constant volume zeta 0.0 chi 0.5
ax6 = plt.subplot(527)
p6 = ax6.pcolormesh(xx_volume_zeta_0_0, yy_volume_zeta_0_0, volume_permeability_zeta_0_0, vmin=minimum(volume_permeability_zeta_0_0), vmax=maximum(volume_permeability_zeta_0_0), norm=:log, cmap=colour_map, shading="auto")
ax6.set_xlim(0, maximum(volume_time_vec_zeta_0_0))
ax6.set_xlabel(L"$t$ (s)")
ax6.set_ylim(-25, 25)
ax6.set_ylabel(L"$x$ (mm)")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10, color="black")
ax6.set_title(L"$\zeta=0.0,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p6, ax=ax6, label=L"$\mathcal{R}$")

# Constant confining stress zeta 0.0 chi 0.5
ax7 = plt.subplot(528)
p7 = ax7.pcolormesh(xx_stress_zeta_0_0, yy_stress_zeta_0_0, stress_permeability_zeta_0_0, vmin=minimum(stress_permeability_zeta_0_0), vmax=maximum(stress_permeability_zeta_0_0), norm=:log, cmap=colour_map, shading="auto")
ax7.set_xlim(0, maximum(stress_time_vec_zeta_0_0))
ax7.set_xlabel(L"$t$ (s)")
ax7.set_ylim(-25, 25)
ax7.set_ylabel(L"$x$ (mm)")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10, color="black")
ax7.set_title(L"$\zeta=0.0,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p7, ax=ax7, label=L"$\mathcal{R}$")

# Constant volume zeta 1.0 chi 0.5
ax8 = plt.subplot(529)
p8 = ax8.pcolormesh(xx_volume_zeta_1_0, yy_volume_zeta_1_0, volume_permeability_zeta_1_0, vmin=minimum(volume_permeability_zeta_1_0), vmax=maximum(volume_permeability_zeta_1_0), norm=:log, cmap=colour_map, shading="auto")
ax8.set_xlim(0, maximum(volume_time_vec_zeta_1_0))
ax8.set_xlabel(L"$t$ (s)")
ax8.set_ylim(-25, 25)
ax8.set_ylabel(L"$x$ (mm)")
ax8.minorticks_on()
ax8.text(text_x_pos, text_y_pos, L"$(i)$", transform=ax8.transAxes, fontsize=10, color="black")
ax8.set_title(L"$\zeta=1.0,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p8, ax=ax8, label=L"$\mathcal{R}$")

# Constant confining stress zeta 1.0 chi 0.5
ax9 = plt.subplot(5, 2, 10)
p9 = ax9.pcolormesh(xx_stress_zeta_1_0, yy_stress_zeta_1_0, stress_permeability_zeta_1_0, vmin=minimum(stress_permeability_zeta_1_0), vmax=maximum(stress_permeability_zeta_1_0), norm=:log, cmap=colour_map, shading="auto")
ax9.set_xlim(0, maximum(stress_time_vec_zeta_1_0))
ax9.set_xlabel(L"$t$ (s)")
ax9.set_ylim(-25, 25)
ax9.set_ylabel(L"$x$ (mm)")
ax9.minorticks_on()
ax9.text(text_x_pos, text_y_pos, L"$(j)$", transform=ax9.transAxes, fontsize=10, color="black")
ax9.set_title(L"$\zeta=1.0,\,\chi_{0}=0.5$", fontsize=10)
fig.colorbar(p9, ax=ax9, label=L"$\mathcal{R}$")

# Tighten the layout
plt.tight_layout()
plt.show()

# Save it
plt.savefig(figure_filename, dpi=300, bbox_inches="tight")
#symlog, asinh, logit