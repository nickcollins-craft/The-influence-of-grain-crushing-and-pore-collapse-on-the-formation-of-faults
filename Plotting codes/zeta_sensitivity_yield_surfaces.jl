#= This is a code to compare the mechanical and localisation behaviours of the original CBM model and the new model over their yield surfacees, when the new model is set up to best match the old one, and considering the "positive" orientation of n2 =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/sensitivity_analysis/"
figure_filename = figure_folder * "zeta_sensitivity_yield_surface_varying_B_and_chi.pdf"

# Specify where the data is loaded from
load_folder = "../Data/yield_surface/zeta_sensitivity/"
B_posttag = "B_varying_yield_surface_points.jld2"
χ_posttag = "chi_varying_yield_surface_points.jld2"

# Load the points
yield_surface_B = load(load_folder * B_posttag)
yield_surface_χ = load(load_folder * χ_posttag)

# Extract the points
yield_surface_B_points = yield_surface_B["yield_surface_points"]
yield_surface_χ_points = yield_surface_χ["yield_surface_points"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.6*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec_B_zeta_0 = LinRange(0, 1, 9)
colour_vec_B_zeta_1 = LinRange(0, 1, 5)
colour_vec_χ = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.905

# New model, ζ = 0, χ = 0.5, vary B
ax0 = plt.subplot(221)
ax0.plot(yield_surface_B_points[1, 1, 1, :, 1], yield_surface_B_points[1, 1, 1, :, 2], color=colour_map(colour_vec_B_zeta_0[1]), linestyle=line_split[1], label=L"$B=0.0$")
ax0.plot(yield_surface_B_points[1, 1, 2, :, 1], yield_surface_B_points[1, 1, 2, :, 2], color=colour_map(colour_vec_B_zeta_0[2]), linestyle=line_split[1], label=L"$B=0.1$")
ax0.plot(yield_surface_B_points[1, 1, 3, :, 1], yield_surface_B_points[1, 1, 3, :, 2], color=colour_map(colour_vec_B_zeta_0[3]), linestyle=line_split[1], label=L"$B=0.2$")
ax0.plot(yield_surface_B_points[1, 1, 4, :, 1], yield_surface_B_points[1, 1, 4, :, 2], color=colour_map(colour_vec_B_zeta_0[4]), linestyle=line_split[1], label=L"$B=0.3$")
ax0.plot(yield_surface_B_points[1, 1, 5, :, 1], yield_surface_B_points[1, 1, 5, :, 2], color=colour_map(colour_vec_B_zeta_0[5]), linestyle=line_split[1], label=L"$B=0.4$")
ax0.plot(yield_surface_B_points[1, 1, 6, :, 1], yield_surface_B_points[1, 1, 6, :, 2], color=colour_map(colour_vec_B_zeta_0[6]), linestyle=line_split[1], label=L"$B=0.5$")
ax0.plot(yield_surface_B_points[1, 1, 7, :, 1], yield_surface_B_points[1, 1, 7, :, 2], color=colour_map(colour_vec_B_zeta_0[7]), linestyle=line_split[1], label=L"$B=0.6$")
ax0.plot(yield_surface_B_points[1, 1, 8, :, 1], yield_surface_B_points[1, 1, 8, :, 2], color=colour_map(colour_vec_B_zeta_0[8]), linestyle=line_split[1], label=L"$B=0.7$")
ax0.plot(yield_surface_B_points[1, 1, 9, :, 1], yield_surface_B_points[1, 1, 9, :, 2], color=colour_map(colour_vec_B_zeta_0[9]), linestyle=line_split[1], label=L"$B=0.8$")
ax0.set_xlim(0.0, 560.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 520.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)
ax0.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# New model, ζ = 0, B = 0, vary χ
ax1 = plt.subplot(222)
ax1.plot(yield_surface_χ_points[1, 1, 1, :, 1], yield_surface_χ_points[1, 1, 1, :, 2], color=colour_map(colour_vec_χ[1]), linestyle=line_split[1], label=L"$\chi=0.0$")
ax1.plot(yield_surface_χ_points[1, 2, 1, :, 1], yield_surface_χ_points[1, 2, 1, :, 2], color=colour_map(colour_vec_χ[2]), linestyle=line_split[1], label=L"$\chi=0.25$")
ax1.plot(yield_surface_χ_points[1, 3, 1, :, 1], yield_surface_χ_points[1, 3, 1, :, 2], color=colour_map(colour_vec_χ[3]), linestyle=line_split[1], label=L"$\chi=0.5$")
ax1.plot(yield_surface_χ_points[1, 4, 1, :, 1], yield_surface_χ_points[1, 4, 1, :, 2], color=colour_map(colour_vec_χ[4]), linestyle=line_split[1], label=L"$\chi=0.75$")
ax1.plot(yield_surface_χ_points[1, 5, 1, :, 1], yield_surface_χ_points[1, 5, 1, :, 2], color=colour_map(colour_vec_χ[5]), linestyle=line_split[1], label=L"$\chi=1.0$")
ax1.set_xlim(0.0, 280.0)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0.0, 260.0)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)
ax1.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# New model, ζ = 1, χ = 0.5, vary B
ax2 = plt.subplot(223)
ax2.plot(yield_surface_B_points[2, 1, 1, :, 1], yield_surface_B_points[2, 1, 1, :, 2], color=colour_map(colour_vec_B_zeta_1[1]), linestyle=line_split[1], label=L"$B=0.0$")
ax2.plot(yield_surface_B_points[2, 1, 2, :, 1], yield_surface_B_points[2, 1, 2, :, 2], color=colour_map(colour_vec_B_zeta_1[2]), linestyle=line_split[1], label=L"$B=0.1$")
ax2.plot(yield_surface_B_points[2, 1, 3, :, 1], yield_surface_B_points[2, 1, 3, :, 2], color=colour_map(colour_vec_B_zeta_1[3]), linestyle=line_split[1], label=L"$B=0.2$")
ax2.plot(yield_surface_B_points[2, 1, 4, :, 1], yield_surface_B_points[2, 1, 4, :, 2], color=colour_map(colour_vec_B_zeta_1[4]), linestyle=line_split[1], label=L"$B=0.3$")
ax2.plot(yield_surface_B_points[2, 1, 5, :, 1], yield_surface_B_points[2, 1, 5, :, 2], color=colour_map(colour_vec_B_zeta_1[5]), linestyle=line_split[1], label=L"$B=0.4$")
ax2.set_xlim(0.0, 660.0)
ax2.set_xlabel(L"$p$ (MPa)")
ax2.set_ylim(0.0, 600.0)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)
ax2.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# New model, ζ = 1, B = 0, vary χ
ax3 = plt.subplot(224)
ax3.plot(yield_surface_χ_points[2, 1, 1, :, 1], yield_surface_χ_points[2, 1, 1, :, 2], color=colour_map(colour_vec_χ[1]), linestyle=line_split[1], label=L"$\chi=0.0$")
ax3.plot(yield_surface_χ_points[2, 2, 1, :, 1], yield_surface_χ_points[2, 2, 1, :, 2], color=colour_map(colour_vec_χ[2]), linestyle=line_split[1], label=L"$\chi=0.25$")
ax3.plot(yield_surface_χ_points[2, 3, 1, :, 1], yield_surface_χ_points[2, 3, 1, :, 2], color=colour_map(colour_vec_χ[3]), linestyle=line_split[1], label=L"$\chi=0.5$")
ax3.plot(yield_surface_χ_points[2, 4, 1, :, 1], yield_surface_χ_points[2, 4, 1, :, 2], color=colour_map(colour_vec_χ[4]), linestyle=line_split[1], label=L"$\chi=0.75$")
ax3.plot(yield_surface_χ_points[2, 5, 1, :, 1], yield_surface_χ_points[2, 5, 1, :, 2], color=colour_map(colour_vec_χ[5]), linestyle=line_split[1], label=L"$\chi=1.0$")
ax3.set_xlim(0.0, 600.0)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0.0, 575.0)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)
ax3.legend(loc="upper right", fontsize=10, ncols=3, frameon=false, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.0)

# Tighten the layout
plt.tight_layout()

# Save it
plt.savefig(figure_filename)
