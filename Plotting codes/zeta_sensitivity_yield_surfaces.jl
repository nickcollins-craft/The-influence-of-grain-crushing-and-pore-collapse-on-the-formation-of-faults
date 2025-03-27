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
chi_posttag = "chi_varying_yield_surface_points.jld2"

# Load the points
yield_surface_B = load(load_folder * B_posttag)
yield_surface_chi = load(load_folder * chi_posttag)

# Extract the points
yield_surface_B_points = yield_surface_B["yield_surface_points"]
yield_surface_chi_points = yield_surface_chi["yield_surface_points"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 10)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# New model, ζ = 0, χ = 0.5, vary B
ax0 = plt.subplot(221)
ax0.plot(yield_surface_B_points[1, 1, 1, :, 5], yield_surface_B_points[1, 1, 1, :, 6], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$B=0.0$")
ax0.plot(yield_surface_B_points[1, 1, 2, :, 5], yield_surface_B_points[1, 1, 2, :, 6], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$B=0.1$")
ax0.plot(yield_surface_B_points[1, 1, 3, :, 5], yield_surface_B_points[1, 1, 3, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$B=0.2$")
ax0.plot(yield_surface_B_points[1, 1, 4, :, 5], yield_surface_B_points[1, 1, 4, :, 6], color=colour_map(colour_vec[4]), linestyle=line_split[1], label=L"$B=0.3$")
ax0.plot(yield_surface_B_points[1, 1, 5, :, 5], yield_surface_B_points[1, 1, 5, :, 6], color=colour_map(colour_vec[5]), linestyle=line_split[1], label=L"$B=0.4$")
ax0.plot(yield_surface_B_points[1, 1, 6, :, 5], yield_surface_B_points[1, 1, 6, :, 6], color=colour_map(colour_vec[6]), linestyle=line_split[1], label=L"$B=0.5$")
ax0.plot(yield_surface_B_points[1, 1, 7, :, 5], yield_surface_B_points[1, 1, 7, :, 6], color=colour_map(colour_vec[7]), linestyle=line_split[1], label=L"$B=0.6$")
ax0.plot(yield_surface_B_points[1, 1, 8, :, 5], yield_surface_B_points[1, 1, 8, :, 6], color=colour_map(colour_vec[8]), linestyle=line_split[1], label=L"$B=0.7$")
ax0.plot(yield_surface_B_points[1, 1, 9, :, 5], yield_surface_B_points[1, 1, 9, :, 6], color=colour_map(colour_vec[9]), linestyle=line_split[1], label=L"$B=0.8$")
ax0.plot(yield_surface_B_points[1, 1, 10, :, 5], yield_surface_B_points[1, 1, 10, :, 6], color=colour_map(colour_vec[10]), linestyle=line_split[1], label=L"$B=0.9$")
ax0.set_xlim(-60.0, 1000.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 500.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# New model, ζ = 0, B = 0, vary χ
ax1 = plt.subplot(222)
ax1.plot(yield_surface_chi_points[1, 1, 1, :, 5], yield_surface_chi_points[1, 1, 1, :, 6], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi=0.0$")
ax1.plot(yield_surface_chi_points[1, 2, 1, :, 5], yield_surface_chi_points[1, 2, 1, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\chi=0.25$")
ax1.plot(yield_surface_chi_points[1, 3, 1, :, 5], yield_surface_chi_points[1, 3, 1, :, 6], color=colour_map(colour_vec[5]), linestyle=line_split[1], label=L"$\chi=0.5$")
ax1.plot(yield_surface_chi_points[1, 4, 1, :, 5], yield_surface_chi_points[1, 4, 1, :, 6], color=colour_map(colour_vec[7]), linestyle=line_split[1], label=L"$\chi=0.75$")
ax1.plot(yield_surface_chi_points[1, 5, 1, :, 5], yield_surface_chi_points[1, 5, 1, :, 6], color=colour_map(colour_vec[9]), linestyle=line_split[1], label=L"$\chi=1.0$")
ax1.set_xlim(-60.0, 375.0)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0.0, 210.0)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# New model, ζ = 1, χ = 0.5, vary B
ax0 = plt.subplot(223)
ax0.plot(yield_surface_B_points[2, 1, 1, :, 5], yield_surface_B_points[2, 1, 1, :, 6], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$B=0.0$")
ax0.plot(yield_surface_B_points[2, 1, 2, :, 5], yield_surface_B_points[2, 1, 2, :, 6], color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$B=0.1$")
ax0.plot(yield_surface_B_points[2, 1, 3, :, 5], yield_surface_B_points[2, 1, 3, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$B=0.2$")
ax0.plot(yield_surface_B_points[2, 1, 4, :, 5], yield_surface_B_points[2, 1, 4, :, 6], color=colour_map(colour_vec[4]), linestyle=line_split[1], label=L"$B=0.3$")
ax0.plot(yield_surface_B_points[2, 1, 5, :, 5], yield_surface_B_points[2, 1, 5, :, 6], color=colour_map(colour_vec[5]), linestyle=line_split[1], label=L"$B=0.4$")
ax0.plot(yield_surface_B_points[2, 1, 6, :, 5], yield_surface_B_points[2, 1, 6, :, 6], color=colour_map(colour_vec[6]), linestyle=line_split[1], label=L"$B=0.5$")
ax0.plot(yield_surface_B_points[2, 1, 7, :, 5], yield_surface_B_points[2, 1, 7, :, 6], color=colour_map(colour_vec[7]), linestyle=line_split[1], label=L"$B=0.6$")
ax0.plot(yield_surface_B_points[2, 1, 8, :, 5], yield_surface_B_points[2, 1, 8, :, 6], color=colour_map(colour_vec[8]), linestyle=line_split[1], label=L"$B=0.7$")
ax0.plot(yield_surface_B_points[2, 1, 9, :, 5], yield_surface_B_points[2, 1, 9, :, 6], color=colour_map(colour_vec[9]), linestyle=line_split[1], label=L"$B=0.8$")
ax0.plot(yield_surface_B_points[2, 1, 10, :, 5], yield_surface_B_points[2, 1, 10, :, 6], color=colour_map(colour_vec[10]), linestyle=line_split[1], label=L"$B=0.9$")
ax0.set_xlim(-60.0, 1500.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 850.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# New model, ζ = 1, B = 0, vary χ
ax1 = plt.subplot(224)
ax1.plot(yield_surface_chi_points[2, 1, 1, :, 5], yield_surface_chi_points[2, 1, 1, :, 6], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\chi=0.0$")
ax1.plot(yield_surface_chi_points[2, 2, 1, :, 5], yield_surface_chi_points[2, 2, 1, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[1], label=L"$\chi=0.25$")
ax1.plot(yield_surface_chi_points[2, 3, 1, :, 5], yield_surface_chi_points[2, 3, 1, :, 6], color=colour_map(colour_vec[5]), linestyle=line_split[1], label=L"$\chi=0.5$")
ax1.plot(yield_surface_chi_points[2, 4, 1, :, 5], yield_surface_chi_points[2, 4, 1, :, 6], color=colour_map(colour_vec[7]), linestyle=line_split[1], label=L"$\chi=0.75$")
ax1.plot(yield_surface_chi_points[2, 5, 1, :, 5], yield_surface_chi_points[2, 5, 1, :, 6], color=colour_map(colour_vec[9]), linestyle=line_split[1], label=L"$\chi=1.0$")
ax1.set_xlim(-60.0, 750.0)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0.0, 500.0)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Save it
plt.savefig(figure_filename)
