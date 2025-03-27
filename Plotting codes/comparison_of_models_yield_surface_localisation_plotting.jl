#= This is a code to compare the mechanical and localisation behaviours of the original CBM model and the new model over their yield surfacees, when the new model is set up to best match the old one, and considering the "positive" orientation of n2 =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/model_comparison/"
figure_filename = figure_folder * "comparison_of_models_yield_surface_plot.pdf"

# Specify where the data is loaded from
load_folder = "../Data/yield_surface/"
original_shared_pretag = "original_model_matching/"
original_shared_posttag_points = "yield_surface_points.jld2"
original_shared_posttag_localisation = "Lambda_n_positive_results.jld2"
new_shared_pretag = "new_model_matching/"
new_shared_posttag_points = "yield_surface_points.jld2"
new_shared_posttag_localisation = "Lambda_n_positive_results.jld2"

# Load the originals
yield_surface_original = load(load_folder * original_shared_pretag * original_shared_posttag_points)
loc_original_0 = load(load_folder * original_shared_pretag * "ω_0.0_B_0.7_Lambda_n_positive_results.jld2")
#loc_original_45 = load(load_folder * original_shared_pretag * "45.0" * original_shared_posttag_localisation)
#=loc_original_90 = load(load_folder * original_shared_pretag * "90.0" * original_shared_posttag_localisation)=#
# Load the new model
yield_surface_new = load(load_folder * new_shared_pretag * new_shared_posttag_points)
loc_new_0 = load(load_folder * new_shared_pretag * "zeta_0.0_chi_0.0_B_0.0_" * new_shared_posttag_localisation)
#=loc_new_0_5 = load(load_folder * new_shared_pretag * "0.5" * new_shared_posttag_localisation)
loc_new_1 = load(load_folder * new_shared_pretag * "1.0" * new_shared_posttag_localisation)=#

# Extract the points
yield_surface_original_points = yield_surface_original["yield_surface_points"]
yield_surface_new_points = yield_surface_new["yield_surface_points"]
# Extract the localisation results
loc_original_ω_0_B_0_truths = loc_original_0["loc_truth_res"]
loc_original_ω_0_B_0_Λ_n = loc_original_0["Λ_n_res"]
loc_new_χ_0_B_0 = loc_new_0["loc_truth_res"]
loc_new_Λ_n = loc_new_0["Λ_n_res"]
println("loc_new_χ_0_B_0 = ", loc_new_χ_0_B_0)
println("loc_new_Λ_n = ", loc_new_Λ_n[:, 1])
readline()


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=3, ncols=2, figsize=(width_in_inches, 0.9725*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# Plot the original model, ω = 0.0
ax0 = plt.subplot(321)
ax0.plot(yield_surface_original_points[1, :, 4], yield_surface_original_points[1, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[2, :, 4], yield_surface_original_points[2, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[3, :, 4], yield_surface_original_points[3, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[4, :, 4], yield_surface_original_points[4, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[5, :, 4], yield_surface_original_points[5, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[6, :, 4], yield_surface_original_points[6, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[7, :, 4], yield_surface_original_points[7, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[8, :, 4], yield_surface_original_points[8, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[9, :, 4], yield_surface_original_points[9, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[10, :, 4], yield_surface_original_points[10, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax0.plot(yield_surface_original_points[1, loc_original_ω_0_B_0_truths, 4], yield_surface_original_points[1, loc_original_ω_0_B_0_truths, 5], color=colour_map(colour_vec[1]))
ax0.set_xlim(0.0, 1150.0)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0.0, 750.0)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# New model with χ = 1.0
ax1 = plt.subplot(322)
ax1.plot(yield_surface_new_points[1, 3, 1, :, 5], yield_surface_new_points[1, 3, 1, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 2, :, 5], yield_surface_new_points[1, 3, 2, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 3, :, 5], yield_surface_new_points[1, 3, 3, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 4, :, 5], yield_surface_new_points[1, 3, 4, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 5, :, 5], yield_surface_new_points[1, 3, 5, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 6, :, 5], yield_surface_new_points[1, 3, 6, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 7, :, 5], yield_surface_new_points[1, 3, 7, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 8, :, 5], yield_surface_new_points[1, 3, 8, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 9, :, 5], yield_surface_new_points[1, 3, 9, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.plot(yield_surface_new_points[1, 3, 10, :, 5], yield_surface_new_points[1, 3, 10, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax1.set_xlim(0.0, 1150.0)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0.0, 750.0)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Original model, ω = π/4
ax2 = plt.subplot(323)
ax2.plot(yield_surface_original_points[1, :, 4], yield_surface_original_points[1, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[2, :, 4], yield_surface_original_points[2, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[3, :, 4], yield_surface_original_points[3, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[4, :, 4], yield_surface_original_points[4, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[5, :, 4], yield_surface_original_points[5, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[6, :, 4], yield_surface_original_points[6, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[7, :, 4], yield_surface_original_points[7, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[8, :, 4], yield_surface_original_points[8, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[9, :, 4], yield_surface_original_points[9, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.plot(yield_surface_original_points[10, :, 4], yield_surface_original_points[10, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax2.set_xlim(0.0, 1150.0)
ax2.set_xlabel(L"$p$ (MPa)")
ax2.set_ylim(0.0, 750.0)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# New model, χ = 0.5
ax3 = plt.subplot(324)
ax3.plot(yield_surface_new_points[1, 2, 1, :, 5], yield_surface_new_points[1, 2, 1, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 2, :, 5], yield_surface_new_points[1, 2, 2, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 3, :, 5], yield_surface_new_points[1, 2, 3, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 4, :, 5], yield_surface_new_points[1, 2, 4, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 5, :, 5], yield_surface_new_points[1, 2, 5, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 6, :, 5], yield_surface_new_points[1, 2, 6, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 7, :, 5], yield_surface_new_points[1, 2, 7, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 8, :, 5], yield_surface_new_points[1, 2, 8, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 9, :, 5], yield_surface_new_points[1, 2, 9, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.plot(yield_surface_new_points[1, 2, 10, :, 5], yield_surface_new_points[1, 2, 10, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax3.set_xlim(0.0, 1150.0)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0.0, 750.0)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Original model, ω = π/2
ax4 = plt.subplot(325)
ax4.plot(yield_surface_original_points[1, :, 4], yield_surface_original_points[1, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[2, :, 4], yield_surface_original_points[2, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[3, :, 4], yield_surface_original_points[3, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[4, :, 4], yield_surface_original_points[4, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[5, :, 4], yield_surface_original_points[5, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[6, :, 4], yield_surface_original_points[6, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[7, :, 4], yield_surface_original_points[7, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[8, :, 4], yield_surface_original_points[8, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[9, :, 4], yield_surface_original_points[9, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.plot(yield_surface_original_points[10, :, 4], yield_surface_original_points[10, :, 5], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax4.set_xlim(0.0, 1150.0)
ax4.set_xlabel(L"$p$ (MPa)")
ax4.set_ylim(0.0, 750.0)
ax4.set_ylabel(L"$q$ (MPa)")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# New model, χ = 1.0
ax5 = plt.subplot(326)
ax5.plot(yield_surface_new_points[1, 1, 1, :, 5], yield_surface_new_points[1, 1, 1, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 2, :, 5], yield_surface_new_points[1, 1, 2, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 3, :, 5], yield_surface_new_points[1, 1, 3, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 4, :, 5], yield_surface_new_points[1, 1, 4, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 5, :, 5], yield_surface_new_points[1, 1, 5, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 6, :, 5], yield_surface_new_points[1, 1, 6, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 7, :, 5], yield_surface_new_points[1, 1, 7, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 8, :, 5], yield_surface_new_points[1, 1, 8, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 9, :, 5], yield_surface_new_points[1, 1, 9, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.plot(yield_surface_new_points[1, 1, 10, :, 5], yield_surface_new_points[1, 1, 10, :, 6], color=colour_map(colour_vec[3]), linestyle=line_split[3])
ax5.set_xlim(0.0, 1150.0)
ax5.set_xlabel(L"$p$ (MPa)")
ax5.set_ylim(0.0, 750.0)
ax5.set_ylabel(L"$q$ (MPa)")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)


# Tighten the layout
plt.tight_layout()
# Create the space and make the legend
#fig.subplots_adjust(top=0.93)
#fig.legend(loc=9, ncol=3, borderaxespad=0.)

# Save it
#plt.savefig(figure_filename)
