#= This is a code to compare the mechanical and localisation behaviours of the new model using the calibrated values =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/sensitivity_analysis/"
figure_filename = figure_folder * "calibrated_constant_volume_shear_p_initial_200.0.pdf"

# Specify where the data is loaded from
load_folder = "../Data/constant_volume_shear/n_rho_3.0_zeta_0.5_chi_0.5_p_initial_200.0/"
shared_posttag_integration = "integration_results.jld2"
#shared_posttag_localisation = "Lambda_n_positive_results.jld2"
#shared_posttag_yield_surface = "yield_surface_points.jld2"

# Load the results of the new model
mech_result = load(load_folder * shared_posttag_integration)
#loc_result_free_n = load(load_folder * shared_posttag_localisation)
loc_result_horizontal = load(load_folder * "Lambda_n_results.jld2")
#yield_surfaces = load(load_folder * shared_posttag_yield_surface)
println("loc_result_truth = ", loc_result_horizontal["loc_truth_res"])
readline()
println("Λn = ", loc_result_horizontal["Λ_n_res"])
readline()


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

# Plot Λ vs γ12
ax0 = plt.subplot(421)
ax0.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["τres"][1, 2, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 150)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
ax1.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["p_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 230)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
ax2.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 250)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
ax3.plot(mech_result["p_res"], mech_result["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
#ax3.plot(yield_surfaces["yield_surface_points"][1, 1, 1, :, 5], yield_surfaces["yield_surface_points"][1, 1, 1, :, 6], color=colour_map(colour_vec[2]), linestyle=line_split[2])
#ax3.plot(yield_surfaces["yield_surface_points"][1, 2, 2, :, 5], yield_surfaces["yield_surface_points"][1, 2, 2, :, 6], color=colour_map(colour_vec[2]), linestyle=line_split[2])
#ax3.plot(yield_surfaces["yield_surface_points"][1, 3, 3, :, 5], yield_surfaces["yield_surface_points"][1, 3, 3, :, 6], color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax3.set_xlim(-0.0, 220)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0, 280)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
ax4.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["Bres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.005, 0.3)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot φ vs γ12
ax5 = plt.subplot(426)
ax5.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["φres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0, 1)
ax5.set_ylabel(L"$\phi$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot χ vs γ12
ax6 = plt.subplot(427)
ax6.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["χres"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(0.0, 1)
ax6.set_ylabel(L"$\chi$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot permeability_ratio vs γ12
ax7 = plt.subplot(428)
ax7.plot(mech_result["γ_t_accumulated_res"][1, 2, :], mech_result["permeability_ratio_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_yscale("log")
ax7.set_ylim(0.01, 3)
ax7.set_ylabel(L"$\textrm{Permeability ratio}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Save it
plt.savefig(figure_filename)