#= This is a code to compare the mechanical and localisation behaviours of the new model using the calibrated values =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/sensitivity_analysis/"
figure_filename = figure_folder * "calibrated_constant_confining_stress_shear_p_initial_200.0_localisation.pdf"

# Specify where the data is loaded from
load_folder = "../Data/constant_confining_stress_shear/n_rho_3.0_zeta_0.5_chi_0.5_p_initial_200.0/"
shared_posttag_integration = "integration_results.jld2"
shared_posttag_localisation = "Lambda_n_positive_results.jld2"

# Load the results of the new model
mech_result = load(load_folder * shared_posttag_integration)
loc_result = load(load_folder * shared_posttag_localisation)
loc_truths = loc_result["loc_truth_res"]
Λ = loc_result["Λ_n_res"][1, :]
n1 = loc_result["Λ_n_res"][2, :]
eigenvector_product = loc_result["eigenvector_orientation_product"]
real_part_root = loc_result["real_part_res"]



# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(width_in_inches, 0.625*width_in_inches))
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
ax0 = plt.subplot(221)
ax0.plot(mech_result["γ_t_accumulated_res"][1, 2, loc_truths], Λ[loc_truths], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
#ax0.set_ylim(0, 100)
ax0.set_ylabel(L"$\Lambda$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot n1 vs γ12
ax1 = plt.subplot(222)
ax1.plot(mech_result["γ_t_accumulated_res"][1, 2, loc_truths], n1[loc_truths], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
#ax1.set_ylim(0, 1.15)
ax1.set_ylabel(L"$n_{1}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot the eigenvector orieentation product vs γ12
ax2 = plt.subplot(223)
ax2.plot(mech_result["γ_t_accumulated_res"][1, 2, loc_truths], eigenvector_product[loc_truths], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
#ax2.set_ylim(0, 0.18)
ax2.set_ylabel(L"$n_{i}g_{i}$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot real part of the root vs γ12
ax3 = plt.subplot(224)
ax3.plot(mech_result["γ_t_accumulated_res"][1, 2, :], real_part_root, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.set_xlim(0.0, 0.2)
ax3.set_xlabel(L"$\Delta\gamma_{12}$")
#ax3.set_ylim(-7000, 17000)
ax3.set_ylabel(L"$\Re(s)$ (s$^{-1}$)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Save it
plt.savefig(figure_filename)