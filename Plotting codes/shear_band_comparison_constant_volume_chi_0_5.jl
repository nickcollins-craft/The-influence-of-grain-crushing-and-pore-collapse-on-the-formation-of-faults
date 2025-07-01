#= This is a code to plot the comparison of the shear band width predicted by LSA and produced by the FEM for the calibrated system under constant volume =#
using FileIO
using JLD2
using PyPlot
using LaTeXStrings

# Load the data from the JLD2 files
FEM_folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_0_5_p_200/"
fitting_data = load(folder_name * "fitting_results.jld2")
LSA_folder_name = "../Data/constant_volume_shear/zeta_0.5_chi_0.5_p_initial_200.0/"
LSA_results = load(LSA_folder_name * "Lambda_n_results.jld2")
integration_results = load(LSA_folder_name * "integration_results.jld2")

# Specify where the figure is saved
figure_folder = "../Images/FEM/"
figure_filename = figure_folder * "shear_band_comparison_constant_volume_zeta_0_5_chi_0_5_p_200.pdf"

# Make it easier to work with the data
B_params = fitting_data["fitted_params_B"]
γ_params = fitting_data["fitted_params_γ"]

# Get the band thickness from the fitted parameters (noting that the band is the *half* width of the wavelength)
band_thickness_B = π./B_params[1, :]
band_thickness_γ = π./γ_params[1, :]

# Generate the homogeneous strain increment vector
Δγ_FEM = collect(range(0.0, 0.2, length=size(band_thickness_B, 1)))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.025
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(121)
ax0.plot(integration_results["γ_t_accumulated_res"][1, 2, LSA_results["loc_truth_res"]], LSA_results["Λ_n_res"][1, LSA_results["loc_truth_res"]]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\textrm{LSA}$")
ax0.plot(Δγ_FEM, band_thickness_B, color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$\textrm{FEM}$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{21}$")
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.set_ylim(0.00, 50.0)
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.minorticks_on()

# Plot γ_t_dot_21
ax1 = plt.subplot(122)
ax1.plot(integration_results["γ_t_accumulated_res"][1, 2, LSA_results["loc_truth_res"]], LSA_results["Λ_n_res"][1, LSA_results["loc_truth_res"]]./2, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(Δγ_FEM, band_thickness_γ, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{21}$")
ax1.set_ylabel(L"\textrm{Band thickness (mm)}")
ax1.set_ylim(0.0, 50.0)
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.minorticks_on()

plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.875)
fig.legend(loc=9, ncol=2, borderaxespad=0.)

# Save it
plt.show()
plt.savefig(figure_filename)