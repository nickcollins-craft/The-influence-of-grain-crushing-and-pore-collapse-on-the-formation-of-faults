#= This is a code to plot the comparison of the shear band width predicted by the best fit of the FEM results for the calibrated system under constant volume =#
using FileIO
using JLD2
using PyPlot
using LaTeXStrings

# Load the data from the JLD2 files
FEM_folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_0_5_p_200/"
fitting_data = load(FEM_folder_name * "fitting_results.jld2")
processed_data = load(FEM_folder_name * "processed_file.jld2")

# Specify where the figure is saved
figure_folder = "../Images/FEM/"
figure_filename = figure_folder * "shear_band_fitting_comparison.pdf"

# Make it easier to work with the data
B_params = fitting_data["fitted_params_B"]
γ_params = fitting_data["fitted_params_γ"]

# Get the band thickness from the fitted parameters (noting that the band is the *half* width of the wavelength)
band_thickness_B = π./B_params[1, :]
band_thickness_γ = π./γ_params[1, :]

# Generate the homogeneous strain increment vector
Δγ_FEM = zeros(length(band_thickness_B))
Δγ_total = 0.2
time_vec = processed_data["time_vec"]
for t in eachindex(time_vec)
    # Get the total strain increment at this time step
    Δγ_FEM[t] = Δγ_total*time_vec[t]/maximum(time_vec)
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig, axes_plotting = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Plot the comparison of the band thicknesses
ax0 = plt.subplot(111)
ax0.plot(Δγ_FEM, band_thickness_B, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$B_\textrm{width}$")
ax0.plot(Δγ_FEM, band_thickness_γ, color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\gamma_\textrm{width}$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{21}$")
ax0.set_ylabel(L"\textrm{Band thickness (mm)}")
ax0.set_ylim(0.00, 25.0)
ax0.minorticks_on()
ax0.legend(loc="upper right", fontsize=10)

plt.tight_layout()

# Save it
plt.savefig(figure_filename)