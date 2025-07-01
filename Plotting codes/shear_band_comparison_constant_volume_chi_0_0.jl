#= This is a code to plot the comparison of the shear band width predicted by LSA and produced by the FEM for the χ=0 system under constant volume =#
using FileIO
using JLD2
using PyPlot
using LaTeXStrings

# Load the data from the JLD2 file
folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_0_0_p_200/"
fitting_data = load(folder_name * "fitting_results.jld2")

# Specify where the figure is saved
figure_folder = "../Images/FEM/"
figure_filename = figure_folder * "representative_cosine_fitting.pdf"

# Make it easier to work with the data
B_params = fitting_data["fitted_params_B"]
γ_params = fitting_data["fitted_params_γ"]

# Get the band thickness from the fitted parameters (noting that the band is the *half* width of the wavelength)
band_thickness_B = π/B_params[1, :]
band_thickness_γ = π/γ_params[1, :]

# Generate the homogeneous strain increment vector
Δγ = collect(range(0.0, 0.2, length=201))


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes_plotting = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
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
ax0 = plt.subplot(121)
ax0.plot(Δγ, band_thickness_B, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$B$")
#ax0.plot(x, B_fitted[:, 20], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$B_{\textrm{fitted}}$")
#ax0.set_xlim(-25, 25)
ax0.set_xlabel(L"$x$ (mm)")
ax0.set_ylabel(L"$B$")
#ax0.set_ylim(-0.001, 0.072)
ax0.legend(loc="upper right", fontsize=10)
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")
ax0.minorticks_on()

# Plot γ_t_dot_21
ax1 = plt.subplot(122)
ax1.plot(Δγ, band_thickness_γ, color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\dot{\gamma}_{21}$")
#ax1.plot(x, γ_t_dot_fitted[:, 20], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\dot{\gamma}_{21, \textrm{fitted}}$")
#ax1.set_xlim(-25, 25)
ax1.set_xlabel(L"$x$ (mm)")
ax1.set_ylabel(L"$\dot{\gamma}_{21}$ (s)$^{-1}$")
#ax1.set_ylim(-0.02, 1.275)
ax1.legend(loc="upper right", fontsize=10)
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")
ax1.minorticks_on()

plt.tight_layout()
plt.show()

# Save it
#plt.savefig(figure_filename)