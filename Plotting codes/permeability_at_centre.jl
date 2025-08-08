#= This is a code to plot the evolution of the permeability ratio for all systems at key points =#

using FileIO
using PyPlot
using LaTeXStrings


# Specify where the data is loaded from
load_folder_constant_volume = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_"
load_folder_constant_confining_stress = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_"
shared_posttag = "_p_200/processed_file.jld2"

# Give the name of the file to save the figure as
figure_folder = "../Images/discussion/"
figure_filename = figure_folder * "permeability_at_centre.pdf"

# Constant volume zeta 0.5 chi 0.5
volume_chi_0_5 = load(load_folder_constant_volume * "0_5_chi_0_5" * shared_posttag)
volume_permeability_chi_0_5 = minimum(volume_chi_0_5["permeability"], dims=1)[1, :]
volume_strain_vec_chi_0_5 = 0.2*volume_chi_0_5["time_vec"]

# Constant confining stress zeta 0.5 chi 0.5
stress_chi_0_5 = load(load_folder_constant_confining_stress * "0_5_chi_0_5" * shared_posttag)
stress_permeability_chi_0_5 = minimum(stress_chi_0_5["permeability"], dims=1)[1, :]
stress_strain_vec_chi_0_5 = 0.2*stress_chi_0_5["time_vec"]

# Constant volume zeta 0.5 chi 0.0
volume_chi_0_0 = load(load_folder_constant_volume * "0_5_chi_0_0" * shared_posttag)
volume_permeability_chi_0_0 = minimum(volume_chi_0_0["permeability"], dims=1)[1, :]
volume_strain_vec_chi_0_0 = 0.2*volume_chi_0_0["time_vec"]

# Constant confining stress zeta 0.5 chi 0.5
stress_chi_0_0 = load(load_folder_constant_confining_stress * "0_5_chi_0_0" * shared_posttag)
stress_permeability_chi_0_0 = minimum(stress_chi_0_0["permeability"], dims=1)[1, :]
stress_strain_vec_chi_0_0 = 0.2*stress_chi_0_0["time_vec"]

# Constant volume zeta 0.5 chi 1.0
volume_chi_1_0 = load(load_folder_constant_volume * "0_5_chi_1_0" * shared_posttag)
volume_permeability_chi_1_0 = minimum(volume_chi_1_0["permeability"], dims=1)[1, :]
volume_strain_vec_chi_1_0 = 0.2*volume_chi_1_0["time_vec"]

# Constant confining stress zeta 0.5 chi 1.0
stress_chi_1_0 = load(load_folder_constant_confining_stress * "0_5_chi_1_0" * shared_posttag)
stress_permeability_chi_1_0 = minimum(stress_chi_1_0["permeability"], dims=1)[1, :]
stress_strain_vec_chi_1_0 = 0.2*stress_chi_1_0["time_vec"]

# Constant volume zeta 0.0 chi 0.5
volume_zeta_0_0 = load(load_folder_constant_volume * "0_0_chi_0_5" * shared_posttag)
volume_permeability_zeta_0_0 = minimum(volume_zeta_0_0["permeability"], dims=1)[1, :]
volume_strain_vec_zeta_0_0 = 0.2*volume_zeta_0_0["time_vec"]

# Constant confining stress zeta 0.0 chi 0.5
stress_zeta_0_0 = load(load_folder_constant_confining_stress * "0_0_chi_0_5" * shared_posttag)
stress_permeability_zeta_0_0 = minimum(stress_zeta_0_0["permeability"], dims=1)[1, :]
stress_strain_vec_zeta_0_0 = 0.2*stress_zeta_0_0["time_vec"]

# Constant volume zeta 0.0 chi 0.5
volume_zeta_1_0 = load(load_folder_constant_volume * "1_0_chi_0_5" * shared_posttag)
volume_permeability_zeta_1_0 = minimum(volume_zeta_1_0["permeability"], dims=1)[1, :]
volume_strain_vec_zeta_1_0 = 0.2*volume_zeta_1_0["time_vec"]

# Constant confining stress zeta 0.0 chi 0.5
stress_zeta_1_0 = load(load_folder_constant_confining_stress * "1_0_chi_0_5" * shared_posttag)
stress_permeability_zeta_1_0 = minimum(stress_zeta_1_0["permeability"], dims=1)[1, :]
stress_strain_vec_zeta_1_0 = 0.2*stress_zeta_1_0["time_vec"]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.525*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.925

# Constant volume zeta 0.5 chi 0.5
ax0 = plt.subplot(121)
ax0.plot(volume_strain_vec_chi_0_5, volume_permeability_chi_0_5, color=colour_map(colour_vec[1]), label=L"\zeta=0.5,\,\chi_{0}=0.5")
ax0.plot(volume_strain_vec_chi_0_0, volume_permeability_chi_0_0, color=colour_map(colour_vec[2]), label=L"$\zeta=0.5,\,\chi_{0}=0.0$")
ax0.plot(volume_strain_vec_chi_1_0, volume_permeability_chi_1_0, color=colour_map(colour_vec[3]), label=L"$\zeta=0.5,\,\chi_{0}=1.0$")
ax0.plot(volume_strain_vec_zeta_0_0, volume_permeability_zeta_0_0, color=colour_map(colour_vec[4]), label=L"$\zeta=0.0,\,\chi_{0}=0.5$")
ax0.plot(volume_strain_vec_zeta_1_0, volume_permeability_zeta_1_0, color=colour_map(colour_vec[5]), label=L"$\zeta=1.0,\,\chi_{0}=0.5$")
ax0.set_yscale("log")
ax0.set_xlim(0, 0.2)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0.00001, 4)
ax0.set_ylabel(L"$\mathcal{R}$")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10, color="black")

# Constant confining stress zeta 0.5 chi 0.5
ax1 = plt.subplot(122)
ax1.plot(stress_strain_vec_chi_0_5, stress_permeability_chi_0_5, color=colour_map(colour_vec[1]))
ax1.plot(stress_strain_vec_chi_0_0, stress_permeability_chi_0_0, color=colour_map(colour_vec[2]))
ax1.plot(stress_strain_vec_chi_1_0, stress_permeability_chi_1_0, color=colour_map(colour_vec[3]))
ax1.plot(stress_strain_vec_zeta_0_0, stress_permeability_zeta_0_0, color=colour_map(colour_vec[4]))
ax1.plot(stress_strain_vec_zeta_1_0, stress_permeability_zeta_1_0, color=colour_map(colour_vec[5]))
ax1.set_yscale("log")
ax1.set_xlim(0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0.00001, 4)
ax1.set_ylabel(L"$\mathcal{R}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10, color="black")

# Tighten the layout
plt.tight_layout()
plt.show()

# Add a legend
fig.subplots_adjust(top=0.875)
fig.legend(loc=9, ncol=5, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save it
plt.savefig(figure_filename)