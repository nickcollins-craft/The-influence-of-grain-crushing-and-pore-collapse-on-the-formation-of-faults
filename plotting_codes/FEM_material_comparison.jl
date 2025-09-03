#= This is a code to compare the material responses at the centre of the shear band with the single element integrations that generate the LSAs =#
using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/discussion/"
figure_filename = figure_folder * "FEM_material_comparison.pdf"

# Specify where the data is loaded from
load_file_FEM_constant_volume = "/scratch/ncc/data/CBM/FEM/constant_volume/constant_volume_zeta_0_5_chi_0_5_p_200/processed_file.jld2"
load_file_FEM_constant_confining_stress = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_confining_stress_zeta_0_5_chi_0_5_p_200/processed_file.jld2"

# Load the results of the finite element simulations for constant volume
processed_file_FEM_constant_volume = load(load_file_FEM_constant_volume)
# Load the results of the finite element simulations for constant confining stress
processed_file_FEM_constant_confining_stress = load(load_file_FEM_constant_confining_stress)

# Get the index of the element that has the largest value of B at the last time step
index_max_B_constant_volume = argmax(processed_file_FEM_constant_volume["B"][:, end])
index_max_B_constant_confining_stress = argmax(processed_file_FEM_constant_confining_stress["B"][:, end])
# Get the index of the element that is five in from the boundary
index_outside_band = size(processed_file_FEM_constant_volume["B"])[1] - 5

# Extract the homogeneous strain increments and plastic strain rate invariants
time_vec_constant_volume = processed_file_FEM_constant_volume["time_vec"]
time_vec_constant_confining_stress = processed_file_FEM_constant_confining_stress["time_vec"]
Δγ_FEM_constant_volume = zeros(length(time_vec_constant_volume))
ε_v_p_dot_FEM_constant_volume = zeros(length(time_vec_constant_volume))
γ_s_p_dot_FEM_constant_volume = zeros(length(time_vec_constant_volume))
for t in eachindex(time_vec_constant_volume)
    # Get the total strain increment at this time step
    Δγ_FEM_constant_volume[t] = 0.2*time_vec_constant_volume[t]/maximum(time_vec_constant_volume)
    if t == 1
        ε_v_p_dot_FEM_constant_volume[t] = 0.0
        γ_s_p_dot_FEM_constant_volume[t] = 0.0
    else
        # Get the plastic strain rate invariants at this time step
        ε_v_p_dot_FEM_constant_volume[t] = (processed_file_FEM_constant_volume["ε_v_p"][index_max_B_constant_volume, t] - processed_file_FEM_constant_volume["ε_v_p"][index_max_B_constant_volume, t - 1])/(time_vec_constant_volume[t] - time_vec_constant_volume[t - 1])
        γ_s_p_dot_FEM_constant_volume[t] = (processed_file_FEM_constant_volume["γ_s_p"][index_max_B_constant_volume, t] - processed_file_FEM_constant_volume["γ_s_p"][index_max_B_constant_volume, t - 1])/(time_vec_constant_volume[t] - time_vec_constant_volume[t - 1])
    end
end
Δγ_FEM_constant_confining_stress = zeros(length(time_vec_constant_confining_stress))
ε_v_p_dot_FEM_constant_confining_stress = zeros(length(time_vec_constant_confining_stress))
γ_s_p_dot_FEM_constant_confining_stress = zeros(length(time_vec_constant_confining_stress))
for t in eachindex(time_vec_constant_confining_stress)
    # Get the total strain increment at this time step
    Δγ_FEM_constant_confining_stress[t] = 0.2*time_vec_constant_confining_stress[t]/maximum(time_vec_constant_confining_stress)
    if t == 1
        ε_v_p_dot_FEM_constant_confining_stress[t] = 0.0
        γ_s_p_dot_FEM_constant_confining_stress[t] = 0.0
    else
        # Get the plastic strain rate invariants at this time step
        ε_v_p_dot_FEM_constant_confining_stress[t] = (processed_file_FEM_constant_confining_stress["ε_v_p"][index_max_B_constant_confining_stress, t] - processed_file_FEM_constant_confining_stress["ε_v_p"][index_max_B_constant_confining_stress, t - 1])/(time_vec_constant_confining_stress[t] - time_vec_constant_confining_stress[t - 1])
        γ_s_p_dot_FEM_constant_confining_stress[t] = (processed_file_FEM_constant_confining_stress["γ_s_p"][index_max_B_constant_confining_stress, t] - processed_file_FEM_constant_confining_stress["γ_s_p"][index_max_B_constant_confining_stress, t - 1])/(time_vec_constant_confining_stress[t] - time_vec_constant_confining_stress[t - 1])
    end
end

# Work out the apparent dilation coefficient
γ_s_p_dot_constant_volume_outside = (processed_file_FEM_constant_volume["γ_s_p"][index_outside_band, 2:end] - processed_file_FEM_constant_volume["γ_s_p"][index_outside_band, 1:end-1]) ./ (time_vec_constant_volume[2:end] - time_vec_constant_volume[1:end-1])
ε_v_p_dot_constant_volume_outside = (processed_file_FEM_constant_volume["ε_v_p"][index_outside_band, 2:end] - processed_file_FEM_constant_volume["ε_v_p"][index_outside_band, 1:end-1]) ./ (time_vec_constant_volume[2:end] - time_vec_constant_volume[1:end-1])
apparent_dilation_coefficient_constant_volume_outside = ε_v_p_dot_constant_volume_outside./γ_s_p_dot_constant_volume_outside

γ_s_p_dot_constant_confining_stress_outside = (processed_file_FEM_constant_confining_stress["γ_s_p"][index_outside_band, 2:end] - processed_file_FEM_constant_confining_stress["γ_s_p"][index_outside_band, 1:end-1]) ./ (time_vec_constant_confining_stress[2:end] - time_vec_constant_confining_stress[1:end-1])
ε_v_p_dot_constant_confining_stress_outside = (processed_file_FEM_constant_confining_stress["ε_v_p"][index_outside_band, 2:end] - processed_file_FEM_constant_confining_stress["ε_v_p"][index_outside_band, 1:end-1]) ./ (time_vec_constant_confining_stress[2:end] - time_vec_constant_confining_stress[1:end-1])
apparent_dilation_coefficient_constant_confining_stress_outside = ε_v_p_dot_constant_confining_stress_outside./γ_s_p_dot_constant_confining_stress_outside
apparent_dilation_coefficient_FEM_constant_volume = ε_v_p_dot_FEM_constant_volume./γ_s_p_dot_FEM_constant_volume
apparent_dilation_coefficient_FEM_constant_confining_stress = ε_v_p_dot_FEM_constant_confining_stress./γ_s_p_dot_FEM_constant_confining_stress

# Get the net mean stresses for the finite element simulations
constant_volume_FEM_p = processed_file_FEM_constant_volume["p_t"][index_max_B_constant_volume, :] + processed_file_FEM_constant_volume["p_e"][index_max_B_constant_volume, :]
constant_confining_stress_FEM_p = processed_file_FEM_constant_confining_stress["p_t"][index_max_B_constant_confining_stress, :] + processed_file_FEM_constant_confining_stress["p_e"][index_max_B_constant_confining_stress, :]
constant_volume_FEM_p_outside = processed_file_FEM_constant_volume["p_t"][index_outside_band, :] + processed_file_FEM_constant_volume["p_e"][index_outside_band, :]
constant_confining_stress_FEM_p_outside = processed_file_FEM_constant_confining_stress["p_t"][index_outside_band, :] + processed_file_FEM_constant_confining_stress["p_e"][index_outside_band, :]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=4, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot τ12 vs γ12
ax0 = plt.subplot(421)
ax0.plot(Δγ_FEM_constant_volume, abs.(processed_file_FEM_constant_volume["τ"][4, index_outside_band, :]), color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\textrm{Constant volume outside the band}$")
ax0.plot(Δγ_FEM_constant_confining_stress, abs.(processed_file_FEM_constant_confining_stress["τ"][4, index_outside_band, :]), color=colour_map(colour_vec[2]), linestyle=line_split[1], label=L"$\textrm{Constant confining stress outside the band}$")
ax0.plot(Δγ_FEM_constant_volume, abs.(processed_file_FEM_constant_volume["τ"][4, index_max_B_constant_volume, :]), color=colour_map(colour_vec[4]), linestyle=line_split[2],label=L"$\textrm{Constant volume at band centre}$")
ax0.plot(Δγ_FEM_constant_confining_stress, abs.(processed_file_FEM_constant_confining_stress["τ"][4, index_max_B_constant_confining_stress, :]), color=colour_map(colour_vec[5]), linestyle=line_split[2],label=L"$\textrm{Constant confining stress at the band centre}$")
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 125)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
ax1.plot(Δγ_FEM_constant_volume, constant_volume_FEM_p_outside, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(Δγ_FEM_constant_confining_stress, constant_confining_stress_FEM_p_outside, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax1.plot(Δγ_FEM_constant_volume, constant_volume_FEM_p, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax1.plot(Δγ_FEM_constant_confining_stress, constant_confining_stress_FEM_p, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 230)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
ax2.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["q"][index_outside_band, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["q"][index_outside_band, :], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax2.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["q"][index_max_B_constant_volume, :], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax2.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["q"][index_max_B_constant_confining_stress, :], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 220)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
ax3.plot(constant_volume_FEM_p_outside, processed_file_FEM_constant_volume["q"][index_outside_band, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(constant_confining_stress_FEM_p_outside, processed_file_FEM_constant_confining_stress["q"][index_outside_band, :], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax3.plot(constant_volume_FEM_p, processed_file_FEM_constant_volume["q"][index_max_B_constant_volume, :], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax3.plot(constant_confining_stress_FEM_p, processed_file_FEM_constant_confining_stress["q"][index_max_B_constant_confining_stress, :], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.set_xlim(0.0, 210)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0, 200)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
ax4.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["B"][index_outside_band, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["B"][index_outside_band, :], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax4.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["B"][index_max_B_constant_volume, :], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax4.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["B"][index_max_B_constant_confining_stress, :], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.005, 0.7)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot φ vs γ12
ax5 = plt.subplot(426)
ax5.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["φ"][index_outside_band, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax5.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["φ"][index_outside_band, :], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax5.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["φ"][index_max_B_constant_volume, :], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax5.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["φ"][index_max_B_constant_confining_stress, :], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0.745, 0.82)
ax5.set_ylabel(L"$\phi$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot χ vs γ12
ax6 = plt.subplot(427)
ax6.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["χ"][index_outside_band, :], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax6.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["χ"][index_outside_band, :], color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax6.plot(Δγ_FEM_constant_volume, processed_file_FEM_constant_volume["χ"][index_max_B_constant_volume, :], color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax6.plot(Δγ_FEM_constant_confining_stress, processed_file_FEM_constant_confining_stress["χ"][index_max_B_constant_confining_stress, :], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(0.0, 0.575)
ax6.set_ylabel(L"$\chi$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot apparent dilation coefficient vs γ12
ax7 = plt.subplot(428)
ax7.plot(Δγ_FEM_constant_volume[2:end], apparent_dilation_coefficient_constant_volume_outside, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax7.plot(Δγ_FEM_constant_confining_stress[2:end], apparent_dilation_coefficient_constant_confining_stress_outside, color=colour_map(colour_vec[2]), linestyle=line_split[1])
ax7.plot(Δγ_FEM_constant_volume, apparent_dilation_coefficient_FEM_constant_volume, color=colour_map(colour_vec[4]), linestyle=line_split[2])
ax7.plot(Δγ_FEM_constant_confining_stress, apparent_dilation_coefficient_FEM_constant_confining_stress, color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_ylim(0.0, 0.22)
ax7.set_ylabel(L"$\dot{\varepsilon}_{v}^{p}/\dot{\gamma}_{s}^{p}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.945)
fig.legend(loc=9, ncol=2, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save it
if !isdir(figure_folder)
    mkpath(figure_folder)
end
plt.savefig(figure_filename)