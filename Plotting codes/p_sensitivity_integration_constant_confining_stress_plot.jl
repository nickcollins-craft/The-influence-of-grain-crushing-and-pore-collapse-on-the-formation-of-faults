#= This is a code to compare the mechanical behaviour of the new and old model using the calibrated values and varying p =#

using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
figure_folder = "../Images/sensitivity_analysis/"
figure_filename = figure_folder * "p_sensitivity_constant_confining_stress_shear.pdf"

# Specify where the data is loaded from
load_folder_nonlinear = "../Data/constant_confining_stress_shear/zeta_0.5_chi_0.5_p_initial_"
load_folder_original = "../Data/constant_confining_stress_shear/original/omega_45.0_p_initial_"
shared_posttag_integration = "/integration_results.jld2"

# Load the results of the new model for different p values
p_values = [100.0, 200.0, 300.0]
mech_results_nonlinear = Dict(p => load(load_folder_nonlinear * string(p) * shared_posttag_integration) for p in p_values)
# Load the results of the original model for different p values
mech_results_original = Dict(p => load(load_folder_original * string(p) * shared_posttag_integration) for p in p_values)

# Work out the apparent dilation coefficient for the new model
apparent_dilation_coefficients_nonlinear = Dict(p => mech_results_nonlinear[p]["ε_v_p_dot_res"]./mech_results_nonlinear[p]["γ_s_p_dot_res"] for p in p_values)
# Work out the apparent dilation coefficient for the original model
apparent_dilation_coefficients_original = Dict(p => mech_results_original[p]["ε_v_p_dot_res"]./mech_results_original[p]["γ_s_p_dot_res"] for p in p_values)


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=4, ncols=2, figsize=(width_in_inches, 1.25*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]

# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.008
text_y_pos = 0.915

# Plot τ12 vs γ12
ax0 = plt.subplot(421)
for (i, p) in enumerate(p_values)
    ax0.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["τres"][1, 2, :], color=colour_map(colour_vec[i]), linestyle=line_split[1], label=L"$\textrm{New model }p_{0}=$" * string(p) * " MPa")
    ax0.plot(mech_results_original[p]["γ_t_accumulated_res"][1, 2, :], mech_results_original[p]["τres"][1, 2, :], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2], label=L"$\textrm{Original model }p_{0}=$" * string(p) * " MPa")
end
ax0.set_xlim(0.0, 0.20)
ax0.set_xlabel(L"$\Delta\gamma_{12}$")
ax0.set_ylim(0, 240)
ax0.set_ylabel(L"$\tau_{12}$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot p vs γ12
ax1 = plt.subplot(422)
for (i, p) in enumerate(p_values)
    ax1.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["pres"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
    ax1.plot(mech_results_original[p]["γ_t_accumulated_res"][1, 2, :], mech_results_original[p]["pres"], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2])
end
ax1.set_xlim(0.0, 0.2)
ax1.set_xlabel(L"$\Delta\gamma_{12}$")
ax1.set_ylim(0, 340)
ax1.set_ylabel(L"$p$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot q vs γ12
ax2 = plt.subplot(423)
for (i, p) in enumerate(p_values)
    ax2.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["q_e_res"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
    ax2.plot(mech_results_original[p]["γ_t_accumulated_res"][1, 2, :], mech_results_original[p]["qres"], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2])
end
ax2.set_xlim(0.0, 0.2)
ax2.set_xlabel(L"$\Delta\gamma_{12}$")
ax2.set_ylim(0, 440)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot q vs p
ax3 = plt.subplot(424)
for (i, p) in enumerate(p_values)
    ax3.plot(mech_results_nonlinear[p]["pres"], mech_results_nonlinear[p]["q_e_res"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
    ax3.plot(mech_results_original[p]["pres"], mech_results_original[p]["qres"], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2])
end
ax3.set_xlim(0.0, 305)
ax3.set_xlabel(L"$p$ (MPa)")
ax3.set_ylim(0, 440)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Plot B vs γ12
ax4 = plt.subplot(425)
for (i, p) in enumerate(p_values)
    ax4.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["Bres"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
    ax4.plot(mech_results_original[p]["γ_t_accumulated_res"][1, 2, :], mech_results_original[p]["Bres"], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2])
end
ax4.set_xlim(0.0, 0.2)
ax4.set_xlabel(L"$\Delta\gamma_{12}$")
ax4.set_ylim(-0.005, 1.0)
ax4.set_ylabel(L"$B$")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)

# Plot φ vs γ12
ax5 = plt.subplot(426)
for (i, p) in enumerate(p_values)
    ax5.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["φres"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
end
ax5.set_xlim(0.0, 0.2)
ax5.set_xlabel(L"$\Delta\gamma_{12}$")
ax5.set_ylim(0.7745, 0.83)
ax5.set_ylabel(L"$\phi$")
ax5.minorticks_on()
ax5.text(text_x_pos, text_y_pos, L"$(f)$", transform=ax5.transAxes, fontsize=10)

# Plot χ vs γ12
ax6 = plt.subplot(427)
for (i, p) in enumerate(p_values)
    ax6.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], mech_results_nonlinear[p]["χres"], color=colour_map(colour_vec[i]), linestyle=line_split[1])
end
ax6.set_xlim(0.0, 0.2)
ax6.set_xlabel(L"$\Delta\gamma_{12}$")
ax6.set_ylim(-0.005, 0.575)
ax6.set_ylabel(L"$\chi$")
ax6.minorticks_on()
ax6.text(text_x_pos, text_y_pos, L"$(g)$", transform=ax6.transAxes, fontsize=10)

# Plot apparent dilation coefficient vs γ12
ax7 = plt.subplot(428)
for (i, p) in enumerate(p_values)
    ax7.plot(mech_results_nonlinear[p]["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficients_nonlinear[p], color=colour_map(colour_vec[i]), linestyle=line_split[1])
    ax7.plot(mech_results_original[p]["γ_t_accumulated_res"][1, 2, :], apparent_dilation_coefficients_original[p], color=colour_map(colour_vec[i + 3]), linestyle=line_split[2])
end
ax7.set_xlim(0.0, 0.2)
ax7.set_xlabel(L"$\Delta\gamma_{12}$")
ax7.set_ylim(0.0, 5.0)
ax7.set_ylabel(L"$\dot{\varepsilon}_{v}^{p}/\dot{\gamma}_{s}^{p}$")
ax7.minorticks_on()
ax7.text(text_x_pos, text_y_pos, L"$(h)$", transform=ax7.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.95)
fig.legend(loc=9, ncol=3, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=0.5, borderpad=0.5, frameon=false)

# Save it
#plt.savefig(figure_filename)