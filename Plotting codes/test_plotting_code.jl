#= This is a code to compare the localisation wavelengths of the constant volume integrations comparing between the original model, the linear model and the nonlinear model =#

using FileIO
using PyPlot
using LaTeXStrings

target_stress = string(200.0)
load_type = "constant_confining_stress_shear"
load_folder = "../Data/" * load_type * "/"
shared_tag_integration = "n_epsilon_0.0_n_phi_1.0_zeta_0.5_chi_0.5_p_initial_" * target_stress * "/integration_results.jld2"
shared_tag_localisation = "n_epsilon_0.0_n_phi_1.0_zeta_0.5_chi_0.5_p_initial_" * target_stress * "/Lambda_n_results.jld2"
#linear_tag_integration = "original/omega_0.0_p_frac_0.3/integration_results.jld2"
#linear_tag_localisation = "original/omega_0.0_p_frac_0.3/Lambda_n_results.jld2"
nonlinear_integration = load_folder * shared_tag_integration
nonlinear_localisation = load_folder * shared_tag_localisation
#linear_tag_integration = load_folder * linear_tag_integration
#linear_tag_localisation = load_folder * linear_tag_localisation
dmax = 0.105

figure_folder = "../Images/" * load_type * "/"
figure_filename = figure_folder * load_type * "_" * target_stress * ".pdf"

int_res_nonlinear = load(nonlinear_integration)
bif_res_nonlinear = load(nonlinear_localisation)
#int_res_linear = load(linear_tag_integration)
#bif_res_linear = load(linear_tag_localisation)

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
text_y_pos = 0.91

# Plot Λ
ax0 = plt.subplot(221)
ax0.plot(int_res_nonlinear["γtotres"][1, 2, bif_res_nonlinear["loc_truth_res"]], bif_res_nonlinear["Λ_n_res"][1, bif_res_nonlinear["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\textrm{Initial confining stress}$" * " = " * target_stress * " MPa")
#ax0.plot(int_res_linear["γtotres"][1, 2, bif_res_linear["loc_truth_res"]], bif_res_linear["Λ_n_res"][1, bif_res_linear["loc_truth_res"]]/dmax, color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"$\textrm{Initial confining stress}$" * " = 120.1 MPa")
ax0.set_xlim(0.0, 0.06)
ax0.set_xlabel(L"$\Delta\gamma_{21}$")
ax0.set_ylim(0, 100)
ax0.set_ylabel(L"$\Lambda/d_{Max}$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot n_1
ax1 = plt.subplot(222)
ax1.plot(int_res_nonlinear["γtotres"][1, 2, bif_res_nonlinear["loc_truth_res"]], bif_res_nonlinear["Λ_n_res"][2, bif_res_nonlinear["loc_truth_res"]], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.set_xlim(0.0, 0.06)
ax1.set_xlabel(L"$\Delta\gamma_{21}$")
ax1.set_ylim(0, 1.15)
ax1.set_ylabel(L"$n_{1}$")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Plot Re(β)
ax2 = plt.subplot(223)
ax2.plot(int_res_nonlinear["γtotres"][1, 2, :], bif_res_nonlinear["real_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.set_xlim(0.0, 0.06)
ax2.set_xlabel(L"$\Delta\gamma_{21}$")
ax2.set_ylim(-1E6, 6E5)
ax2.set_ylabel(L"$\Re(\beta)$")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)

# Plot Im(β)
ax3 = plt.subplot(224)
ax3.plot(int_res_nonlinear["γtotres"][1, 2, :], bif_res_nonlinear["imaginary_part_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.set_xlim(0.0, 0.06)
ax3.set_xlabel(L"$\Delta\gamma_{21}$")
#ax3.set_ylim(-0.00001, 0.00016)
ax3.set_ylabel(L"$\Im(\beta)$")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Create the space and make the legend
fig.subplots_adjust(top=0.93)
fig.legend(loc=9, ncol=3, borderaxespad=0.)

# Save it
if !isdir(figure_folder)
    mkpath(figure_folder)
end
#plt.savefig(figure_filename) 
