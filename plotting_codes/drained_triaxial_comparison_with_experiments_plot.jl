#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to compare the mechanical behaviour of the new and old model against the experimental data of Klein et al. (2001) =#
using FileIO
using PyPlot
using LaTeXStrings
using CSV
using DataFrames


# Give the name of the file to save the figure as
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "results")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
figure_filename = joinpath(figure_dir, "drained_triaxial_comparison_with_experiments.pdf")

# Specify where the data is loaded from
load_folder_nonlinear = joinpath(project_root, "data", "drained_triaxial", "zeta_0.5_chi_0.44_p_initial_")
load_folder_original_45 = joinpath(project_root, "data", "drained_triaxial", "original", "omega_45.0_p_initial_")
shared_posttag_integration = "/integration_results.jld2"

# Load the results of the new model for different p values
mech_result_nonlinear_120 = load(load_folder_nonlinear * "120.0" * shared_posttag_integration)
mech_result_nonlinear_180 = load(load_folder_nonlinear * "180.0" * shared_posttag_integration)
mech_result_nonlinear_250 = load(load_folder_nonlinear * "250.0" * shared_posttag_integration)
mech_result_nonlinear_300 = load(load_folder_nonlinear * "300.0" * shared_posttag_integration)
mech_result_nonlinear_350 = load(load_folder_nonlinear * "350.0" * shared_posttag_integration)
# Load the results of the original model (45 degree case) for different p values
mech_result_original_45_120 = load(load_folder_original_45 * "120.0" * shared_posttag_integration)
mech_result_original_45_180 = load(load_folder_original_45 * "180.0" * shared_posttag_integration)
mech_result_original_45_250 = load(load_folder_original_45 * "250.0" * shared_posttag_integration)
mech_result_original_45_300 = load(load_folder_original_45 * "300.0" * shared_posttag_integration)
mech_result_original_45_350 = load(load_folder_original_45 * "350.0" * shared_posttag_integration)
# Load the results of the experimental .csv files, starting by specifying the path
data_path = joinpath(project_root, "data", "experimental")
# 120 MPa data
data_120_path = joinpath(data_path, "Klein_et_al_120.csv")
data_120 = CSV.read(data_120_path, DataFrame)
data_120_Δγ11 = collect(data_120[:, 1])
data_120_q_data = collect(data_120[:, 2])
# 180 MPa data
data_180_path = joinpath(data_path, "Klein_et_al_180.csv")
data_180 = CSV.read(data_180_path, DataFrame)
data_180_Δγ11 = collect(data_180[:, 1])
data_180_q_data = collect(data_180[:, 2])
# 250 MPa data
data_250_path = joinpath(data_path, "Klein_et_al_250.csv")
data_250 = CSV.read(data_250_path, DataFrame)
data_250_Δγ11 = collect(data_250[:, 1])
data_250_q_data = collect(data_250[:, 2])
# 300 MPa data
data_300_path = joinpath(data_path, "Klein_et_al_300.csv")
data_300 = CSV.read(data_300_path, DataFrame)
data_300_Δγ11 = collect(data_300[:, 1])
data_300_q_data = collect(data_300[:, 2])
# 350 MPa data
data_350_path = joinpath(data_path, "Klein_et_al_350.csv")
data_350 = CSV.read(data_350_path, DataFrame)
data_350_Δγ11 = collect(data_350[:, 1])
data_350_q_data = collect(data_350[:, 2])


# Calculate the Δγ11
mech_result_nonlinear_120_Δγ11 = mech_result_nonlinear_120["γ_t_accumulated_res"][1, 1, :] .- mech_result_nonlinear_120["γ_t_accumulated_res"][1, 1, 1]
mech_result_nonlinear_180_Δγ11 = mech_result_nonlinear_180["γ_t_accumulated_res"][1, 1, :] .- mech_result_nonlinear_180["γ_t_accumulated_res"][1, 1, 1]
mech_result_nonlinear_250_Δγ11 = mech_result_nonlinear_250["γ_t_accumulated_res"][1, 1, :] .- mech_result_nonlinear_250["γ_t_accumulated_res"][1, 1, 1]
mech_result_nonlinear_300_Δγ11 = mech_result_nonlinear_300["γ_t_accumulated_res"][1, 1, :] .- mech_result_nonlinear_300["γ_t_accumulated_res"][1, 1, 1]
mech_result_nonlinear_350_Δγ11 = mech_result_nonlinear_350["γ_t_accumulated_res"][1, 1, :] .- mech_result_nonlinear_350["γ_t_accumulated_res"][1, 1, 1]
mech_result_original_45_120_Δγ11 = mech_result_original_45_120["γ_t_accumulated_res"][1, 1, :] .- mech_result_original_45_120["γ_t_accumulated_res"][1, 1, 1]
mech_result_original_45_180_Δγ11 = mech_result_original_45_180["γ_t_accumulated_res"][1, 1, :] .- mech_result_original_45_180["γ_t_accumulated_res"][1, 1, 1]
mech_result_original_45_250_Δγ11 = mech_result_original_45_250["γ_t_accumulated_res"][1, 1, :] .- mech_result_original_45_250["γ_t_accumulated_res"][1, 1, 1]
mech_result_original_45_300_Δγ11 = mech_result_original_45_300["γ_t_accumulated_res"][1, 1, :] .- mech_result_original_45_300["γ_t_accumulated_res"][1, 1, 1]
mech_result_original_45_350_Δγ11 = mech_result_original_45_350["γ_t_accumulated_res"][1, 1, :] .- mech_result_original_45_350["γ_t_accumulated_res"][1, 1, 1]


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig = plt.figure(figsize=(width_in_inches, 0.75*width_in_inches))

colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]

# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.008
text_y_pos = 0.88

# 120 MPa
ax0 = plt.subplot2grid((3, 2), (0, 0), colspan=2, fig=fig)
ax0.plot(mech_result_nonlinear_120_Δγ11, mech_result_nonlinear_120["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1], label=L"$\textrm{Nonlinear model}$")
ax0.plot(mech_result_original_45_120_Δγ11, mech_result_original_45_120["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2], label=L"$\textrm{Original model}$")
ax0.scatter(data_120_Δγ11, data_120_q_data, color="black", s=20, marker="x", label="Klein et al. (2001) data")
ax0.set_xlim(0.0, 0.12)
ax0.set_xlabel(L"$\Delta\gamma_{11}$")
ax0.set_ylim(0, 420)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)
ax0.set_title(L"$p_{0} = 120$ MPa", fontsize=10)
    
# 180 MPa
ax1 = plt.subplot2grid((3, 2), (1, 0), fig=fig)
ax1.plot(mech_result_nonlinear_180_Δγ11, mech_result_nonlinear_180["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.plot(mech_result_original_45_180_Δγ11, mech_result_original_45_180["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax1.scatter(data_180_Δγ11, data_180_q_data, color="black", s=20, marker="x")
ax1.set_xlim(0.0, 0.06)
ax1.set_xlabel(L"$\Delta\gamma_{11}$")
ax1.set_ylim(0, 400)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)
ax1.set_title(L"$p_{0} = 180$ MPa", fontsize=10)

# 250 MPa
ax2 = plt.subplot2grid((3, 2), (1, 1), fig=fig)
ax2.plot(mech_result_nonlinear_250_Δγ11, mech_result_nonlinear_250["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax2.plot(mech_result_original_45_250_Δγ11, mech_result_original_45_250["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax2.scatter(data_250_Δγ11, data_250_q_data, color="black", s=20, marker="x")
ax2.set_xlim(0.0, 0.08)
ax2.set_xlabel(L"$\Delta\gamma_{11}$")
ax2.set_ylim(0, 410)
ax2.set_ylabel(L"$q$ (MPa)")
ax2.minorticks_on()
ax2.text(text_x_pos, text_y_pos, L"$(c)$", transform=ax2.transAxes, fontsize=10)
ax2.set_title(L"$p_{0} = 250$ MPa", fontsize=10)

# 300 MPa
ax3 = plt.subplot2grid((3, 2), (2, 0), fig=fig)
ax3.plot(mech_result_nonlinear_300_Δγ11, mech_result_nonlinear_300["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax3.plot(mech_result_original_45_300_Δγ11, mech_result_original_45_300["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax3.scatter(data_300_Δγ11, data_300_q_data, color="black", s=20, marker="x")
ax3.set_xlim(0.0, 0.1)
ax3.set_xlabel(L"$\Delta\gamma_{11}$")
ax3.set_ylim(0, 450)
ax3.set_ylabel(L"$q$ (MPa)")
ax3.minorticks_on()
ax3.text(text_x_pos, text_y_pos, L"$(d)$", transform=ax3.transAxes, fontsize=10)
ax3.set_title(L"$p_{0} = 300$ MPa", fontsize=10)

# 350 MPa
ax4 = plt.subplot2grid((3, 2), (2, 1), fig=fig)
ax4.plot(mech_result_nonlinear_350_Δγ11, mech_result_nonlinear_350["q_e_res"], color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax4.plot(mech_result_original_45_350_Δγ11, mech_result_original_45_350["qres"], color=colour_map(colour_vec[5]), linestyle=line_split[2])
ax4.scatter(data_350_Δγ11, data_350_q_data, color="black", s=20, marker="x")
ax4.set_xlim(0.0, 0.12)
ax4.set_xlabel(L"$\Delta\gamma_{11}$")
ax4.set_ylim(0, 550)
ax4.set_ylabel(L"$q$ (MPa)")
ax4.minorticks_on()
ax4.text(text_x_pos, text_y_pos, L"$(e)$", transform=ax4.transAxes, fontsize=10)
ax4.set_title(L"$p_{0} = 350$ MPa", fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.92)
fig.legend(loc=9, ncol=3, borderaxespad=0., fontsize=10, handlelength=1.5, handletextpad=0.2, columnspacing=1.5, borderpad=0.5, frameon=false)

# Save the figure
plt.savefig(figure_filename)