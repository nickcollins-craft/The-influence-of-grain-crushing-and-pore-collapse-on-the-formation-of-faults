#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure for sensitivity on the ζ variable which indicates
capacity to dilate =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")

load_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/drained_triaxial/"
load_filename_zeta_0_0 = load_folder * "zeta_0.0/integration_results.jld2"
load_filename_calibrated = load_folder * "calibrated/integration_results.jld2"
load_filename_zeta_1_0 = load_folder * "zeta_1.0/integration_results.jld2"

save_folder = "scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Images/Drained_triaxial/zeta_sensitivity/noninear/"
save_filename = save_folder * "zeta_sensitivity_nonlinear_drained_triaxial_integration_version_1.pdf"

int_res_0_0 = load(load_filename_zeta_0_0)
int_res_calibrated = load(load_filename_calibrated)
int_res_1_0 = load(load_filename_zeta_1_0)

#γtotres_0_0 = int_res_0_0["γtotres"]
#pres_0_0 = int_res_0_0["pres"]

gr()
default(size=(1000, 650), tickfont=10, guidefont=10, legendfontsize=10)
custom_palette = palette(:plasma, 5)
Plots.font("serif")
p1 = plot([int_res_0_0["γtotres"][1, 1, :], int_res_calibrated["γtotres"][1, 1, :], int_res_1_0["γtotres"][1, 1, :]],
 [int_res_0_0["Bres"], int_res_calibrated["Bres"], int_res_1_0["Bres"]],
 palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
 xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]),
 ylabel=L"$B$", ylims=(0, 1), yticks=([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], [L"0.0", L"0.2", L"0.4", L"0.6", L"0.8", L"1.0"]),
 label=[L"$\zeta=0.0$" L"$\zeta=0.5$" L"$\zeta=1.0$"], legend=:top, annotations=(0.01, 0.92, L"(a)"))

p2 = plot([int_res_0_0["γtotres"][1, 1, :], int_res_calibrated["γtotres"][1, 1, :], int_res_1_0["γtotres"][1, 1, :]], [int_res_0_0["τres"][1, 1, :], int_res_calibrated["τres"][1, 1, :], int_res_1_0["τres"][1, 1, :]],
palette = custom_palette, xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), ylabel=L"$\tau_{11} \quad (MPa)$", ylims=(0, 400), label="", annotations=(0.01, 140, L"(b)"))

p3 = plot([int_res_0_0["γtotres"][1, 1, :], int_res_calibrated["γtotres"][1, 1, :], int_res_1_0["γtotres"][1, 1, :]], [int_res_0_0["φres"], int_res_calibrated["φres"], int_res_1_0["φres"]],
 palette = custom_palette, label="", xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), ylabel=L"$\phi$", ylims=(0, α_u), annotations=(0.01, 0.55, L"(c)"))

 p4 = plot([int_res_0_0["γtotres"][1, 1, :], int_res_calibrated["γtotres"][1, 1, :], int_res_1_0["γtotres"][1, 1, :]], [int_res_0_0["χres"], int_res_calibrated["χres"], int_res_1_0["χres"]],
 palette = custom_palette, label="", xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), ylabel=L"$\chi$", ylims=(0, 0.6), annotations=(0.01, 0.92, L"(d)"))

 p5 = plot([int_res_0_0["γtotres"][1, 1, :], int_res_calibrated["γtotres"][1, 1, :], int_res_1_0["γtotres"][1, 1, :]], [int_res_0_0["qres"], int_res_calibrated["qres"], int_res_1_0["qres"]],
 palette = custom_palette, label="", xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), ylabel=L"q \quad (MPa)", ylims=(0, 325), annotations=(0.01, 305, L"(e)"))

 p6 = plot([int_res_0_0["pres"], int_res_calibrated["pres"], int_res_1_0["pres"]], [int_res_0_0["qres"], int_res_calibrated["qres"], int_res_1_0["qres"]],
 palette = custom_palette, xlabel=L"p \quad (MPa)", label="", xlims=(0, 200), ylabel=L"q \quad (MPa)", ylims=(0, 325), annotations=(10, 280, L"(f)"))

 plot(p1, p2, p3, p4, p5, p6, layout = (2, 3))
# Save it
#savefig(save_filename)
