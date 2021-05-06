#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")

load_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Drained_triaxial/Calibrated/Linear/"
load_filename = load_folder * "integration_results.jld2"
load_filenameΛ = load_folder * "optimisation_results.jld2"

save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Images/Drained_triaxial/Calibrated/Linear/"
save_filename = save_folder * "calibrated_linear_drained_triaxial_integration_version_1.pdf"

int_res = load(load_filename)
opt_res = load(load_filenameΛ)
delta_gamma11 = int_res["γtotres"][1, 1, :] .- int_res["γtotres"][1, 1, 1]

gr()
default(size=(850, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(delta_gamma11,  int_res["Bres"],
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$B$", ylims=(0, 1), annotations=(0.01, 0.92, L"(a)"))
p2 = plot(delta_gamma11, int_res["τres"][1, 1, :],
 xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$\tau_{11} \quad (MPa)$", ylims=(0, 525), label=[L"$\tau_{11}$" L"$\tau_{21}$"], annotations=(0.01, 490, L"(b)"))
p3 = plot(delta_gamma11, int_res["φres"],
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$\phi$", ylims=(0, α_u), annotations=(0.01, 0.55, L"(c)"))
p4 = plot(delta_gamma11, int_res["χres"],
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$\chi$", ylims=(0, 1), annotations=(0.01, 0.92, L"(d)"))
p5 = plot(delta_gamma11, int_res["qres"],
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"q \quad(MPa)", ylims=(0, 375), annotations=(0.01, 350, L"(e)"))
p6 = plot(int_res["pres"], int_res["qres"],
 xlabel=L"p \quad (MPa)", label="", xlims=(0, 275), ylabel=L"q \quad (MPa)", ylims=(0, 350), annotations=(15, 320, L"(f)"))
p7 = plot(delta_gamma11[opt_res["loc_truth_res"]], opt_res["nΛres"][1, opt_res["loc_truth_res"]],
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$n_{1}$", ylims=(0, 1), annotations=(0.01, 0.92, L"(g)"))
p8 = plot(delta_gamma11[opt_res["loc_truth_res"]], opt_res["nΛres"][2, opt_res["loc_truth_res"]]/dmax,
 label="", xlabel=L"$\Delta\gamma_{a}$", xlims=(0.0, 0.2), ylabel=L"$\Lambda_{Max}/d_{Max}$", ylims=(0, 30), annotations=(0.01, 27.5, L"(h)"))

plot(p1, p2, p3, p4, p5, p6, p7, p8, layout = (4, 2))

# Save it
savefig(save_filename)
