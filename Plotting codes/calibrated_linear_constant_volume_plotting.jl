#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")

load_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Constant_volume/Calibrated/Linear/"
load_filename = load_folder * "integration_results.jld2"
load_filenameΛ = load_folder * "optimisation_results.jld2"

save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Images/Constant_volume/Calibrated/Linear/"
save_filename = save_folder * "calibrated_linear_constant_volume_integration_version_1.pdf"

int_res = load(load_filename)
opt_res = load(load_filenameΛ)

one_vec = ones(Float64, (n_timesteps+1))
one_truth = one_vec[opt_res["loc_truth_res"]]

gr()
default(size=(850, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(int_res["γtotres"][2, 1, :],  int_res["Bres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$B$", ylims=(0, 1), annotations=(0.01, 0.92, L"(a)"))
p2 = plot(int_res["γtotres"][2, 1, :], [int_res["τres"][1, 1, :], int_res["τres"][2, 1, :]], xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\tau \quad (MPa)$", ylims=(0, 300), label=[L"$\tau_{11}$" L"$\tau_{21}$"], annotations=(0.01, 275, L"(b)"))
p3 = plot(int_res["γtotres"][2, 1, :], int_res["φres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\phi$", ylims=(0, α_u), annotations=(0.01, 0.55, L"(c)"))
p4 = plot(int_res["γtotres"][2, 1, :], int_res["χres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\chi$", ylims=(0, 1), annotations=(0.01, 0.92, L"(d)"))
p5 = plot(int_res["γtotres"][2, 1, :], int_res["qres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"q \quad(MPa)", ylims=(0, 275), annotations=(0.01, 255, L"(e)"))
p6 = plot(int_res["pres"], int_res["qres"], xlabel=L"p \quad (MPa)", label="", xlims=(75, 175), ylabel=L"q \quad (MPa)", ylims=(100, 250), annotations=(80, 240, L"(f)"))
p7 = plot(int_res["γtotres"][2, 1, opt_res["loc_truth_res"]], one_truth, label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$n_{1}$", ylims=(0, 1), annotations=(0.01, 0.92, L"(g)"))
p8 = plot(int_res["γtotres"][2, 1, opt_res["loc_truth_res"]], opt_res["nΛres"][opt_res["loc_truth_res"]]/dmax, label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\Lambda_{Max}/d_{Max}$", ylims=(0, 800), annotations=(0.01, 750, L"(h)"))

plot(p1, p2, p3, p4, p5, p6, p7, p8, layout = (4, 2))

# Save it
savefig(save_filename)
