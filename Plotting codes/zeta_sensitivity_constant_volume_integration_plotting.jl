#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure for sensitivity on the ζ variable which indicates
capacity to dilate =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")

load_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Constant_volume/zeta_sensitivity/Linear/"
load_filename1 = load_folder * "zeta_0/integration_results.jld2"
load_filenameΛ1 = load_folder * "zeta_0/optimisation_results.jld2"
load_filename2 = load_folder * "zeta_033/integration_results.jld2"
load_filenameΛ2 = load_folder * "zeta_033/optimisation_results.jld2"
load_filename3 = load_folder * "zeta_067/integration_results.jld2"
load_filenameΛ3 = load_folder * "zeta_067/optimisation_results.jld2"
load_filename4 = load_folder * "zeta_1/integration_results.jld2"
load_filenameΛ4 = load_folder * "zeta_1/optimisation_results.jld2"

save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Images/Constant_volume/zeta_sensitivity/Linear/"
save_filename = save_folder * "zeta_sensitivity_linear_constant_volume_integration_version_1.pdf"

int_res1 = load(load_filename1)
opt_res1 = load(load_filenameΛ1)
int_res2 = load(load_filename2)
opt_res2 = load(load_filenameΛ2)
int_res3 = load(load_filename3)
opt_res3 = load(load_filenameΛ3)
int_res4 = load(load_filename4)
opt_res4 = load(load_filenameΛ4)

one_vec1 = ones(Float64, (n_timesteps+1))
one_truth1 = one_vec1[opt_res1["loc_truth_res"]]
one_vec2 = ones(Float64, (n_timesteps+1))
one_truth2 = one_vec2[opt_res2["loc_truth_res"]]
one_vec3 = ones(Float64, (n_timesteps+1))
one_truth3 = one_vec3[opt_res3["loc_truth_res"]]
one_vec4 = ones(Float64, (n_timesteps+1))
one_truth4 = one_vec4[opt_res4["loc_truth_res"]]

gr()
default(size=(850, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot([int_res1["γtotres"][2, 1, :], int_res2["γtotres"][2, 1, :], int_res3["γtotres"][2, 1, :], int_res4["γtotres"][2, 1, :]], [int_res1["Bres"], int_res2["Bres"], int_res3["Bres"], int_res4["Bres"]],
 xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$B$", ylims=(0, 1), label=[L"$\zeta=0.0$" L"$\zeta=0.33$" L"$\zeta=0.67$" L"$\zeta=1.0$"], legend=:top, annotations=(0.01, 0.92, L"(a)"))
p2 = plot([int_res1["γtotres"][2, 1, :], int_res2["γtotres"][2, 1, :], int_res3["γtotres"][2, 1, :], int_res4["γtotres"][2, 1, :]], [int_res1["τres"][2, 1, :], int_res2["τres"][2, 1, :], int_res3["τres"][2, 1, :], int_res4["τres"][2, 1, :]],
 xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\tau_{21} \quad (MPa)$", ylims=(0, 150), label="", annotations=(0.01, 140, L"(b)"))
p3 = plot([int_res1["γtotres"][2, 1, :], int_res2["γtotres"][2, 1, :], int_res3["γtotres"][2, 1, :], int_res4["γtotres"][2, 1, :]], [int_res1["φres"], int_res2["φres"], int_res3["φres"], int_res4["φres"]],
 label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\phi$", ylims=(0, α_u), annotations=(0.01, 0.55, L"(c)"))
p4 = plot([int_res1["γtotres"][2, 1, :], int_res2["γtotres"][2, 1, :], int_res3["γtotres"][2, 1, :], int_res4["γtotres"][2, 1, :]], [int_res1["χres"], int_res2["χres"], int_res3["χres"], int_res4["χres"]],
 label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\chi$", ylims=(0, 1), annotations=(0.01, 0.92, L"(d)"))
p5 = plot([int_res1["γtotres"][2, 1, :], int_res2["γtotres"][2, 1, :], int_res3["γtotres"][2, 1, :], int_res4["γtotres"][2, 1, :]], [int_res1["qres"], int_res2["qres"], int_res3["qres"], int_res4["qres"]],
 label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"q \quad (MPa)", ylims=(0, 325), annotations=(0.01, 305, L"(e)"))
p6 = plot([int_res1["pres"], int_res2["pres"], int_res3["pres"], int_res4["pres"]], [int_res1["qres"], int_res2["qres"], int_res3["qres"], int_res4["qres"]],
 xlabel=L"p \quad (MPa)", label="", xlims=(0, 200), ylabel=L"q \quad (MPa)", ylims=(0, 300), annotations=(10, 280, L"(f)"))
p7 = plot([int_res1["γtotres"][2, 1, opt_res1["loc_truth_res"]], int_res2["γtotres"][2, 1, opt_res2["loc_truth_res"]], int_res3["γtotres"][2, 1, opt_res3["loc_truth_res"]], int_res4["γtotres"][2, 1, opt_res4["loc_truth_res"]]], [one_truth1, one_truth2, one_truth3, one_truth4],
 label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$n_{1}$", ylims=(0, 1), annotations=(0.01, 0.92, L"(g)"))
p8 = plot([int_res1["γtotres"][2, 1, opt_res1["loc_truth_res"]], int_res2["γtotres"][2, 1, opt_res2["loc_truth_res"]], int_res3["γtotres"][2, 1, opt_res3["loc_truth_res"]], int_res4["γtotres"][2, 1, opt_res4["loc_truth_res"]]],
 [opt_res1["nΛres"][opt_res1["loc_truth_res"]]/dmax, opt_res2["nΛres"][opt_res2["loc_truth_res"]]/dmax, opt_res3["nΛres"][opt_res3["loc_truth_res"]]/dmax, opt_res4["nΛres"][opt_res4["loc_truth_res"]]/dmax],
 label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\Lambda_{Max}/d_{Max}$", ylims=(0, 2000), annotations=(0.01, 1850, L"(h)"))

plot(p1, p2, p3, p4, p5, p6, p7, p8, layout = (4, 2))

# Save it
savefig(save_filename)
