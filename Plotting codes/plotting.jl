#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure so that we can get around GR not working in the
console =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")

save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Constant_volume/Calibrated/Linear/"
save_filename = save_folder * "integration_results.jld2"
save_filenameΛ = save_folder * "optimisation_results.jld2"

int_res = load(save_filename)
opt_res = load(save_filenameΛ)

gr()
default(size=(850, 1000), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(int_res["γtotres"][2, 1, :],  int_res["Bres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$B$", ylims=(0, 1))
p2 = plot(int_res["γtotres"][2, 1, :], [int_res["τres"][1, 1, :], int_res["τres"][2, 1, :]], xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\tau\quad\textrm{(MPa)}$", ylims=(0, 350), label="")#[L"$\tau_{11}$" L"$\tau_{21}$"], legend=:top)
p3 = plot(int_res["γtotres"][2, 1, :], int_res["φres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\phi$", ylims=(0, α_u))
p4 = plot(int_res["γtotres"][2, 1, :], int_res["χres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\chi$", ylims=(0, 1))
p5 = plot(int_res["γtotres"][2, 1, :], int_res["qres"], label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$q\quad\textrm{(MPa)}$", ylims=(0, 300))
p6 = plot(int_res["pres"], int_res["qres"], xlabel=L"$p\quad\textrm{(MPa)}$", label="", xlims=(75, 200), ylabel=L"$q\quad\textrm{(MPa)}$", ylims=(100, 300))
p7 = plot(int_res["γtotres"][2, 1, :], ones(Float64, (81)), label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$n_{1}$", ylims=(0, 1))
p8 = plot(int_res["γtotres"][2, 1, :], opt_res["nΛres"]/dmax, label="", xlabel=L"$\gamma_{21}$", xlims=(0.0, 0.2), ylabel=L"$\Lambda_{Max}/d_{Max}$", ylims=(0, 150))

plot(p1, p2, p3, p4, p5, p6, p7,p8, layout = (4, 2))#, legend=false)

# Save it
#savefig("./constant_confining_stress_initial_results.pdf")
