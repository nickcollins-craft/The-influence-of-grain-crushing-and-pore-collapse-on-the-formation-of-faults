#= This is just a code to check that the files that I create for Zenodo are working. =#
using Plots
using LaTeXStrings
using FileIO

# Get the material parameters
include("nonlinear_porosity_material_parameters.jl")

# Create the time vector
time_vec = range(0, tmax, step=h_step)

# Load the data
load_folder = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/constant_volume_shear/experiment/"
load_results = load(load_folder * "nonlinear_porosity_integration_results.jld2")
τres = load_results["τres"]
pres = load_results["pres"]
qres = load_results["qres"]
Bres = load_results["Bres"]
yres = load_results["yres"]
λres = load_results["λres"]
γeres = load_results["γeres"]
# Load the localisation data
load_localisation = load(load_folder * "Lambda_n_results.jld2")
Λ_n_res = load_localisation["Λ_n_res"]
localisation_truth = load_localisation["loc_truth_res"]
real_part_res = load_localisation["real_part_res"]
imaginary_part_res = load_localisation["imaginary_part_res"]

# Now plot them
gr()
default(size=(1500, 1200), tickfont=10, guidefont=10, legendfontsize=10, left_margin=2Plots.mm)
Plots.font("serif")
p1 = plot(time_vec,  [τres[1, 1, :], τres[1, 2, :], τres[2, 2, :], τres[3, 3, :]], label="", xlabel=L"$t$", ylabel=L"$\tau$")
p2 = plot(time_vec, pres, xlabel=L"$t$", ylabel=L"$p$", label="")
p3 = plot(time_vec, qres, xlabel=L"$t$", ylabel=L"$q$", label="")
p4 = plot(pres, qres, xlabel=L"$p$", ylabel=L"$q$", label="")
p5 = plot(time_vec, Bres, xlabel=L"$t$", ylabel=L"$B$", label="")
p6 = plot(time_vec, yres, xlabel=L"$t$", ylabel=L"$y$", label="")
p7 = plot(time_vec, λres, xlabel=L"$t$", ylabel=L"$\lambda$",label="")
p8 = plot(time_vec[localisation_truth], Λ_n_res[1, localisation_truth], xlabel=L"$t$", ylabel=L"$\Lambda$", label="", xlims=(0, tmax))
p9 = plot(time_vec[localisation_truth], Λ_n_res[2, localisation_truth], xlabel=L"$t$", ylabel=L"$\n_{1}$", label="", xlims=(0, tmax), ylims = (-0.05, 1.05))
p10 = plot(time_vec[localisation_truth], Λ_n_res[3, localisation_truth], xlabel=L"$t$", ylabel=L"$\n_{2}$", label="", xlims=(0, tmax), ylims = (-1.05, 1.05))
p11 = plot(time_vec, real_part_res, xlabel=L"$t$", ylabel=L"$\Re(\beta)$", label="", xlims=(0, tmax))
p12 = plot(time_vec, imaginary_part_res, xlabel=L"$t$", ylabel=L"$\Im(\beta)$", label="", xlims=(0, tmax))

plot(p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12, layout = (6, 2))