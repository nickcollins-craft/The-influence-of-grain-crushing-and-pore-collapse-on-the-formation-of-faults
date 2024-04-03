#= This is just a code to check that the files that I create for Zenodo are working. =#
using Plots
using LaTeXStrings
using FileIO

# Get the material parameters
include("CBM_new_material_parameters.jl")

# Create the time vector
time_vec = range(0, tmax, step=h_step)

# Load the data
load_folder = "/home/ncollins/julia_constitutive_model_integration/replication/hyperplastic_constant_confining_stress/"
load_results = load(load_folder * "hyperplastic_constant_confining_stress_integration_results.jld2")
τres = load_results["τres"]
pres = load_results["pres"]
qres = load_results["qres"]
Bres = load_results["Bres"]
yres = load_results["yres"]
λres = load_results["λres"]
γeres = load_results["γeres"]
# Load the localisation data
load_localisation = load(load_folder * "hyperplastic_constant_confining_stress_localisation_results.jld2")
Λres = load_localisation["Λres"]
localisation_truth = load_localisation["loc_truth_res"]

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
p8 = plot(time_vec[localisation_truth], Λres[localisation_truth], xlabel=L"$t$", ylabel=L"$\Lambda$", label="", xlims=(0, tmax))

plot(p1, p2, p3, p4, p5, p6, p7, p8, layout = (4, 2))