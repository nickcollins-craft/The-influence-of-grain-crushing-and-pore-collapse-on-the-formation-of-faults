#= This is a code to plot the outputs of the constant confining stress integrations and save the figure for sensitivity on the χ variable which indicates
relative density =#

using FileIO
using Plots
using LaTeXStrings

load_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/constant_confining_stress_shear/"
load_filename_chi_0_0 = load_folder * "chi_0.0/integration_results.jld2"
load_filename_calibrated = load_folder * "calibrated/integration_results.jld2"
load_filename_chi_1_0 = load_folder * "chi_1.0/integration_results.jld2"

save_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Images/Constant_confining_stress/chi_sensitivity/nonlinear/"
save_filename = save_folder * "chi_sensitivity_nonlinear_constant_confining_stress_shear_integration_version_1.png"

int_res_0_0 = load(load_filename_chi_0_0)
int_res_calibrated = load(load_filename_calibrated)
int_res_1_0 = load(load_filename_chi_1_0)

gr()
default(size=(1000, 650), tickfont=11, guidefont=11, legendfontsize=12, left_margin=2Plots.mm, top_margin=7Plots.mm, bottom_margin=1.5Plots.mm, dpi=300)
custom_palette = palette(:plasma, 5)
Plots.font("serif")
annotations_x_factor = 0.09
anotations_y_factor = 0.95

p1 = plot([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]],
    [int_res_0_0["Bres"], int_res_calibrated["Bres"], int_res_1_0["Bres"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]),
    ylabel=L"$B$", ylims=(0, 0.7), yticks=([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], [L"0.0", L"0.1", L"0.2", L"0.3", L"0.4", L"0.5", L"0.6", L"0.7"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p1)[2], anotations_y_factor*ylims(p1)[2], L"(a)"))

p2 = plot([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]], 
    [int_res_0_0["τres"][2, 1, :], int_res_calibrated["τres"][2, 1, :], int_res_1_0["τres"][2, 1, :]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]), 
    ylabel=L"$\tau_{11} \quad (\textrm{MPa})$", ylims=(0, 150), yticks=([0, 25, 50, 75, 100, 125, 150], [L"0", L"25", L"50", L"75", L"100", L"125", L"150"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p2)[2], anotations_y_factor*ylims(p2)[2], L"(b)"))

p3 = plot([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]], 
    [int_res_0_0["φres"], int_res_calibrated["φres"], int_res_1_0["φres"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]), 
    ylabel=L"$\phi$", ylims=(0, 0.7), yticks=([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], [L"0.0", L"0.1", L"0.2", L"0.3", L"0.4", L"0.5", L"0.6"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p3)[2], anotations_y_factor*ylims(p3)[2], L"(c)"))

p4 = plot([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]],
    [int_res_0_0["χres"], int_res_calibrated["χres"], int_res_1_0["χres"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]),
    ylabel=L"$\chi$", ylims=(0, 1.15), yticks=([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], [L"0.0", L"0.2", L"0.4", L"0.6", L"0.8", L"1.0"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p4)[2], anotations_y_factor*ylims(p4)[2], L"(d)"))

p5 = plot([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]], 
    [int_res_0_0["qres"], int_res_calibrated["qres"], int_res_1_0["qres"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{11}$", xlims=(0.0, 0.375), xticks=([0.0, 0.1, 0.2, 0.3], [L"0.0", L"0.1", L"0.2", L"0.3"]),
    ylabel=L"q \quad (\textrm{MPa})", ylims=(0, 250), yticks=([0, 50, 100, 150, 200, 250], [L"0", L"50", L"100", L"150", L"200", L"250"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p5)[2], anotations_y_factor*ylims(p5)[2], L"(e)"))

p6 = plot([int_res_0_0["pres"], int_res_calibrated["pres"], int_res_1_0["pres"]],
    [int_res_0_0["qres"], int_res_calibrated["qres"], int_res_1_0["qres"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"p \quad (\textrm{MPa})", xlims=(0, 175), xticks=([0, 25, 50, 75, 100, 125, 150], [L"0", L"25", L"50", L"75", L"100", L"125", L"150"]),
    ylabel=L"q \quad (\textrm{MPa})", ylims=(0, 250), yticks=([0, 50, 100, 150, 200, 250], [L"0", L"50", L"100", L"150", L"200", L"250"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p6)[2], anotations_y_factor*ylims(p6)[2], L"(f)"))

plot(p1, p2, p3, p4, p5, p6, layout = (2, 3))
plot!([int_res_0_0["γtotres"][2, 1, :], int_res_calibrated["γtotres"][2, 1, :], int_res_1_0["γtotres"][2, 1, :]],
    [int_res_0_0["τres"][2, 1, :], int_res_calibrated["τres"][2, 1, :], int_res_1_0["τres"][2, 1, :]],
    inset=(2, bbox(0.33, -0.4, 0.4, 0.4)), xlims=(-0.02, 0.01), ylims=(-0.02, -0.01),
    palette=custom_palette, background_color=:transparent, subplot=7, framestyle=:none,
    label=[L" $\chi=0.0$   " L" $\chi=0.5$   " L" $\chi=1.0$   "], legend_column=3, legend=:bottom, foreground_color_legend=nothing)
  
# Save it
savefig(save_filename)
