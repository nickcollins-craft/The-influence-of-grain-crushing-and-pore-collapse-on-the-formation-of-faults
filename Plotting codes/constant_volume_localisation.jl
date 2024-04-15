#= This is a code to compare the localisation wavelengths of the constant volume integrations comparing between the original model, the linear model and the nonlinear model =#

using FileIO
using Plots
using LaTeXStrings
using Printf

# Set the p_frac val we consider
p_frac_val = 0.3

load_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/constant_volume_shear/"
shared_tag_integration = "/calibrated_p_frac_" * @sprintf("%.1f", p_frac) * "/integration_results.jld2"
shared_tag_localisation = "/calibrated_p_frac_" * @sprintf("%.1f", p_frac) * "/Lambda_n_results.jld2"
original_integration = load_folder * "original" * shared_tag_integration
linear_integration = load_folder * "linear" * shared_tag_integration
nonlinear_integration = load_folder * "nonlinear" * shared_tag_integration
original_localisation = load_folder * "original" * shared_tag_localisation
linear_localisation = load_folder * "linear" * shared_tag_localisation
nonlinear_localisation = load_folder * "nonlinear" * shared_tag_localisation

figure_save_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Images/constant_volume/"
save_filename = figure_save_folder * "constant_volume_p_frac_" * @sprintf("%.1f", p_frac) * "_localisation_comparison_version_1.pdf"

gr()
default(size=(1000, 650), tickfont=11, guidefont=11, legendfontsize=12, left_margin=2Plots.mm, top_margin=7Plots.mm, bottom_margin=1.5Plots.mm, dpi=300)
custom_palette = palette(:plasma, 5)
Plots.font("serif")
annotations_x_factor = 0.09
anotations_y_factor = 0.95

p1 = plot([original_integration["γtotres"][1, 2, original_localisation["loc_truth_res"]], linear_integration["γtotres"][1, 2, linear_localisation["loc_truth_res"]], nonlinear_integration["γtotres"][1, 2, nonlinear_localisation["loc_truth_res"]]],
    [original_localisation["Λ_n_res"][1, original_localisation["loc_truth_res"]], linear_localisation["Λ_n_res"][1, linear_localisation["loc_truth_res"]], nonlinear_localisation["Λ_n_res"][1, nonlinear_localisation["loc_truth_res"]]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{12}$", xlims=(0.0, 0.2), xticks=([0.0, 0.05, 0.1, 0.15, 0.2], [L"0.0", L"0.05", L"0.1", L"0.15", L"0.2"]),
    ylabel=L"$\Lambda$ (mm)", ylims=(0, 200), #yticks=([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], [L"0.0", L"0.1", L"0.2", L"0.3", L"0.4", L"0.5", L"0.6"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p1)[2], anotations_y_factor*ylims(p1)[2], L"(a)"))

p2 = plot([original_integration["γtotres"][1, 2, original_localisation["loc_truth_res"]], linear_integration["γtotres"][1, 2, linear_localisation["loc_truth_res"]], nonlinear_integration["γtotres"][1, 2, nonlinear_localisation["loc_truth_res"]]],
[original_localisation["Λ_n_res"][2, original_localisation["loc_truth_res"]], linear_localisation["Λ_n_res"][2, linear_localisation["loc_truth_res"]], nonlinear_localisation["Λ_n_res"][2, nonlinear_localisation["loc_truth_res"]]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{12}$", xlims=(0.0, 0.2),  xticks=([0.0, 0.05, 0.1, 0.15, 0.2], [L"0.0", L"0.05", L"0.1", L"0.15", L"0.2"]),
    ylabel=L"$n_{1}$$", ylims=(0, 1.05), yticks=([0, 0.2, 0.4, 0.6, 0.8, 1.0], [L"0", L"0.2", L"0.4", L"0.6", L"0.8", L"1.0"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p2)[2], anotations_y_factor*ylims(p2)[2], L"(b)"))

p3 = plot([original_integration["γtotres"][1, 2, :], linear_integration["γtotres"][1, 2, :], nonlinear_integration["γtotres"][1, 2, :]],
[original_localisation["real_part_res"], linear_localisation["real_part_res"], nonlinear_localisation["real_part_res"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{12}$", xlims=(0.0, 0.2), xticks=([0.0, 0.05, 0.1, 0.15, 0.2], [L"0.0", L"0.05", L"0.1", L"0.15", L"0.2"]),
    ylabel=L"$\Re(\beta)$", #ylims=(0, 0.7), yticks=([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], [L"0.0", L"0.1", L"0.2", L"0.3", L"0.4", L"0.5", L"0.6"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p3)[2], anotations_y_factor*ylims(p3)[2], L"(c)"))

p4 = plot([original_integration["γtotres"][1, 2, :], linear_integration["γtotres"][1, 2, :], nonlinear_integration["γtotres"][1, 2, :]],
[original_localisation["imaginary_part_res"], linear_localisation["imaginary_part_res"], nonlinear_localisation["imaginary_part_res"]],
    palette = custom_palette, minorgrid=true, gridalpha=0.0, minorgridalpha=0.0,
    xlabel=L"$\Delta\gamma_{12}$", xlims=(0.0, 0.2), xticks=([0.0, 0.05, 0.1, 0.15, 0.2], [L"0.0", L"0.05", L"0.1", L"0.15", L"0.2"]),
    ylabel=L"$\Im(\beta)$", #ylims=(0, 1.15), yticks=([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], [L"0.0", L"0.2", L"0.4", L"0.6", L"0.8", L"1.0"]),
    label="", linestyle=:solid, linewidth=2)
    plot!(annotations=(annotations_x_factor*xlims(p4)[2], anotations_y_factor*ylims(p4)[2], L"(d)"))

plot(p1, p2, p3, p4, layout = (2, 2))
  
# Save it
#savefig(save_filename)
