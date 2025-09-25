#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot the definition of breakage with respect to the grain size distributions. =#
using PyPlot
using LaTeXStrings


# Define the ultimate GSD
function ultimate_GSD(dmin, dmax, alpha, x)
    gu_x = (3 - alpha)*((x^(2 - alpha))/((dmax^(3 - alpha)) - (dmin^(3 - alpha))))
    return gu_x
end


# Define the current GSD as a function of B, ignoring the Heaviside component for plotting purposes
function current_distribution_func(dmin, dmax, alpha, x, B)
    g_x = B*ultimate_GSD(dmin, dmax, alpha, x)
    return g_x
end


# Set the save file name
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "concept")
if !isdir(figure_dir)
    mkpath(figure_dir)
end
save_file = joinpath(figure_dir, "breakage_definition.pdf")
# Set material parameters
dmin = 0.001
dmax = 1
alpha = 2.6

# Get the ultimate distribution
grain_sizes = collect(dmin:dmin:dmax)
ultimate_distribution = [ultimate_GSD(dmin, dmax, alpha, x) for x in grain_sizes]
passing_fraction = cumsum(ultimate_distribution .* dmin)
passing_fraction = vcat([0], passing_fraction)

# Get the current distribution (this is ad-hoc to look aesthetically pleasing, it doesn't correspond to anything calculated with breakage mechanics)
current_distribution = [ultimate_GSD(dmin, dmax, alpha - 0.4, x) for x in grain_sizes]
current_passing_fraction = cumsum(current_distribution .* dmin)
current_passing_fraction = vcat([0], current_passing_fraction)

# Get the true current distribution calculated with breakage mechanics with respect to the universal initial distribution
true_current_distribution = [current_distribution_func(dmin, dmax, alpha, x, 0.6) for x in grain_sizes]
true_current_passing_fraction = cumsum(true_current_distribution .* dmin)
true_current_passing_fraction = vcat([0], true_current_passing_fraction)

# Plot the distributions
# Set the size
width_in_inches = (8.27 - 2*1.5/2.54)/2
fig, axes = subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
rc("text", usetex=true)
rc("font", family="serif")
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 6)
line_split = ["-", "--", "-.", ":"]

# Draw the initial curve, the ultimate curve and the current curve for the ad-hoc current curve
ax0 = subplot(111)
axvline(x=1, ymin=0, ymax=1, color=colour_map(colour_vec[3]), linestyle=line_split[1], linewidth=3, label=L"\hat{F}_{0}(w)")
plot(grain_sizes, passing_fraction[2:end], color=colour_map(colour_vec[2]), linestyle=line_split[3], linewidth=2, label=L"\hat{F}_{u}(w)")
plot(grain_sizes, current_passing_fraction[2:end], color=colour_map(colour_vec[1]), linestyle=line_split[2], linewidth=2, label=L"\hat{F}(w, B)")
fill_between(grain_sizes, current_passing_fraction[2:end], color=colour_map(colour_vec[1]), alpha=0.7, label=L"B_{t}")
fill_between(grain_sizes, passing_fraction[2:end], color=colour_map(colour_vec[2]), alpha=0.5, label=L"B_{p}")
xscale("log")
xlim(0.001, 1)
ylim(0, 1)
xlabel(L"\textrm{Grain size }$w$\textrm{ (log scale)}", fontsize=10)
ylabel(L"\textrm{Fraction finer}", fontsize=10)
yticks(fontsize=10)
xticks([0.001, 1], [L"d_{\textrm{min}}", L"d_{\textrm{Max}}"], fontsize=10)
minorticks_off()
legend(fontsize=10)
text(0.025, 0.7, L"B=B_{t}/B_{p}", fontsize=10)
tight_layout()

# Save the figure
savefig(save_file)
