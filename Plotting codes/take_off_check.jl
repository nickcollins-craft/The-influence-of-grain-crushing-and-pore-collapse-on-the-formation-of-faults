using FileIO
using PyPlot
using LaTeXStrings


# Give the name of the file to save the figure as
#figure_folder = "/home/ncollins/Desktop/"#"../Images/sensitivity_analysis/"
#figure_filename = figure_folder * "spatio_temporal_constant_confining_stress.pdf"

# Specify where the data is loaded from
load_folder = "/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"
#load_folder = "/scratch/ncc/data/CBM/FEM/constant_confining_stress/calibrated_200_elements_with_elasticity/"
shared_posttag = "processed_file.jld2"

# Load the results of the new model
fem_result = load(load_folder * shared_posttag)

# Get the data that we want to plot
λ = fem_result["λ"]
γ_p_bar = fem_result["γ_p_bar"]
time_vec = fem_result["time_vec"]

γ_p_dot = zeros(size(γ_p_bar))
γ_p_dot_max = zeros(size(γ_p_bar)[3])
λ_max = zeros(size(γ_p_bar)[3])
time_steps = size(γ_p_bar, 3)
number_of_elements = size(γ_p_bar, 2)
for t in 1:time_steps
    for i in 1:number_of_elements
        γ_p_dot[:, i, t] = abs.(λ[i, t]*γ_p_bar[:, i, t])
    end
    γ_p_dot_max[t] = maximum(γ_p_dot[4, :, t])
    λ_max[t] = maximum(λ[:, t])
end


# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.5*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.915

# Plot B
ax0 = plt.subplot(121)
ax0.plot(time_vec, γ_p_dot_max, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax0.set_xlim(0, time_vec[end])
ax0.set_xlabel(L"$t$ (s)")
ax0.set_ylim(0, 3.5)
ax0.set_ylabel(L"$\max(\dot{\gamma}_{21}^{p})$ (s)$^{-1}$")
ax0.minorticks_on()

ax1 = plt.subplot(122)
ax1.plot(time_vec, λ_max, color=colour_map(colour_vec[1]), linestyle=line_split[1])
ax1.set_xlim(0, time_vec[end])
ax1.set_xlabel(L"$t$ (s)")
ax1.set_ylim(-10, 350)
ax1.set_ylabel(L"$\max(\lambda)$ (s)$^{-1}$")
ax1.minorticks_on()

plt.tight_layout()

plt.show()