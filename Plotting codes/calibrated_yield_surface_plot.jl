#= This is a code to compare the localisation wavelengths of the constant volume integrations comparing between the original model, the linear model and the nonlinear model =#

using FileIO
using PyPlot
using LaTeXStrings
using JLD2


# Get the yield surface data
load_data_file = "../Data/concepts/calibration_yield_surface/yield_surface_points.jld2"
yield_surface_points = load(load_data_file)
#println("yield_surface_points[\"p\"] = ", yield_surface_points["p"])
#println("load_data[\"q\"] = ", load_data["q"])
println("p_vals = ", yield_surface_points["yield_surface_points"][1, 1, 1, :, 1])
readline()

# Specify the experimental data from Baud et al. (2006)
p_vec = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394; 420]
q_vec = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129; 0]

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/2
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.91

# Plot the data points and the yield surface
ax0 = plt.subplot(221)
ax0.scatter(p_vec, q_vec, color=colour_map(colour_vec[1]), label=L"Experimental data points")
ax0.plot(load_data["p"], load_data["q"], color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"Calibrated yield surface")
#ax0.set_xlim(0.0, 0.06)
ax0.set_xlabel(L"$p$ (MPa)")
#ax0.set_ylim(0, 100)
ax0.set_ylabel(L"$\Lambda/d_{Max}$ (mm)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()