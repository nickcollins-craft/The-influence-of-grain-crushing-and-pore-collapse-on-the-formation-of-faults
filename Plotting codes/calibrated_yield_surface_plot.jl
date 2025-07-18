#= This is a code to compare the localisation wavelengths of the constant volume integrations comparing between the original model, the linear model and the nonlinear model =#

using FileIO
using PyPlot
using LaTeXStrings
using JLD2
using Statistics
using CSV
using DataFrames


# Determine what we want to save the figure as
figure_folder = "../Images/concept/"
figure_filename = figure_folder * "calibrated_yield_surface.pdf"
# Get the yield surface data
load_data_file = "../Data/concepts/calibration_yield_surface/yield_surface_points.jld2"
yield_surface_points = load(load_data_file)
p_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 1]
q_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 2]
# Get the yield surface data for the original calibration
load_data_file_original = "../Data/concepts/original_calibration_yield_surface/yield_surface_points.jld2"
yield_surface_points_original = load(load_data_file_original)
p_vals_original = yield_surface_points_original["yield_surface_points"][1, :, 1]
q_vals_original = yield_surface_points_original["yield_surface_points"][1, :, 2]

# Specify the experimental data from Baud et al. (2006), excepting the last point
p_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394]
q_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_Klein = (σ_1_vec + 2*σ_3_vec)/3
q_Klein = σ_1_vec - σ_3_vec

# Load the data from Klein et al. (2001) and process it
data = CSV.read("/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/experimental/Klein_et_al_Fig_5_C_dash_and_C_star_and_P_star.csv", DataFrame)
p_data = collect(data[:, 1])
q_data = collect(data[:, 2])

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(width_in_inches, 0.6*0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.92

# Plot the data points and the yield surface
ax0 = plt.subplot(121)
ax0.scatter(p_Baud, q_Baud, marker="o", color=colour_map(colour_vec[1]), label=L"\textrm{Baud et al. (2006)}")
ax0.scatter(p_Klein, q_Klein, marker="X", color=colour_map(colour_vec[1]), label=L"\textrm{Klein \& Reuschlé (2003)}")
ax0.scatter(p_data, q_data, marker="s", color=colour_map(colour_vec[1]), label=L"\textrm{Klein et al. (2001)}")
ax0.plot(p_vals, q_vals, color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"\textrm{Calibrated yield surface}")
ax0.set_xlim(0, 450)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0, 275)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Plot the original yield surface
ax1 = plt.subplot(122)
ax1.scatter(p_Baud, q_Baud, marker="o", color=colour_map(colour_vec[1]))
ax1.scatter(p_Klein, q_Klein, marker="X", color=colour_map(colour_vec[1]))
ax1.scatter(p_data, q_data, marker="s", color=colour_map(colour_vec[1]))
ax1.plot(p_vals_original, q_vals_original, color=colour_map(colour_vec[2]), linestyle=line_split[2])
ax1.set_xlim(0, 450)
ax1.set_xlabel(L"$p$ (MPa)")
ax1.set_ylim(0, 310)
ax1.set_ylabel(L"$q$ (MPa)")
ax1.minorticks_on()
ax1.text(text_x_pos, text_y_pos, L"$(b)$", transform=ax1.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Add a legend
fig.subplots_adjust(top=0.8)
fig.legend(loc=9, ncol=2, borderaxespad=0.)

# Save it
#plt.savefig(figure_filename)