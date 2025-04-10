#= This is a code to compare the localisation wavelengths of the constant volume integrations comparing between the original model, the linear model and the nonlinear model =#

using FileIO
using PyPlot
using LaTeXStrings
using JLD2


# Determine what we want to save the figure as
figure_folder = "../Images/concept/"
figure_filename = figure_folder * "calibrated_yield_surface.pdf"
# Get the yield surface data
load_data_file = "../Data/concepts/calibration_yield_surface/experimenting_on_yield_surface_yield_surface_points.jld2"
yield_surface_points = load(load_data_file)
p_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 5]
q_vals = yield_surface_points["yield_surface_points"][1, 1, 1, :, 6]

# Specify the experimental data from Baud et al. (2006)
p_Baud = [111; 138; 165; 195; 227; 253; 280; 314; 358; 394; 420]
q_Baud = [181; 203; 224; 225; 228; 216; 210; 193; 170; 129; 0]
# Specify the pairs of σ_3 and σ_1 given in Klein & Reuschlé (2003) for Bentheim sandstone at "onset of dilatancy" then process them to get p and q
σ_3_vec = [0; 5; 10; 10; 15; 20; 25; 30; 30; 35]
σ_1_vec = [32; 45; 60; 52; 79; 95; 118; 130; 132; 150]
p_Klein = (σ_1_vec + 2*σ_3_vec)/3
q_Klein = σ_1_vec - σ_3_vec
# Now take the (large) sets of data from Reviron et al. (2009) for the same sandstone at "onset of dilatancy"
p_Reviron = [2; 2; 2; 2; 2; 2; 10; 10; 10; 10; 10; 10; 20; 20; 20; 20; 20; 20; 30; 30; 30; 30; 30; 30; 40; 40; 40; 40; 40; 40; 50; 50; 50; 50; 50; 50]
q_Reviron = [26; 24; 28; 26; 29; 27; 42; 43; 44; 40; 49; 45; 69; 66; 68; 66; 79; 64; 100; 105; 97; 100; 93; 90; 141; 132; 124; 133; 125; 126; 157; 150; 153; 152; 155; 146]

# Plot the results
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
colour_map = get_cmap("viridis")
colour_vec = LinRange(0, 1, 5)
line_split = ["-", "--", "-.", ":", "-", "--"]
# TeX the written elements so that it looks good
plt.rc("text", usetex=true)
plt.rc("font", family="serif")

# Set the text position
text_x_pos = 0.0075
text_y_pos = 0.93

# Plot the data points and the yield surface
ax0 = plt.subplot(111)
ax0.scatter(p_Baud, q_Baud, marker="o", color=colour_map(colour_vec[1]), label=L"\textrm{Baud et al. (2006)}")
ax0.scatter(p_Klein, q_Klein, marker="X", color=colour_map(colour_vec[1]), label=L"\textrm{Klein \& Reuschlé (2003)}")
ax0.scatter(p_Reviron, q_Reviron, marker="^", color=colour_map(colour_vec[1]), label=L"\textrm{Reviron et al. (2009)}")
ax0.plot(p_vals, q_vals, color=colour_map(colour_vec[2]), linestyle=line_split[2], label=L"\textrm{Calibrated yield surface}")
#ax0.set_xlim(-50, 450)
ax0.set_xlabel(L"$p$ (MPa)")
ax0.set_ylim(0, 250)
ax0.set_ylabel(L"$q$ (MPa)")
ax0.minorticks_on()
#ax0.legend(loc="lower center", fontsize=10)
ax0.text(text_x_pos, text_y_pos, L"$(a)$", transform=ax0.transAxes, fontsize=10)

# Tighten the layout
plt.tight_layout()

# Save it
#plt.savefig(figure_filename)