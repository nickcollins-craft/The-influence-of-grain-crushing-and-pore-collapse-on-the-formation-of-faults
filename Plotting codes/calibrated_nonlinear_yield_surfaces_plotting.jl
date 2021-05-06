#= This is a code to plot the yield surfaces for isotropic cofinement plus shear
using the calibrated values =#

using FileIO
#using PyPlot
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")
include("dilation_model_functions.jl")

# Specify the file to load from
load_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Constant_volume/Calibrated/Nonlinear/"
load_filename = load_folder * "new_yield_surfaces.jld2"

# Specify the file to save to
image_save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Images/Constant_volume/Calibrated/Nonlinear/"
image_save_filename = image_save_folder * "calibrated_nonlinear_yield_surfaces_version_1.pdf"

# Load the data
y_s_res = load(load_filename)

#= We need to create p and q values corresponding to the state variables that we
have in the save files =#
function pq_bif_func(B_vec, χ_vec, yield_vals)#, loc_vals)
    p_yield = zeros(Float64, (size(yield_vals)[1], size(yield_vals)[2], size(yield_vals)[3]))
    q_yield = zeros(Float64, (size(yield_vals)[1], size(yield_vals)[2], size(yield_vals)[3]))
    p_loc = zeros(Float64, (size(yield_vals)[1], size(yield_vals)[2], size(yield_vals)[3]))
    q_loc = zeros(Float64, (size(yield_vals)[1], size(yield_vals)[2], size(yield_vals)[3]))
    for B_index in 1:size(B_vec)[1]
        for χ_index in 1:size(χ_vec)[1]
            for point_index in 1:size(yield_vals)[3]
                B_val = B_vec[B_index]
                φ = φmax(B_val) - χ_vec[χ_index]*(φmax(B_val) - φmin(B_val))
                γ11 = yield_vals[B_index, χ_index, point_index, 1]
                γ21 = yield_vals[B_index, χ_index, point_index, 2]
                κ_e = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
                p_yield[B_index, χ_index, point_index] = p(B_val, φ, γ_func21(γ11, γ21), κ_e)
                q_yield[B_index, χ_index, point_index] = q(B_val, φ, γ_func21(γ11, γ21), κ_e)
                if y_s_res["loc_truth_res"][B_index, χ_index, point_index]
                    p_loc[B_index, χ_index, point_index] = p_yield[B_index, χ_index, point_index]
                    q_loc[B_index, χ_index, point_index] = q_yield[B_index, χ_index, point_index]
                else
                    p_loc[B_index, χ_index, point_index] = NaN
                    q_loc[B_index, χ_index, point_index] = NaN
                end
            end
        end
    end
    return p_yield, q_yield, p_loc, q_loc
end


B_vec = vec([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
χ_vec = vec([0.0, 0.33, 0.67, 1.0])
p_yield, q_yield, p_loc, q_loc = pq_bif_func(B_vec, χ_vec, y_s_res["yield_vals"])

# Plot it up
gr()
default(size=(800, 600), tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")

p1 = plot([p_yield[1, 1, :],  p_yield[2, 1, :],  p_yield[3, 1, :],  p_yield[4, 1, :],  p_yield[5, 1, :],  p_yield[6, 1, :],  p_yield[7, 1, :],  p_yield[8, 1, :],  p_yield[9, 1, :],
 p_loc[1, 1, :],  p_loc[2, 1, :],  p_loc[3, 1, :],  p_loc[4, 1, :],  p_loc[5, 1, :],  p_loc[6, 1, :],  p_loc[7, 1, :],  p_loc[8, 1, :],  p_loc[9, 1, :]],
 [q_yield[1, 1, :], q_yield[2, 1, :], q_yield[3, 1, :], q_yield[4, 1, :], q_yield[5, 1, :], q_yield[6, 1, :], q_yield[7, 1, :], q_yield[8, 1, :], q_yield[9, 1, :],
 q_loc[1, 1, :], q_loc[2, 1, :], q_loc[3, 1, :], q_loc[4, 1, :], q_loc[5, 1, :], q_loc[6, 1, :], q_loc[7, 1, :], q_loc[8, 1, :], q_loc[9, 1, :]],
 color=[:blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :black, :black, :black, :black, :black, :black, :black, :black, :black],
 linestyle=[:solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash],
 linewidth=[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2],
 label="", title=L"$\chi=0.0$", xlabel=L"p \quad (MPa)", xlims=(0.0, 500), ylabel=L"q \quad (MPa)", ylims=(0, 400))
p2 = plot([p_yield[1, 2, :],  p_yield[2, 2, :],  p_yield[3, 2, :],  p_yield[4, 2, :],  p_yield[5, 2, :],  p_yield[6, 2, :],  p_yield[7, 2, :],  p_yield[8, 2, :],  p_yield[9, 2, :],
 p_loc[1, 2, :],  p_loc[2, 2, :],  p_loc[3, 2, :],  p_loc[4, 2, :],  p_loc[5, 2, :],  p_loc[6, 2, :],  p_loc[7, 2, :],  p_loc[8, 2, :],  p_loc[9, 2, :]],
 [q_yield[1, 2, :], q_yield[2, 2, :], q_yield[3, 2, :], q_yield[4, 2, :], q_yield[5, 2, :], q_yield[6, 2, :], q_yield[7, 2, :], q_yield[8, 2, :], q_yield[9, 2, :],
 q_loc[1, 2, :], q_loc[2, 2, :], q_loc[3, 2, :], q_loc[4, 2, :], q_loc[5, 2, :], q_loc[6, 2, :], q_loc[7, 2, :], q_loc[8, 2, :], q_loc[9, 2, :]],
 color=[:blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :black, :black, :black, :black, :black, :black, :black, :black, :black],
 linestyle=[:solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash],
 linewidth=[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2],
 label="", title=L"$\chi=0.33$", xlabel=L"p \quad (MPa)", xlims=(0.0, 500), ylabel=L"q \quad (MPa)", ylims=(0, 400))
p3 = plot([p_yield[1, 3, :],  p_yield[2, 3, :],  p_yield[3, 3, :],  p_yield[4, 3, :],  p_yield[5, 3, :],  p_yield[6, 3, :],  p_yield[7, 3, :],  p_yield[8, 3, :],  p_yield[9, 3, :],
 p_loc[1, 3, :],  p_loc[2, 3, :],  p_loc[3, 3, :],  p_loc[4, 3, :],  p_loc[5, 3, :],  p_loc[6, 3, :],  p_loc[7, 3, :],  p_loc[8, 3, :],  p_loc[9, 3, :]],
 [q_yield[1, 3, :], q_yield[2, 3, :], q_yield[3, 3, :], q_yield[4, 3, :], q_yield[5, 3, :], q_yield[6, 3, :], q_yield[7, 3, :], q_yield[8, 3, :], q_yield[9, 3, :],
 q_loc[1, 3, :], q_loc[2, 3, :], q_loc[3, 3, :], q_loc[4, 3, :], q_loc[5, 3, :], q_loc[6, 3, :], q_loc[7, 3, :], q_loc[8, 3, :], q_loc[9, 3, :]],
 color=[:blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :black, :black, :black, :black, :black, :black, :black, :black, :black],
 linestyle=[:solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash],
 linewidth=[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2],
 label="", title=L"$\chi=0.67$", xlabel=L"p \quad (MPa)", xlims=(0.0, 500), ylabel=L"q \quad (MPa)", ylims=(0, 400))
p4 = plot([p_yield[1, 4, :],  p_yield[2, 4, :],  p_yield[3, 4, :],  p_yield[4, 4, :],  p_yield[5, 4, :],  p_yield[6, 4, :],  p_yield[7, 4, :],  p_yield[8, 4, :],  p_yield[9, 4, :],
 p_loc[1, 4, :],  p_loc[2, 4, :],  p_loc[3, 4, :],  p_loc[4, 4, :],  p_loc[5, 4, :],  p_loc[6, 4, :],  p_loc[7, 4, :],  p_loc[8, 4, :],  p_loc[9, 4, :]],
 [q_yield[1, 4, :], q_yield[2, 4, :], q_yield[3, 4, :], q_yield[4, 4, :], q_yield[5, 4, :], q_yield[6, 4, :], q_yield[7, 4, :], q_yield[8, 4, :], q_yield[9, 4, :],
 q_loc[1, 4, :], q_loc[2, 4, :], q_loc[3, 4, :], q_loc[4, 4, :], q_loc[5, 4, :], q_loc[6, 4, :], q_loc[7, 4, :], q_loc[8, 4, :], q_loc[9, 4, :]],
 color=[:blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :blue, :black, :black, :black, :black, :black, :black, :black, :black, :black],
 linestyle=[:solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :solid, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash, :dash],
 linewidth=[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2],
 label="", title=L"$\chi=1.0$", xlabel=L"p \quad (MPa)", xlims=(0.0, 500), ylabel=L"q \quad (MPa)", ylims=(0, 400))

plot(p1, p2, p3, p4, layout = (2, 2))

# Save it
savefig(image_save_filename)
