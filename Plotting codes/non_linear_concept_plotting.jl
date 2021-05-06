#= This is a code to plot the outputs of the integrations and the bifurcation
analysis and save the figure so that we can get around GR not working in the
console =#

using FileIO
using Plots
using LaTeXStrings
include("dilation_material_parameters.jl")
include("dilation_model_functions.jl")

save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Data/Concept/"
save_filename = save_folder * "integration_results.jld2"

int_res = load(save_filename)

p_set = int_res["pres"]
B_set = int_res["Bres"]
γ_set = int_res["γeres"]
KG_set = int_res["KGres"]
Eep_set = int_res["Eepres"]

function volumetric_strain(γ_set)
    ε_v_e_set = zeros(Float64, (n_timesteps+1))
    for t in 1:n_timesteps+1
        ε_v_e_set[t] = ε_v_e(γ_set[:, :, t])
    end
    return ε_v_e_set
end

ε_v_e_set = volumetric_strain(γ_set)

# Create some power 1/2 and power 1/3 lines as a "guide for the eyes"
function line_creator()
    K_half = zeros(Float64, (n_timesteps+1))
    K_third = zeros(Float64, (n_timesteps+1))
    for t in 1:n_timesteps+1
        K_half[t] = KG_set[1, 1]*(p_set[t]/p_ref)^(1/2)
        K_third[t] = KG_set[1, end]*(p_set[t]/p_set[end])^(1/3)
    end
    return K_half, K_third
end

K_half, K_third = line_creator()

gr()
default(tickfont=10, guidefont=10, legendfontsize=10)
Plots.font("serif")
p1 = plot(p_set/p_transition, KG_set[1, :]/K, label=L"Model",
linecolor=:blue, linestyle=:solid, linewidth=2,
xlabel=L"p/p_{t}", xlims=(0.00001, 250), ylims=(1, 5000),
ylabel=L"$K/K_{r}$", xscale=:log10, yscale=:log10)
plot!(p_set/p_transition, K_half/K, linecolor=:black, linestyle=:dash, label=L"p^{1/2} scaling")
plot!(p_set/p_transition, K_third/K, linecolor=:black, linestyle=:dot, label=L"p^{1/3} scaling", legend=:bottomright)

# Save it
image_save_folder = "/home/nick/Dropbox/Papers/Cosserat Breakage Mechanics with dilation/Images/Concept/"
savefig(image_save_folder*"non_linear_scaling.pdf")
