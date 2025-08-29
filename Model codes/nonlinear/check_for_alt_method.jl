using JLD2
using ProgressMeter
using Base.Threads
include("nonlinear_CBM_material_parameters_2.jl")
include("nonlinear_CBM_model_functions.jl")

incremental_alt_save_filename = save_folder * "incremental_stiffness_tensors_alt.jld2"
incremental_save_filename = save_folder * "incremental_stiffness_tensors.jld2"

# Load both datasets
println("Loading tensor datasets...")
data_alt = load(incremental_alt_save_filename)
data_original = load(incremental_save_filename)

# Extract tensors from both datasets
Eepres_alt = data_alt["Eepres"]
Fepres_alt = data_alt["Fepres"]
Kepres_alt = data_alt["Kepres"]
Mepres_alt = data_alt["Mepres"]

Eepres = data_original["Eepres"]
Fepres = data_original["Fepres"]
Kepres = data_original["Kepres"]
Mepres = data_original["Mepres"]

# Get number of time steps
n_timesteps = size(Eepres, 5)
println("Comparing tensors over $n_timesteps time steps...")

# Initialize arrays to store norm differences
Eepres_norm_diff = zeros(n_timesteps)
Fepres_norm_diff = zeros(n_timesteps)
Kepres_norm_diff = zeros(n_timesteps)
Mepres_norm_diff = zeros(n_timesteps)

# Compare tensors at each time step
@showprogress for t in 1:n_timesteps
    Eepres_norm_diff[t] = norm(Eepres_alt[:, :, :, :, t] - Eepres[:, :, :, :, t])
    Fepres_norm_diff[t] = norm(Fepres_alt[:, :, :, :, t] - Fepres[:, :, :, :, t])
    Kepres_norm_diff[t] = norm(Kepres_alt[:, :, :, :, t] - Kepres[:, :, :, :, t])
    Mepres_norm_diff[t] = norm(Mepres_alt[:, :, :, :, t] - Mepres[:, :, :, :, t])
end

println("Comparison complete!")
println("Max Eepres difference: ", maximum(Eepres_norm_diff))
println("Max Fepres difference: ", maximum(Fepres_norm_diff))
println("Max Kepres difference: ", maximum(Kepres_norm_diff))
println("Max Mepres difference: ", maximum(Mepres_norm_diff))