#= This file takes integration results and passes them to the LSA function code to generate the incremental constitutive matrices and then saves them =#
using JLD2
using ProgressMeter
using Base.Threads
include("nonlinear_CBM_material_parameters_2.jl")
include("nonlinear_CBM_model_functions.jl")
include("nonlinear_CBM_LSA_functions.jl")


# Load the integration results that we need to calculate the incremental elastoplastic stiffnesses
load_results = load(save_folder * "integration_results.jld2")
γ_e = reshape(load_results["γ_e_res"], (9, n_timesteps + 1))
κ_e = reshape(load_results["κ_e_res"], (9, n_timesteps + 1))
ρ = load_results["ρres"]
φ = load_results["φres"]
B = load_results["Bres"]
λ = load_results["λres"]
γ_t_dot = reshape(load_results["γ_t_dot_res"], (9, n_timesteps + 1))
κ_t_dot = reshape(load_results["κ_t_dot_res"], (9, n_timesteps + 1))
# Combine the state variables into a single matrix
state_variables = vcat(γ_e[:, 1], κ_e[:, 1], ρ[1], φ[1], B[1], λ[1])

# Declare the matrices that will store the incremental elastoplastic stiffnesses and initialise them
Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Eep_vals[:, :, 1] = Eepfunc(state_variables)
Fep_vals[:, :, 1] = Fepfunc(state_variables)
Kep_vals[:, :, 1] = Kepfunc(state_variables)
Mep_vals[:, :, 1] = Mepfunc(state_variables)

# Pre-allocate state variable arrays for each thread
state_vars_per_thread = [zeros(Float64, 22) for _ in 1:Threads.nthreads()]

# Create a thread-safe progress meter
progress = Progress(n_timesteps, color=:white)

# Run through the time steps and calculate the incremental elastoplastic stiffnesses
Threads.@threads for time_step in 1:n_timesteps
    # Get the thread id
    thread_id = Threads.threadid()
    state_variables_local = state_vars_per_thread[thread_id]
    
    # Populate the state variables
    state_variables_local[1:9] .= γ_e[:, time_step + 1]
    state_variables_local[10:18] .= κ_e[:, time_step + 1]
    state_variables_local[19] = ρ[time_step + 1]
    state_variables_local[20] = φ[time_step + 1]
    state_variables_local[21] = B[time_step + 1]
    state_variables_local[22] = λ[time_step + 1]
    
    # Calculate the incremental elastoplastic stiffnesses
    Eep_vals[:, :, time_step + 1] = Eepfunc(state_variables_local)
    Fep_vals[:, :, time_step + 1] = Fepfunc(state_variables_local)
    Kep_vals[:, :, time_step + 1] = Kepfunc(state_variables_local)
    Mep_vals[:, :, time_step + 1] = Mepfunc(state_variables_local)

    # Update the progress meter
    next!(progress)
end

# Reshape the matrices to be tensors
Eepres = reshape(Eep_vals, (3, 3, 3, 3, n_timesteps + 1))
Fepres = reshape(Fep_vals, (3, 3, 3, 3, n_timesteps + 1))
Kepres = reshape(Kep_vals, (3, 3, 3, 3, n_timesteps + 1))
Mepres = reshape(Mep_vals, (3, 3, 3, 3, n_timesteps + 1))

# Save the incremental elastoplastic stiffnesses
incremental_save_filename = save_folder * "incremental_stiffness_tensors.jld2"
save(incremental_save_filename, Dict("Eepres" => Eepres, "Fepres" => Fepres, "Kepres" => Kepres, "Mepres" => Mepres))
