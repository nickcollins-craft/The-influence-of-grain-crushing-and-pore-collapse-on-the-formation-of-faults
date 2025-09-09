#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This file takes integration results and generates the incremental constitutive matrices and then saves them =#
using JLD2
using ProgressMeter
using Base.Threads
include("nonlinear_CBM_material_parameters.jl")
include("nonlinear_CBM_model_functions.jl")


# Load the integration results that we need to calculate the incremental elastoplastic stiffnesses
load_results = load(joinpath(save_folder, "integration_results.jld2"))
γ_e = reshape(load_results["γ_e_res"], (9, n_timesteps + 1))
κ_e = reshape(load_results["κ_e_res"], (9, n_timesteps + 1))
ρ = load_results["ρres"]
φ = load_results["φres"]
B = load_results["Bres"]
λ = load_results["λres"]
γ_t_dot = reshape(load_results["γ_t_dot_res"], (9, n_timesteps + 1))
κ_t_dot = reshape(load_results["κ_t_dot_res"], (9, n_timesteps + 1))
# Combine the state variables into a single vector
state_variables = vcat(γ_e[:, 1], κ_e[:, 1], ρ[1], φ[1], B[1], λ[1])

# Declare the matrices that will store the incremental elastoplastic stiffnesses and initialise them
Eep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Fep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Kep_vals = zeros(Float64, (9, 9, n_timesteps + 1))
Mep_vals = zeros(Float64, (9, 9, n_timesteps + 1))

# Pre-allocate arrays for each thread
state_vars_per_thread = [zeros(Float64, 22) for _ in 1:Threads.nthreads()]
dΨ_vals_per_thread = [zeros(Float64, 22) for _ in 1:Threads.nthreads()]
kinetic_variables_per_thread = [zeros(Float64, 90) for _ in 1:Threads.nthreads()]
dy_per_thread = [zeros(Float64, 22) for _ in 1:Threads.nthreads()]
λ_variables_per_thread = [zeros(Float64, 42) for _ in 1:Threads.nthreads()]
γ_t_dot_per_thread = [zeros(Float64, 9) for _ in 1:Threads.nthreads()]
κ_t_dot_per_thread = [zeros(Float64, 9) for _ in 1:Threads.nthreads()]
dτ_per_thread = [zeros(Float64, 9, 22) for _ in 1:Threads.nthreads()]
dμ_per_thread = [zeros(Float64, 9, 22) for _ in 1:Threads.nthreads()]
Eep_vals_per_thread = [zeros(Float64, 9, 9) for _ in 1:Threads.nthreads()]
Fep_vals_per_thread = [zeros(Float64, 9, 9) for _ in 1:Threads.nthreads()]
Kep_vals_per_thread = [zeros(Float64, 9, 9) for _ in 1:Threads.nthreads()]
Mep_vals_per_thread = [zeros(Float64, 9, 9) for _ in 1:Threads.nthreads()]
elastic_part_per_thread = [zeros(Float64, 9, 9) for _ in 1:Threads.nthreads()]

# Create a thread-safe progress meter
progress = Progress(n_timesteps, color=:white)

# Run through the time steps and calculate the incremental elastoplastic stiffnesses
Threads.@threads for time_step in 1:n_timesteps + 1
    # Get the thread id and allocate the local variables
    thread_id = Threads.threadid()
    state_variables_local = state_vars_per_thread[thread_id]
    dΨ_local = dΨ_vals_per_thread[thread_id]
    kinetic_variables_local = kinetic_variables_per_thread[thread_id]
    dτ_local = dτ_per_thread[thread_id]
    dμ_local = dμ_per_thread[thread_id]
    dy_local = dy_per_thread[thread_id]
    λ_variables_local = λ_variables_per_thread[thread_id]
    γ_t_dot_local = γ_t_dot_per_thread[thread_id]
    κ_t_dot_local = κ_t_dot_per_thread[thread_id]
    Eep_local = Eep_vals_per_thread[thread_id]
    Fep_local = Fep_vals_per_thread[thread_id]
    Kep_local = Kep_vals_per_thread[thread_id]
    Mep_local = Mep_vals_per_thread[thread_id]
    elastic_part_local = elastic_part_per_thread[thread_id]

    # Populate the state variables
    state_variables_local[1:9] .= γ_e[:, time_step]
    state_variables_local[10:18] .= κ_e[:, time_step]
    state_variables_local[19] = ρ[time_step]
    state_variables_local[20] = φ[time_step]
    state_variables_local[21] = B[time_step]
    state_variables_local[22] = λ[time_step]
    # Make all of the updates required to calculate the intermediate variables
    dΨ!(dΨ_local, state_variables_local)
    kinetic_variables!(kinetic_variables_local, dΨ_local, state_variables_local)
    dτ!(dτ_local, state_variables_local)
    dμ!(dμ_local, state_variables_local)
    dy!(dy_local, state_variables_local)
    λ_variables!(λ_variables_local, kinetic_variables_local, dy_local, state_variables_local, γ_t_dot_local, κ_t_dot_local)

    # Calculate the incremental elastoplastic stiffnesses
    Eepfunc!(Eep_local, elastic_part_local, dτ_local, kinetic_variables_local, λ_variables_local, state_variables_local)
    Fepfunc!(Fep_local, elastic_part_local, dτ_local, kinetic_variables_local, λ_variables_local, state_variables_local)
    Kepfunc!(Kep_local, elastic_part_local, dμ_local, kinetic_variables_local, λ_variables_local, state_variables_local)
    Mepfunc!(Mep_local, elastic_part_local, dμ_local, kinetic_variables_local, λ_variables_local, state_variables_local)
    Eep_vals[:, :, time_step] = Eep_local
    Fep_vals[:, :, time_step] = Fep_local
    Kep_vals[:, :, time_step] = Kep_local
    Mep_vals[:, :, time_step] = Mep_local

    # Update the progress meter
    next!(progress)
end

# Reshape the matrices to be tensors
Eepres = reshape(Eep_vals, (3, 3, 3, 3, n_timesteps + 1))
Fepres = reshape(Fep_vals, (3, 3, 3, 3, n_timesteps + 1))
Kepres = reshape(Kep_vals, (3, 3, 3, 3, n_timesteps + 1))
Mepres = reshape(Mep_vals, (3, 3, 3, 3, n_timesteps + 1))

# Save the incremental elastoplastic stiffnesses
save(joinpath(save_folder, "incremental_stiffness_tensors.jld2"), Dict("Eepres" => Eepres, "Fepres" => Fepres, "Kepres" => Kepres, "Mepres" => Mepres))
