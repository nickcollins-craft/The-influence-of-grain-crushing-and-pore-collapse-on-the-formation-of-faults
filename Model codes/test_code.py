import juliacall
import numpy as np
jl = juliacall.newmodule("test")
jl.seval('include("nonlinear_material_parameters.jl")')
jl.seval('include("nonlinear_model_functions.jl")')
jl.seval('include("lsa_functions.jl")')

current_state_variables = np.array([0.0, 0.5, 0.0025, 0.00125, 0., 0.00125, 0.0025, 0., 0., 0., 0.0025, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.])
kinetic_variables = np.zeros(67)
dΨ_val = np.zeros(21)
new_state_variables = np.zeros(21)
trial_state_variables = np.zeros(21)
ε_t_dot = np.zeros(18)
ε_t_dot[1] = 0.0005
ε_t_dot[3] = 0.0005
stress_control_vector = np.zeros(18, dtype=bool)
σ_at_previous_time_step = np.zeros(18)
σ_dot = np.zeros(18)
extended_stress_control_vector = np.hstack(([False, False], stress_control_vector, [False]))

julia_current_state_variables = jl.convert(jl.Array, current_state_variables)
julia_kinetic_variables = jl.convert(jl.Array, kinetic_variables) 
julia_dΨ_val = jl.convert(jl.Array, dΨ_val)
julia_new_state_variables = jl.convert(jl.Array, new_state_variables)
julia_trial_state_variables = jl.convert(jl.Array, trial_state_variables)
julia_ε_t_dot = jl.convert(jl.Array, ε_t_dot)
julia_stress_control_vector = jl.convert(jl.Array, stress_control_vector)
julia_σ_at_previous_time_step = jl.convert(jl.Array, σ_at_previous_time_step)
julia_σ_dot = jl.convert(jl.Array, σ_dot)
julia_extended_stress_control_vector = jl.convert(jl.Array, extended_stress_control_vector)

jl.seval('dΨ!')(dΨ_val, current_state_variables)
jl.seval('new_kinetic_variables!')(kinetic_variables, dΨ_val, current_state_variables)

for t in range (0, 10):
    print("t = ", t)
    new_state_variables = jl.seval('one_step_predictor_corrector')(new_state_variables, current_state_variables, trial_state_variables, dΨ_val, kinetic_variables, ε_t_dot, stress_control_vector, σ_at_previous_time_step, σ_dot, extended_stress_control_vector)
    current_state_variables[:] = new_state_variables[:]
    print(new_state_variables) 