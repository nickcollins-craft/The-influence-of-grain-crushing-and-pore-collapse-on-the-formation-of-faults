from juliacall import Main as jl
import numpy as np
"""jl = juliacall.newmodule("test")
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
"""

# Load the module
jl.seval('include("libplast_Cosserat3D-nonlinear-Breakage.jl")')

# Initialise the variables to be passed to the Julia function
current_state_variables = np.array([0.0, 0.5, 0.005, 0., 0., 0., 0.005, 0., 0., 0., 0.005, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.])
stressGP_t = np.zeros(18)
deGP = np.zeros(18)
svarsGP_t = np.zeros(4*21 + 67)
dsdeGP_t = np.zeros((18, 18))
dt = 0.1
GP_id = 0
aux_deGP = np.zeros(1)
ε_t_dot = np.zeros(18)
# Pass the current state variables into the svarsGP_t array
svarsGP_t[21:42] = current_state_variables[:]
# Create the increment of strain vector
ε_t_dot[1] = 0.025
ε_t_dot[3] = 0.025
deGP[:] = dt*ε_t_dot[:]

# Convert to Julia arrays
stressGP_t_jl = jl.convert(jl.Array, stressGP_t)
deGP_jl = jl.convert(jl.Array, deGP)
svarsGP_t_jl = jl.convert(jl.Array, svarsGP_t)
dsdeGP_t_jl = jl.convert(jl.Array, dsdeGP_t)
dt_jl = jl.convert(jl.Float64, dt)
GP_id_jl = jl.convert(jl.Int64, GP_id)
aux_deGP_jl = jl.convert(jl.Array, aux_deGP)
C_type_flag = jl.convert(jl.Int, 0)

# Call the Julia function
jl.seval('system_initialise!')(svarsGP_t_jl)
jl.println("Initial stresses are: ", svarsGP_t_jl[89:98])
jl.println("Initial yield function is: ", svarsGP_t_jl[129])
input()
for t in range (0, 10):
    print("t = ", t)
    jl.seval('userjuliamatGP')(stressGP_t_jl, deGP_jl, svarsGP_t_jl, dsdeGP_t_jl, dt_jl, GP_id_jl, aux_deGP_jl, C_type_flag)
    jl.println("Generalised stresses are: ", stressGP_t_jl)
    jl.println("yield function is: ", svarsGP_t_jl[129])
    jl.println("C_type_flag is: ", C_type_flag)
    # Update the state variables
    if C_type_flag == 1:
        print("aaaahhhh! It's crashed!")
    else:
        svarsGP_t_jl[21:42] = svarsGP_t_jl[0:21]
    input()
#jl.println("svars are: ", svarsGP_t_jl)
#jl.println("stiffness is: ", dsdeGP_t_jl)
