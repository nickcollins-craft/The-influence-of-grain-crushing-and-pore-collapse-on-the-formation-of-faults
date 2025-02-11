from juliacall import Main as jl
import numpy as np

# Load the module
jl.seval('include("libplast_Cosserat3D-nonlinear-Breakage.jl")')

# Initialise the variables to be passed to the Julia function
current_state_variables = np.array([0.0, 0.5, 0.005, 0., 0., 0., 0.005, 0., 0., 0., 0.005, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.])
stressGP_t = np.zeros(18)
deGP = np.zeros(18)
svarsGP_t = np.zeros(4*21 + 67)
dsdeGP_t = np.zeros((18, 18))
GP_id = 0
aux_deGP = np.zeros(1)
ε_t_dot = np.zeros(18)
# Pass the current state variables into the svarsGP_t array
svarsGP_t[21:42] = current_state_variables[:]
# Create the target strain
target_strain = 0.2
# Create an arbitrary tmax
tmax = 80.0
# Create the number of time steps
n_steps = 160
dt = tmax/n_steps
# Create the increment of strain vector
ε_t_dot[1] = target_strain/n_steps
ε_t_dot[3] = target_strain/n_steps
deGP[:] = ε_t_dot[:]

# Convert to Julia arrays
stressGP_t_jl = jl.convert(jl.Array, stressGP_t)
deGP_jl = jl.convert(jl.Array, deGP)
svarsGP_t_jl = jl.convert(jl.Array, svarsGP_t)
dsdeGP_t_jl = jl.convert(jl.Array, dsdeGP_t)
dt_jl = jl.convert(jl.Float64, dt)
GP_id_jl = jl.convert(jl.Int64, GP_id)
aux_deGP_jl = jl.convert(jl.Array, aux_deGP)
C_type_flag = jl.convert(jl.Int, 0)
umat_id = jl.convert(jl.Int, 1)

# Create some auxiliary arrays
current_state_variables_jl = jl.convert(jl.Array, current_state_variables)
dΨ_jl = jl.convert(jl.Array, np.zeros(21))
kinetic_variables_jl = jl.convert(jl.Array, np.zeros(67))

# Call the Julia function so that we can know the initial state of the system in terms of the stresses and the yield function
jl.seval('dΨ!')(dΨ_jl, current_state_variables_jl)
jl.seval('new_kinetic_variables!')(kinetic_variables_jl, dΨ_jl, current_state_variables_jl)
jl.println("Initial stresses are: ", kinetic_variables_jl[5:14])
jl.println("Initial yield function is: ", kinetic_variables_jl[45])
for t in range (0, n_steps):
    print("t = ", t)
    jl.seval('usermaterial_')(umat_id, stressGP_t_jl, deGP_jl, svarsGP_t_jl, dsdeGP_t_jl, dt_jl, GP_id_jl, aux_deGP_jl, C_type_flag)
    # Update the state variables
    if C_type_flag == 1:
        print("aaaahhhh! It's crashed!")
    else:
        # Push the new state variables to the current state variables
        svarsGP_t_jl[21:42] = svarsGP_t_jl[0:21]
        # Update all the other quantities
        #jl.seval('system_update!')(svarsGP_t_jl)
    print("current state variables are: ", svarsGP_t_jl[21:42])
    print("new state variables are: ", svarsGP_t_jl[0:21])
    jl.println("Generalised stresses are: ", stressGP_t_jl)
    jl.println("C_type_flag is: ", C_type_flag)
    jl.println("yield function is: ", svarsGP_t_jl[129])
