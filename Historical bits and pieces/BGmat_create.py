'''
Created on Sep 11, 2018

@author: Ioannis Stefanou
'''
# Import the necessary python libraries and the user defined material
import numpy as np
from ngeoFE.materials import UserMaterial
import pickle


# Set the material properties
def set_material_1_properties():
    """
    Sets material parameters
    """
    props = np.array([13833., 7588., 3794, 0.001, 6323.333333, 6323.333333, 0.80, 0.89, 0.105, 1., 4.65, 1.7, 0.0252, 0.1899, 1.2, 0.3, 1.2, 0.3, 0.])
    props = props.astype("double")
    return props


env_lib = ['/usr/lib/x86_64-linux-gnu/lapack/liblapack.so']
umat_lib = '/home/fenics/shared/libplast_Cosserat3D-Breakage.so'
umat_id = 3       # if many materials exist in the same library
mat = UserMaterial(env_lib, umat_lib, umat_id)
mat.props = set_material_1_properties()

# Set the time increment size and the total number of increments
dt = 0.5
increments = 10000

# Initialise the values of the list of stresses, the state variables,
# the Jacobian and the strain increments
stressGP_tdt = np.zeros(18)
svarsGP_tdt = np.zeros(76)
dsdeGP_tdt = np.zeros(18**2)
deGP = np.zeros(18)

# Calculate p_crit
K = set_material_1_properties()[0]
Ec = set_material_1_properties()[10]
theta_gamma = set_material_1_properties()[6]
B0 = 0
pcrit = ((2*K*Ec*(1-theta_gamma*B0)**2)/(theta_gamma*(1-B0)**2))**0.5
# Set the initial values of the stresses. This must be done in both the
# full state variable list svars and in the stress list stressGP_tdt
svarsGP_tdt[0] = 0.75*pcrit
svarsGP_tdt[4] = 0.75*pcrit
svarsGP_tdt[8] = 0.75*pcrit
svarsGP_tdt[18] = 0.75*pcrit/(3*K)
svarsGP_tdt[22] = 0.75*pcrit/(3*K)
svarsGP_tdt[26] = 0.75*pcrit/(3*K)
svarsGP_tdt[58] = 0.75*pcrit/(3*K)
svarsGP_tdt[62] = 0.75*pcrit/(3*K)
svarsGP_tdt[66] = 0.75*pcrit/(3*K)
stressGP_tdt[0] = 0.75*pcrit
stressGP_tdt[4] = 0.75*pcrit
stressGP_tdt[8] = 0.75*pcrit

# Check that it has behaved correctly (this may be not be necessary, it
# is largely a holdover from when we consolidated with a big step from 0)
nill = mat.usermatGP(stressGP_tdt, deGP, svarsGP_tdt, dsdeGP_tdt, dt)
if nill != 1:
    print("consolidation ok")
else:
    print("material problem")

# Create some local copies of the stress and state variables
stress_tdt = [stressGP_tdt.copy()]
svars_tdt = [svarsGP_tdt.copy()]

# March the increments forward and integrate
for i in range(increments):
    deGP[0] = dt*1e-4
    deGP[4] = dt*1e-4
    deGP[8] = dt*1e-4
    print("Increment: ", i)
    nill = mat.usermatGP(stressGP_tdt, deGP, svarsGP_tdt, dsdeGP_tdt, dt)
    if nill != 1:
        stress_tdt.append(stressGP_tdt.copy())
        svars_tdt.append(svarsGP_tdt.copy())
    else:
        print("material problem")

# Create copies of the stress and state variable arrays
stress_out = np.array(stress_tdt)
svars_out = np.array(svars_tdt)

with open("Stress_model_constant_confinement_umat3.out", "wb") as fp:   # Pickling
    pickle.dump(stress_out, fp)
with open("Svars_model_constant_confinement_umat3.out", "wb") as fp:   # Pickling
    pickle.dump(svars_out, fp)
