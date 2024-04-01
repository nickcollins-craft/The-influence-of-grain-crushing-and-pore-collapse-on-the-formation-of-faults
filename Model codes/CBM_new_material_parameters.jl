# The configuration file that sets the material parameters


# Set the the grain size distribution parameters
const dmin = 0.001  # Minimum grain size
const α = 2.6  # Power law term (between 2 and 3)
const dmax = 0.105  # Maximum grain size

# Set the material values
const K = 13833.  # Bulk stiffness (MPa)
const G = 7588.  # Shear stiffness (MPa)
const ζ = 1.  # Elastic-to-plastic length scale ratio
const h1 = 6/5.  # First 3D Cosserat kinematic model parameter
const h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
const h3 = 6/(5*(ζ^2))  # Third 3D Cosserat kinematic model parameter
const h4 = 3/(10*(ζ^2))  # Fourth 3D Cosserat kinematic model parameter
const Gc = 3*G/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
const L = 0.000001  # Cosserat torsional stiffenss (zero, but given a small numerical value for numerical reasons)
const H = 3*G/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
const Hc = 3*G/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)
const θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
const Ec = 4.65  # Grain crushing strength (MPa)
const M = 1.7  # Critical state line slope in the p-q plane
const ω = 70.  # Plastic coupling angle that controls the ratio between the plastic volumetric shear and the grain breakage
const x_r = dmax  # Reference length for Cosserat
const ξ = 100.  # Power exponent for h^2 plasticity
const ρ_s = 2.5*10^(-3)  # Solid grain density (g/mm^3), which will be treated as the material density in this model

# Set the initial values that we care about
const p_frac = 0.3  # Initial confining pressure
const B_nought = 0.0  # Initial breakage value

# Set the time integration parameters
tmax = 80.0  # Maximum integration time
h_step = 0.005  # Time step size # Temporarily making this bigger so that when I'm experimenting with the bifurcation code that matrix recalculation is not too slow
n_timesteps = Int(ceil(tmax/h_step))  # Number of time steps

# Optimisation parameters for finding the values of n and Λ
const Λmax_limit = 200.0  # Largest wavelength to consider for localisation
const optimisation_iterations = 20  # Number of iterations for the optimisation solver
const optimisation_x_tol = 0.001  # Tolerance of the optimisation solver

# Set the save file for the data in Julia's version of pickling
save_folder = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/constant_volume_shear/experiment/"
save_filename = save_folder * "CBM_original_integration_results.jld2"
