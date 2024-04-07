#= The configuration file that sets the material parameters =#

# Set the the grain size distribution parameters
const dmin::Float64 = 0.001  # Minimum grain size
const α::Float64 = 2.6  # Power law term (between 2 and 3)
const dmax::Float64 = 0.105  # Maximum grain size

# Set the quantities we require to calculate the minimum and maximum porosities
const α_u::Float64 = 0.6  # Upper bound of the porosity
const α_l::Float64 = 0.4  # Lower bound of the porosity
const u_index::Float64 = 0.3  # Index for the upper bound of the porosity
const l_index::Float64 = 0.3  # Index for the lower bound of the porosity

# Set the material values
const K_bar::Float64 = 138330.0  # Nonlinear bulk stiffness (MPa)
const G_bar::Float64 = 75880.0  # Nonlinear shear stiffness (MPa)
const h1::Float64 = 6/5.  # First 3D Cosserat kinematic model parameter
const h2::Float64 = 3/10.  # Second 3D Cosserat kinematic model parameter
const h3::Float64 = 6/5.  # Third 3D Cosserat kinematic model parameter
const h4::Float64 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
const ε_ref::Float64 = 0.1#0.001  # Reference strain at which the stiffness is measured
const φ_ref::Float64 = 0.5  # Reference porosity at which the stiffness is measured
const L_bar::Float64 = 0.00001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
const Gc_bar::Float64 = 3*ε_ref*G_bar*((1 - φ_ref)^3)/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
const H_bar::Float64 = 3*ε_ref*G_bar*((1 - φ_ref)^3)/(2*(h3 + h4)) # Second Cosserat shear stiffness (MPa)
const Hc_bar::Float64 = 3*ε_ref*G_bar*((1 - φ_ref)^3)/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)
const θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
const Ec::Float64 = 7.5  # Grain crushing strength (MPa)
const M::Float64 = 1.7  # Critical state line slope in the p-q plane
const ζ::Float64 = 0.5  # Dilaton parameter
const ρ_s::Float64 = 2.5*(10^(-3))  # Solid grain density (g/mm^3)
const ν_g::Float64 = 0.17  # Poisson's ratio of the grains

# Set the initial values that we care about
p_frac::Float64 = 0.8  # Initial confining pressure
B_nought::Float64 = 0.0  # Initial breakage value
φ_nought::Float64 = (α_l + α_u)/2  # Initial porosity value

# Set the time integration parameters
tmax::Float64 = 150.0  # Maximum integration time
h_step::Float64 = 0.5  # Time step size
n_timesteps::Int = Int(ceil(tmax/h_step))  # Number of time steps

# Optimisation parameters for finding the values of n and Λ
const Λmax_limit::Float64 = 200.0  # Largest wavelength to consider for localisation
const optimisation_iterations::Int = 25  # Number of iterations for the optimisation solver
const optimisation_x_tol::Float64 = 0.00001  # Tolerance of the optimisation solver in the x direction (Λ)

# Set the save file for the data in julia's version of pickling
save_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/constant_volume_shear/experiment/"
integration_save_filename = save_folder * "nonlinear_porosity_integration_results.jld2"
