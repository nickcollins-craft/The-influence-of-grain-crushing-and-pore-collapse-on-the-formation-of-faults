# The configuration file that sets the material parameters

# Set the dimensionality
const ndim = 3

# Set the quantities we require to calculate the thetas
const dmin = 0.001
const α = 2.6
const dmax = 0.105

# Set the quantities we require to calculate the minimum and maximum porosities
const α_u = 0.6
const α_l = 0.4
const u_index = 0.3
const l_index = 0.3

# Set whether to use linear or non-linear model
const linear = false
# Set a different non-linear model
const alt = true

# Set the material values
const K = 13833.0
const G = 7588.0
const K_bar = 138330.0
const G_bar = 75880.0
const h1 = 6/5.
const h2 = 3/10.
const h3 = 6/5.
const h4 = 3/10.
const g1 = 8.0/9
const g2 = -2.0/9
const g3 = 8.0/9
const g4 = -2.0/9
const Gc = 3*G/(2*(h1 - h2))
const L = 0.00001
const H = 3*G/(2*(h3 + h4))
const Hc = 3*G/(2*(h3 - h4))
const ε_ref = 0.001
const φ_ref = 0.5
const L_bar = 0.00001
const Gc_bar = 3*ε_ref*((1 - φ_ref)^3)*G_bar/(2*(h1 - h2))
const H_bar = 3*ε_ref*((1 - φ_ref)^3)*G_bar/(2*(h3 + h4))
const Hc_bar = 3*ε_ref*((1 - φ_ref)^3)*G_bar/(2*(h3 - h4))
const θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))
const θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))
const θ_I = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))
const Ec = 7.5
const M = 1.7
const ζ = 0.5
const ξ = 50.0
const ρ = 2.5*(10^(-3))
const ν_g = 0.17

# Set the initial values that we care about
const p_frac = 0.8
const B_nought = 0.0
const φ_nought = (α_l + α_u)/2

# Strain targets
const γ_target = 0.02
const t_max = 400
const n_timesteps = t_max
const strain_rate = γ_target/t_max
const h = 1

tmax = 150.0
h_step = 0.5
n_timesteps_simple = Int(ceil(tmax/h_step))

# Numerical parameter for getting stiffness tensors
const pet_factor = 1e-6

# DEBUGGING MATERIAL PARAMETER, PERYZNA VISCOSITY
const η = 7E-4

# Numerical integration parameters (only dtmax and σ_res_tol useful for this model)
const dt_max = t_max/100
const σ_res_tol = 0.05
const rate_independent = true
const rate_norm_tol = 1e-6

# Yield surface parameters
const yield_surface_points = 200

# Optimisation parameters for finding the values of n and Λ
const Λmax_limit = 200.0
const optimisation_iterations = 25
const optimisation_x_tol = 0.0001

# Set the save file for the data in julia's version of pickling
save_folder = "/scratch/ncollins/Desktop/Cosserat Breakage Mechanics/Data/undrained_triaxial/chi_0.0/"
yield_save_filename = save_folder * "yield_surfaces.jld2"
integration_save_filename = save_folder * "integration_results.jld2"
optimisation_save_filename = save_folder * "optimisation_results.jld2"
