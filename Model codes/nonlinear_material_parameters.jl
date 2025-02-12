#= The configuration file that sets the material parameters =#
using Printf

# Set the the grain size distribution parameters
const dmin::Float64 = 0.001  # Minimum grain size
const α::Float64 = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
const dmax::Float64 = 0.105  # Maximum grain size

# Set the quantities we require to calculate the minimum and maximum solid fractions
const α_upper::Float64 = 0.4  # Leading term for the upper bound of the solid fraction
const α_lower::Float64 = 0.6  # Leading term for the lower bound of the solid fraction
const u_index::Float64 = 0.3  # Index for the upper bound of the solid fraction
const l_index::Float64 = 0.3  # Index for the lower bound of the solid fraction

# Set the material values
const K_bar::Float64 = 62.1E4#13833.0  # Nonlinear bulk stiffness (MPa)
const G_bar::Float64 = 36.5E4#7588.0  # Nonlinear shear stiffness (MPa)
const h1::Float64 = 6/5.  # First 3D Cosserat kinematic model parameter
const h2::Float64 = 3/10.  # Second 3D Cosserat kinematic model parameter
const h3::Float64 = 6/5.  # Third 3D Cosserat kinematic model parameter
const h4::Float64 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
const n_ε::Float64 = 0.5  # Index of nonlinearity in the volumetric elastic strains. Values between 1/2 and 1 are typical (correspond to apparent pressure dependency indices of 1/3 and 1/2 respectively)
const n_φ::Float64 = 1.0  # Index of nonlinearity in the solid fraction
const L_bar::Float64 = 0.00001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
const Gc_bar::Float64 = G_bar/((h1 - h2))  # First Cosserat shear stiffness (MPa)
const H_bar::Float64 = 3*G_bar/(2*(h3 + h4)) # Second Cosserat shear stiffness (MPa)
const Hc_bar::Float64 = 3*G_bar/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)
const θ_γ::Float64 = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
const Ec::Float64 = 4.65  # Grain crushing strength (MPa)
const M::Float64 = 1.7  # Critical state line slope in the p-q plane
const ζ::Float64 = 0.5  # Dilaton parameter
const ρ_s::Float64 = 2.5*(10^(-3))  # Solid grain density (g/mm^3)

# Set the initial values that we care about
p_frac::Float64 = 0.25  # Initial confining pressure
B_nought::Float64 = 0.0  # Initial breakage value
χ_nought::Float64 = 0.5  # Initial relative porosity value
φmin_nought = 1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought)  # Minimum porosity value
φmax_nought = 1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)  # Maximum porosity value
φ_nought::Float64 = χ_nought*(φmax_nought - φmin_nought) + φmin_nought  # Initial porosity value
uniformity::Int = 3  # Uniformity of the initial confining strains (1 means all strain is applied to γ_11, 2 it is allocated between γ_11 and γ_22, while 3 means it is allocated between γ_11, γ_22 and γ_33)
γ_t_dot_applied::Float64 = 0.0025  # The applied straining rate along which ever directions are being strained
load_type::String = "constant_volume_shear"  # The type of loading that is being applied (constant volume or constant confining stress shearing, oedometric or biaxial compression, drained or undrained triaxial loading and volumetric compaction). Generic loadings are possible, this is just for the purpose of a helper function that makes things convenient

# Set the time integration parameters
tmax::Float64 = 80.0  # Maximum integration time
h_step::Float64 = 0.5  # Time step size
n_timesteps::Int = Int(ceil(tmax/h_step))  # Number of time steps

# Set the numerical tolerance on the norm of the residual
const residual_tol = 1e-10

# Set the vector that does transposition of a 9x1 vector as if we had transposed a 3x3 matrix
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]

# Optimisation parameters for finding the values of n and Λ
const Λmax_limit::Float64 = 200.0  # Largest wavelength to consider for localisation
const optimisation_iterations::Int = 25  # Number of iterations for the optimisation solver
const optimisation_x_tol::Float64 = 0.00001  # Tolerance of the optimisation solver in the x direction (Λ)

# Set the save file for the data in julia's version of pickling
subfolder = "/n_epsilon_" * @sprintf("%.1f", n_ε) * "_n_phi_" * @sprintf("%.1f", n_φ) * "_zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.1f", χ_nought) * "_p_frac_" * @sprintf("%.1f", p_frac) * "/"
save_folder = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/" * load_type * subfolder
# Make the folder if it doesn't exist
if !isdir(save_folder)
    mkpath(save_folder)
end
integration_save_filename = save_folder * "integration_results.jld2"
