#= The configuration file that sets the material parameters =#
using Printf

# ----------------- Set the material parameters that are calibrated ----------------- #

# Set the the grain size distribution parameters
const dmin::Float64 = 0.001  # Minimum grain size, following arguments from Kendall (1978) and Buscanera & Einav (2012)
const α::Float64 = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution. Value chosen in line with Sammis et al. (1986, 1987) and Sammis & Biegel (1989)
const dmax::Float64 = 0.5  # Maximum grain size (mm). From Klein et al. (2001) the maximum grain size is 0.5mm
const dmax_star::Float64 = 1.0  # Reference maximum grain size (mm) for E_c dependent on grain size, following Zhang et al. (2016)

# Set the quantities we require to calculate the minimum and maximum solid fractions
const α_upper::Float64 = 0.2  # Leading term for the upper bound of the solid fraction. My estimate based on Klein et al. (2001) reported porosity values
const α_lower::Float64 = 0.25  # Leading term for the lower bound of the solid fraction.  My estimate based on Klein et al. (2001) and Noël et al. (2022) reported porosity values
const u_index::Float64 = 0.12  # Index for the upper bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.
const l_index::Float64 = 0.16  # Index for the lower bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.

# Set the mechanical parameters
const n_ε::Float64 = 0.0  # Index of nonlinearity in the volumetric elastic strains. Values between 1/2 and 1 are typical (correspond to apparent pressure dependency indices of 1/3 and 1/2 respectively). This is set to zero to avoid the large shears in our intended application generating large changes to the mean stress.
const n_φ::Float64 = 1.0  # Index of nonlinearity in the solid fraction. This is set to a linear dependence following the arguments in Riley & Einav (2025).
const K_bar::Float64 = (8.5E3)/0.76  # Nonlinear bulk stiffness (MPa). Taken from Noël et al. (2022) and divided by the solid fraction to get the volumetric tangent stiffness.
const G_bar::Float64 = (6.9E3)/0.76  # Nonlinear shear stiffness (MPa). Taken from Noël et al. (2022) and divided by the solid fraction to get the shear tangent stiffness.
const h1::Float64 = 6/5.  # First 3D Cosserat kinematic model parameter
const h2::Float64 = 3/10.  # Second 3D Cosserat kinematic model parameter
const h3::Float64 = 6/5.  # Third 3D Cosserat kinematic model parameter
const h4::Float64 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
const L_bar::Float64 = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons). Chosen on the basis we don't expect the torsions to play any role in our application.
const Gc_bar::Float64 = G_bar/2  # First Cosserat shear stiffness (MPa). Chosen purely to keep the same ratio of G_bar/Gc_bar as G/Gc in Sulem et al. (2011)
const H_bar::Float64 = G_bar/h3  # Second Cosserat shear stiffness (MPa). Chosen to avoid generating out-of-plane moments, following Rattez (2018)
const Hc_bar::Float64 = G_bar/h3  # Third Cosserat shear stiffness (MPa). Also chosen to avoid generating out-of-plane moments, following Rattez (2018)
"""THESE NEXT ONES REQUIRE GREATER THOUGHT, JUST PUTTING PLACE HOLDER VALUES IN FOR NOW WHILE I MAKE SURE THE CODE RUNS"""
const w::Float64 = 4.2  # Weibull modulus of mineral for the critical breakage energy. Following Zhang et al. (2016) reported values of Nakata et al. (1999)
const Ec_star::Float64 = 4.0  # Reference critical breakage energy (MPa). This is back-calibrated from the data in Baud et al. (2006), Klein & Reuschlé (2003) and Reviron et al. (2009)
const Ec::Float64 = Ec_star*(dmax_star/dmax)^(9/(2*w))  # Critical breakage energy (MPa). This is back-calibrated from the data in Baud et al. (2006), Klein & Reuschlé (2003) and Reviron et al. (2009)
const varφ::Float64 = π/6  # Angle of internal friction (radians). This is back-calibrated from the data in Baud et al. (2006), Klein & Reuschlé (2003) and Reviron et al. (2009)
const c::Float64 = 56.8  # Cohesion (MPa). This is back-calibrated from the data in Baud et al. (2006), Klein & Reuschlé (2003) and Reviron et al. (2009)


# ----------------- Set the material parameters that are varied ----------------- #

const ζ::Float64 = 0.5  # Dilaton parameter. This is free to fit or vary for us.
# Set the initial values that we care about
p_target::Float64 = 200.0  # Initial confining pressure (left us a generic Float64 rather than const because we change it often)
const B_nought::Float64 = 0.0  # Initial breakage value
const χ_nought::Float64 = 1.0  # Initial relative solid fraction value

# ----------------- Set the material parameters that are derived ----------------- #

const θ_γ::Float64 = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
const d_Hu::Float64 = (((3 - α)/(2 - α))*((dmax^(2 - α) - dmin^(2 - α))/(dmax^(3 - α) - dmin^(3 - α))))^-1  # Harmonic mean grain size

# Calculate other initial values
const φmin_nought::Float64 = 1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought)  # Minimum solid fraction value
const φmax_nought::Float64 = 1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)  # Maximum solid fraction value
const φ_nought::Float64 = χ_nought*(φmax_nought - φmin_nought) + φmin_nought  # Initial solid fraction value
const T_nought::Float64 = (1 - φ_nought)^(-5)  # Initial value of the tortuosity (technically this can have a constant in front of it, but as we only care about the ratio, we can set this to 1)
γ_t_dot_applied::Float64 = 0.0025  # The applied straining rate along which ever directions are being strained
load_type::String = "constant_confining_stress_shear"  # The type of loading that is being applied (constant volume or constant confining stress shearing, oedometric or biaxial compression, drained or undrained triaxial loading and volumetric compaction). Generic loadings are possible, this is just for the purpose of a helper function that makes things convenient
const ρ_s_star::Float64 = 2.01*(10^(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël (2022) bulk density divided by their reported solid fraction.

# Set the time integration parameters
tmax::Float64 = 200.0  # Maximum integration time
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
subfolder = "/n_epsilon_" * @sprintf("%.1f", n_ε) * "_n_phi_" * @sprintf("%.1f", n_φ) * "_zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.1f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * "/"
save_folder = "/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Data/" * load_type * subfolder
# Make the folder if it doesn't exist
if !isdir(save_folder)
    mkpath(save_folder)
end
integration_save_filename = save_folder * "integration_results.jld2"
