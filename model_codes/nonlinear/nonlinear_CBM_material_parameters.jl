#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= The configuration file that sets the material parameters =#
using Printf

# ----------------- Set the material parameters that are calibrated ----------------- #

# Set the grain size distribution parameters
const dmin::Float64 = 0.001  # Minimum grain size, following arguments from Kendall (1978) and Buscanera & Einav (2012)
const α::Float64 = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution. Value chosen in line with Sammis et al. (1986, 1987) and Sammis & Biegel (1989)
const dmax::Float64 = 0.5  # Maximum grain size (mm). From Klein et al. (2001) the maximum grain size is 0.5mm

# Set the quantities we require to calculate the minimum and maximum solid fractions
const α_upper::Float64 = 0.2  # Leading term for the upper bound of the solid fraction. My estimate based on Klein et al. (2001) reported porosity values
const α_lower::Float64 = 0.25  # Leading term for the lower bound of the solid fraction.  My estimate based on Klein et al. (2001) and Noël et al. (2021) reported porosity values
const u_index::Float64 = 0.12  # Index for the upper bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.
const l_index::Float64 = 0.16  # Index for the lower bound of the solid fraction. Taken from Cil et al. (2020) in the absence of any data from experiments.

# Set the density parameter
const ρ_s_star::Float64 = 2.01*(10^(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.

# Set the mechanical parameters
const n_index::Float64 = 3.0  # Index of nonlinearity in the solid fraction. This is set to a linear dependence following the arguments in Riley & Einav (2025).
const K_bar::Float64 = 8.5E3/(0.76^n_index)  # Nonlinear bulk stiffness (MPa). Taken from Noël et al. (2021) based on the p-wave and s-wave velocities measured at room pressure, so we assume no changess in the density, therefore we divide by the solid fraction to get the bulk tangent stiffness.
const G_bar::Float64 = 6.9E3/(0.76^n_index)  # Nonlinear shear stiffness (MPa). Taken from Noël et al. (2021) based on the s-wave velocity measured at room pressure, so we assume no changess in the density, therefore we divide by the solid fraction to get the shear tangent stiffness.
const model_dimension::Int = 3  # The dimension of the model (2D or 3D). This is used to set the stress invariant factors.
const model_type::String = "kinematic"  # The type of model (kinematic or static). This is used to set the stress invariant factors.
const Ec::Float64 = 3.21  # Critical breakage energy (MPa). This is back-calibrated from the data in Klein et al. (2001)
const varφ::Float64 = 0.612  # Angle of internal friction (radians). This is back-calibrated from the data in Klein et al. (2001), Klein & Reuschlé (2003) and Baud et al. (2006), 
const c::Float64 = 21.5  # Cohesion (MPa). This is back-calibrated from the data in Klein et al. (2001), Klein & Reuschlé (2003) and  Baud et al. (2006)

# ------ Set the material parameters and initial conditions that are varied ----- #

ζ::Float64 = 0.5  # Dilaton parameter. This is free to fit or vary for us.
# Set the initial values that we care about
p_target::Float64 = 200  # Initial confining pressure (MPa). This is the initial pressure we want to apply to the sample.
B_nought::Float64 = 0.0  # Initial breakage (between 0 and 1). This is set to zero to represent an unbroken material.
χ_nought::Float64 = 0.5  # Initial value of the parameter that sets the initial solid fraction between its minimum and maximum values (between 0 and 1).
const φ_adjust = false  # Parameter that determines whether φ_nought is to be taken as the solid fraction in the stressed or unstressed state (false and true respectively)

# ----------------- Set the material parameters that are derived ----------------- #

const θ_γ::Float64 = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
const d_Hu::Float64 = (((3 - α)/(2 - α))*((dmax^(2 - α) - dmin^(2 - α))/(dmax^(3 - α) - dmin^(3 - α))))^-1  # Harmonic mean grain size
if model_dimension == 2
    if model_type == "static"
        const h1::Float64 = 9/4.  # First 2D Cosserat static model parameter
        const h2::Float64 = -3/4.  # Second 2D Cosserat static model parameter
        const h3::Float64 = 3.  # Third 2D Cosserat static model parameter
        const h4::Float64 = 0.  # Fourth 2D Cosserat static model parameter
        # Then the g factors follow as
        const g1::Float64 = 1/2.
        const g2::Float64 = 1/6.
        const g3::Float64 = 1/3.
        const g4::Float64 = 0.
    elseif model_type == "kinematic"
        const g1::Float64 = 1.  # First 2D Cosserat kinematic model parameter
        const g2::Float64 = -1/3/2.  # Second 2D Cosserat kinematic model parameter
        const g3::Float64 = 4/3.  # Third 2D Cosserat kinematic model parameter
        const g4::Float64 = 0.  # Fourth 2D Cosserat kinematic model parameter
        # Then the h factors follow as
        const h1::Float64 = 9/8.
        const h2::Float64 = 3/8.
        const h3::Float64 = 3/4.
        const h4::Float64 = 0.
    else
        error("Model type not recognised")
    end
elseif model_dimension == 3
    if model_type == "static"
        const h1::Float64 = 2.  # First 3D Cosserat static model parameter
        const h2::Float64 = -1/2.  # Second 3D Cosserat static model parameter
        const h3::Float64 = 2.  # Third 3D Cosserat static model parameter
        const h4::Float64 = -1/2.  # Fourth 3D Cosserat static model parameter
        # Then the g factors follow as
        const g1::Float64 = 8/15.
        const g2::Float64 = 2/15.
        const g3::Float64 = 8/15.
        const g4::Float64 = 2/15.
    elseif model_type == "kinematic"
        const g1::Float64 = 8/9.  # First 3D Cosserat kinematic model parameter
        const g2::Float64 = -2/9.  # Second 3D Cosserat kinematic model parameter
        const g3::Float64 = 8/9.  # Third 3D Cosserat kinematic model parameter
        const g4::Float64 = -2/9.  # Fourth 3D Cosserat kinematic model parameter
        # Then the h factors follow as
        const h1::Float64 = 6/5.
        const h2::Float64 = 3/10.
        const h3::Float64 = 6/5.
        const h4::Float64 = 3/10.
    else
        error("Model type not recognised")
    end
else
    error("Model dimension not recognised")
end
const L_bar::Float64 = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons). Chosen on the basis we don't expect the torsions to play any role in our application.
const Gc_bar::Float64 = 3*G_bar/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa), using the relationships from Collins-Craft et al. (2020)
const H_bar::Float64 = 3*G_bar/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa), using the relationships from Collins-Craft et al. (2020)
const Hc_bar::Float64 = 3*G_bar/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa), using the relationships from Collins-Craft et al. (2020)

# Calculate other initial values
φmin_nought::Float64 = 1 - α_lower*((1 - B_nought)^l_index)*exp(-l_index*B_nought)  # Minimum solid fraction value
φmax_nought::Float64 = 1 - α_upper*((1 - B_nought)^u_index)*exp(-u_index*B_nought)  # Maximum solid fraction value
φ_nought::Float64 = χ_nought*(φmax_nought - φmin_nought) + φmin_nought  # Initial solid fraction value
T_nought::Float64 = (1 - φ_nought)^(-5)  # Initial value of the tortuosity (technically this can have a constant in front of it, but as we only care about the ratio, we can set this to 1)
γ_t_dot_applied::Float64 = 0.002  # The applied straining rate along which ever directions are being strained
load_type::String = "constant_volume_shear"  # The type of loading being applied

# Set the time integration parameters
tmax::Float64 = 100.0  # Maximum integration time
h_step::Float64 = 0.05  # Time step size
n_timesteps::Int = Int(ceil(tmax/h_step))  # Number of time steps

# Set the numerical tolerance on the norm of the residual
const residual_tol = 1e-10

# Set the vector that does transposition of a 9x1 vector as if we had transposed a 3x3 matrix
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]
# Set the vector that accesses the kinetic variables in the order of total stress than couple stress
indices_stress_couple_stress = [22; 23; 24; 25; 26; 27; 28; 29; 30; 10; 11; 12; 13; 14; 15; 16; 17; 18]

# Optimisation parameters for finding the values of n and Λ
const Λmax_limit::Float64 = 200.0  # Largest wavelength to consider for localisation
const optimisation_iterations::Int = 25  # Number of iterations for the optimisation solver
const optimisation_x_tol::Float64 = 0.00001  # Tolerance of the optimisation solver in the x direction (Λ)

# Choose whether to write the initial svarsGP_t values to a file for the finite element code to use
write_initial_svarsGP_t::Bool = false  # Whether to write the initial svarsGP_t values to a file for the finite element code to use

# Get the directory where this script file is located and build the absolute path
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels
data_dir = joinpath(project_root, "data")

# Set the save file for the data in julia's version of pickling
if χ_nought == 0.0 || χ_nought == 0.5 || χ_nought == 1.0
    subfolder = "zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.1f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * "/"
elseif ζ == 0.25 || ζ == 0.75
    subfolder = "zeta_" * @sprintf("%.2f", ζ) * "_chi_" * @sprintf("%.2f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * "/"
else
    subfolder = "zeta_" * @sprintf("%.1f", ζ) * "_chi_" * @sprintf("%.2f", χ_nought) * "_p_initial_" * @sprintf("%.1f", p_target) * "/"
end
save_folder = joinpath(data_dir, load_type, subfolder)

# Make the folder if it doesn't exist
if !isdir(save_folder)
    mkpath(save_folder)
end
integration_save_filename = joinpath(save_folder, "integration_results.jld2")