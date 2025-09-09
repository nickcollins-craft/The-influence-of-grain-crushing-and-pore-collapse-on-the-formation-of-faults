#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= The configuration file that sets the material parameters for the model developed in the paper "A Cosserat Breakage Mechanics model for brittle granular media", by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav, in the Journal of the Mechanics and Phyics of Solids (2020). 
Published version: https://www.sciencedirect.com/science/article/pii/S0022509620302106
Open access version: https://hal.science/hal-03120686v1 =#
using Printf

# ----------------- Set the material parameters that are calibrated ----------------- #

# Set the the grain size distribution parameters
const dmin::Float64 = 0.001  # Minimum grain size
const α::Float64 = 2.6  # Power law term (between 2 and 3)
const dmax::Float64 = 0.5  # Maximum grain size

# Set the density parameter
const ρ_s::Float64 = 2.01*(10^(-3))  # Constant material density

# Set the material values
const K::Float64 = 19.9E3  # Bulk stiffness (MPa)
const G::Float64 = 16.2E3  # Shear stiffness (MPa)
const ζ::Float64 = 1.  # Elastic-to-plastic length scale ratio
const model_dimension::Int = 3  # The dimension of the model (2D or 3D). This is used to set the stress invariant factors.
const model_type::String = "kinematic"  # The type of model (kinematic or static). This is used to set the stress invariant factors.
const Ec::Float64 = 2.12  # Grain crushing strength (MPa), using the 350 MPa cut-off value
const M::Float64 = 2.08  # Critical state line slope in the p-q plane, using the 350 MPa cut-off value

# ----------------- Set the material parameters that are varied ----------------- #

ω::Float64 = 45.0  # Plastic coupling angle (in degrees) that controls the ratio between the plastic volumetric shear and the grain breakage
p_target::Float64 = 200  # Initial confining pressure
B_nought::Float64 = 0.0  # Initial breakage value

# ----------------- Set the material parameters that are derived ----------------- #

const θ_γ::Float64 = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)^(5 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the strains
const θ_κ::Float64 = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)^(7 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the curvatures
const θ_I::Float64 = 1 - ((3 - α)/(8 - α))*((1 - (dmin/dmax)^(8 - α))/(1 - (dmin/dmax)^(3 - α)))  # Grain size parameter for the inertias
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
const Gc::Float64 = 3*G/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
const L::Float64 = 0.000001  # Cosserat torsional stiffenss (zero, but given a small value for numerical reasons)
const H::Float64 = 3*G/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
const Hc::Float64 = 3*G/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)


# Get other important values
γ_t_dot_applied::Float64 = 0.002  # The applied straining rate along which ever directions are being strained
load_type::String = "constant_volume_shear"

# Set the time integration parameters
tmax::Float64 = 100.0  # Maximum integration time
h_step::Float64 = 0.05  # Time step size
n_timesteps::Int = Int(ceil(tmax/h_step))  # Number of time steps

# Set the vector that does transposition of a 9x1 vector as if we had transposed a 3x3 matrix
transpose_9x1 = [1; 4; 7; 2; 5; 8; 3; 6; 9]

# Optimisation parameters for finding the value of Λ
const Λmax_limit::Float64 = 200.0  # Largest wavelength to consider for localisation
const optimisation_iterations::Int = 20  # Number of iterations for the optimisation solver
const optimisation_x_tol::Float64 = 0.00001  # Tolerance of the optimisation solver in the x direction (Λ)

# Get the directory where this script file is located and build the absolute path
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels
data_dir = joinpath(project_root, "data")

# Set the save file for the data in Julia's version of pickling
subfolder = "omega_" * @sprintf("%.1f", ω) * "_p_initial_" * @sprintf("%.1f", p_target)
save_folder = joinpath(data_dir, load_type, "original", subfolder)
# Make the folder if it doesn't exist
if !isdir(save_folder)
    mkpath(save_folder)
end
integration_save_filename = joinpath(save_folder, "integration_results.jld2")
