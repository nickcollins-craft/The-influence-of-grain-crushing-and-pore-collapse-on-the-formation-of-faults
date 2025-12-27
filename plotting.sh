#!/bin/bash
# filepath: plotting.sh

# Copyright (C) 2025 Nicholas Anton Collins-Craft
#
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>."""

# Set Julia executable
JULIA_EXEC="julia +1.11.6 --project=CBMProject"

# Change the directory
cd plotting_codes

# Execute Julia commands within the REPL environment
$JULIA_EXEC -e '
    println("Beginning to plot figures")
    
    # Function to safely include files
    function safe_include(filepath)
        try
            include(filepath)
            println("✓ Successfully executed: $filepath")
        catch e
            println("✗ Error in $filepath: $e")
        end
    end
    
    # Call the first code twice because, often the LaTeX fails to load correctly the first time
    safe_include("breakage_definition_plot.jl")
    safe_include("breakage_definition_plot.jl")
    safe_include("calibrated_yield_surface_plot.jl")
    safe_include("calibrated_yield_surfaces_varying_B_and_chi.jl")
    safe_include("zeta_sensitivity_yield_surfaces.jl")
    safe_include("drained_triaxial_comparison_with_experiments_plot.jl")
    safe_include("chi_sensitivity_integration_constant_volume_plot.jl")
    safe_include("chi_sensitivity_integration_constant_confining_stress_plot.jl")
    safe_include("chi_sensitivity_localisation_plot.jl")
    safe_include("p_sensitivity_integration_constant_volume_plot.jl")
    safe_include("p_sensitivity_integration_constant_confining_stress_plot.jl")
    safe_include("p_sensitivity_localisation_plot.jl")
    safe_include("spatio_temporal_summary.jl")
    safe_include("LSA_vs_FEM_plot.jl")
    safe_include("permeability_cross_sections.jl")
    safe_include("permeability_at_centre.jl")
    safe_include("high_zeta_permeability.jl")
    safe_include("illustrative_spatial_distribution_constant_confining_stress.jl")
    safe_include("FEM_material_comparison.jl")
    safe_include("representative_cosine_fitting.jl")
    safe_include("chi_sensitivity_integration_constant_volume_supplemental_plot.jl")
    safe_include("p_sensitivity_integration_constant_volume_supplemental_plot.jl")
    safe_include("chi_sensitivity_integration_constant_confining_stress_supplemental_plot.jl")
    safe_include("p_sensitivity_integration_constant_confining_stress_supplemental_plot.jl")
    safe_include("FEM_material_comparison_supplemental_plot.jl")

    println("Finished plotting figures")
'