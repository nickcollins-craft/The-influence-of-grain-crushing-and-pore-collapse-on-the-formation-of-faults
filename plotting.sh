#!/bin/bash
# filepath: plotting.sh

# Set Julia executable
JULIA_EXEC="julia"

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
    safe_include("grain_dilation_crushing_concept.jl")
    safe_include("grain_dilation_crushing_concept.jl")
    safe_include("breakage_definition_plot.jl")
    safe_include("calibrated_yield_surface_plot.jl")
    safe_include("calibrated_yield_surfaces_varying_B_and_chi.jl")
    safe_include("zeta_sensitivity_yield_surfaces.jl")
    safe_include("chi_sensitivity_integration_constant_volume_plot.jl")
    safe_include("chi_sensitivity_integration_constant_confining_stress_plot.jl")
    safe_include("chi_sensitivity_localisation_plot.jl")
    safe_include("p_sensitivity_integration_constant_volume_plot.jl")
    safe_include("p_sensitivity_integration_constant_confining_stress_plot.jl")
    safe_include("p_sensitivity_localisation_plot.jl")
    safe_include("spatio_temporal_summary.jl")
    safe_include("LSA_vs_FEM_plot.jl")
    safe_include("illustrative_spatial_distribution_constant_confining_stress.jl")
    safe_include("FEM_material_comparison.jl")
    safe_include("permeability_cross_sections.jl")
    safe_include("permeability_at_centre.jl")
    safe_include("representative_cosine_fitting.jl")

    println("Finished plotting figures")
'