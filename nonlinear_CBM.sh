#!/bin/bash
# filepath: nonlinear_CBM.sh

# Copyright (C) 2025 Nicholas Anton Collins-Craft
#
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>."""

# Set the Julia executable to be multithreaded and to use the local project
N_THREADS=6
JULIA_EXEC="julia +1.11.6 -t $N_THREADS --project=CBMProject"

# Function to update parameters in the material_parameters.jl file
backup_and_update_parameters() {
    local load_type=$1
    local p_target=$2
    local chi_nought=$3
    local strain_rate=$4
    local phi_adjust=$5

    local param_file="./model_codes/nonlinear/nonlinear_CBM_material_parameters.jl"
    local backup_file="./model_codes/nonlinear/nonlinear_CBM_material_parameters_backup.jl"

    # Create backup if it doesn't exist
    if [ ! -f "$backup_file" ]; then
        cp "$param_file" "$backup_file"
        echo "Created backup of original parameters file"
    fi
    
    # Restore from backup
    cp "$backup_file" "$param_file"
    
    # Now apply our specific changes
    sed -i "s/^load_type::String = .*/load_type::String = \"$load_type\"/" "$param_file" 2>/dev/null
    sed -i "s/^p_target::Float64 = .*/p_target::Float64 = $p_target/" "$param_file"
    sed -i "s/^χ_nought::Float64 = .*/χ_nought::Float64 = $chi_nought/" "$param_file"
    sed -i "s/^γ_t_dot_applied::Float64 = .*/γ_t_dot_applied::Float64 = $strain_rate/" "$param_file"
    sed -i "s/^const φ_adjust = .*/const φ_adjust = $phi_adjust/" "$param_file"
}

# Function to run a single simulation and the accompanying LSA
run_simulation_and_LSA() {
    local load_type=$1
    local p_target=$2
    local chi_nought=$3
    local strain_rate=$4
    local phi_adjust=$5

    echo "Running simulation: load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"

    # Update parameters
    backup_and_update_parameters "$load_type" "$p_target" "$chi_nought" "$strain_rate" "$phi_adjust"
    
    # Run the element integration
    echo "Running element integration"
    $JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_element_integration.jl
    if [ $? -ne 0 ]; then
        echo "ERROR: Element integration failed for load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
        return 1
    fi
    
    # Run the incremental matrices calculation
    echo "Running incremental matrices calculation"
    $JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_incremental_matrices.jl
    if [ $? -ne 0 ]; then
        echo "ERROR: Incremental matrices calculation failed for load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
        return 1
    fi

    # Run the linear stability analysis
    echo "Running linear stability analysis"
    $JULIA_EXEC ./model_codes/bifurcation/nonlinear_horizontal_band_time_bifurcation.jl
    if [ $? -ne 0 ]; then
        echo "ERROR: Linear stability analysis failed for load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
        return 1
    fi

    echo "Completed simulation: load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
    echo "----------------------------------------"
}

# Function to run a single simulation without LSA
run_simulation() {
    local load_type=$1
    local p_target=$2
    local chi_nought=$3
    local strain_rate=$4
    local phi_adjust=$5

    echo "Running simulation: load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"

    # Update parameters
    backup_and_update_parameters "$load_type" "$p_target" "$chi_nought" "$strain_rate" "$phi_adjust"
    
    # Run the element integration
    echo "Running element integration"
    $JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_element_integration.jl
    if [ $? -ne 0 ]; then
        echo "ERROR: Element integration failed for load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
        return 1
    fi

    echo "Completed simulation: load_type=$load_type, p_target=$p_target, chi_nought=$chi_nought"
    echo "----------------------------------------"
}

# Add cleanup function to restore original parameters at the end
cleanup() {
    local param_file="./model_codes/nonlinear/nonlinear_CBM_material_parameters.jl"
    local backup_file="./model_codes/nonlinear/nonlinear_CBM_material_parameters_backup.jl"

    if [ -f "$backup_file" ]; then
        cp "$backup_file" "$param_file"
        echo "Restored original parameters file, deleting backup file"
        rm "$backup_file"
    fi
}

# Set trap to ensure cleanup happens even if script is interrupted
trap cleanup EXIT

# Make sure the Julia environment is instantiated
$JULIA_EXEC -e '
    using Pkg
    Pkg.instantiate()
'

# Start by displaying the calibration values we are using
echo "Recalculating the calibrated values of Ec, varphi and c:"
$JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_calibration.jl
if [ $? -ne 0 ]; then
    echo "ERROR: Calibration failed"
    exit 1
fi

# Then start the data output by calculating the yield surface points corresponding to calibration data
echo "Calculating yield surface points calibrated directly against data"
$JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_calibrated_yield_surface_pq_calculation.jl
if [ $? -ne 0 ]; then
    echo "ERROR: Yield surface calculation for calibration data failed"
    exit 1
fi

# Then calculate the yield surface based on the central parameters and the their varation
echo "Calculating yield surface points based on central parameters and sensitivity"
$JULIA_EXEC ./model_codes/nonlinear/nonlinear_CBM_yield_surface_pq_calculation.jl
if [ $? -ne 0 ]; then
    echo "ERROR: Yield surface calculation for central parameters and sensitivity failed"
    exit 1
fi

# Main execution
echo "Starting CBM parameter study simulations..."
echo "=========================================="

# Define the load types to run
LOAD_TYPES=("constant_volume_shear" "constant_confining_stress_shear")

# Loop through each load type
for load_type in "${LOAD_TYPES[@]}"; do
    echo "Processing load type: $load_type"
    
    # Set all strain rates to 0.002
    STRAIN_RATE=0.002
    # Set φ_adjust to false for all simulations
    PHI_ADJUST=false
    # First set: varying p_target with χ_nought = 0.5
    echo "Running p_target variation (chi_nought = 0.5)..."
    CHI_FIXED=0.5
    P_TARGET_VALUES=(100 150 200 250 300)
    
    for p_target in "${P_TARGET_VALUES[@]}"; do
        run_simulation_and_LSA "$load_type" "$p_target" "$CHI_FIXED" "$STRAIN_RATE" "$PHI_ADJUST"
        if [ $? -ne 0 ]; then
            echo "Simulation failed, continuing with next parameter set..."
        fi
    done
    
    # Second set: varying χ_nought with p_target = 200
    echo "Running chi_nought variation (p_target = 200)..."
    P_TARGET_FIXED=200
    CHI_VALUES=(0.0 0.25 0.75 1.0)
    
    for CHI_NOUGHT in "${CHI_VALUES[@]}"; do
        run_simulation_and_LSA "$load_type" "$P_TARGET_FIXED" "$CHI_NOUGHT" "$STRAIN_RATE" "$PHI_ADJUST"
        if [ $? -ne 0 ]; then
            echo "Simulation failed, continuing with next parameter set..."
        fi
    done
done

# Now do the drained triaxial tests
echo "Processing drained triaxial tests"
CHI_FIXED=0.44
STRAIN_RATE=0.0012
PHI_ADJUST=true
P_TARGET_VALUES=(120 180 250 300 350)
for p_target in "${P_TARGET_VALUES[@]}"; do
    run_simulation "drained_triaxial" "$p_target" "$CHI_FIXED" "$STRAIN_RATE" "$PHI_ADJUST"
    if [ $? -ne 0 ]; then
        echo "Simulation failed, continuing with next parameter set..."
    fi
done

echo "=========================================="
echo "All simulations completed!"