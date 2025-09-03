#!/bin/bash
# filepath: wksrunscript.sh

# Redirect all output to a log file so you can check progress later
exec > wksrunscript.log 2>&1

# Set to wait until the currently running job is completed
# Wait for job 899728 to complete
echo "$(date): Waiting for job 899728 to complete..."
while kill -0 899728 2>/dev/null; do
    echo "$(date): Job 899728 still running, checking again in 120 seconds..."
    sleep 120
done
echo "$(date): Job 899728 completed, starting new simulations..."

# Set the MPI Python executable to be multithreaded
N_THREADS=20
MPI_PYTHON_EXEC="mpirun -n $N_THREADS python3"

# Set the virtual environment name
VENV_NAME="fenicsproject"

# Initialize conda for this shell session
eval "$(conda shell.bash hook)"

# Activate the virtual environment in conda
conda activate $VENV_NAME

# Array of simulations to run sequentially
declare -a simulations=(
    "1D_constant_confining_stress_FEM_zeta_0_5_chi_0_75_p_200.py|stress_chi_75.out|stress_chi_75_error.out|stress_chi_75"
    "1D_constant_confining_stress_FEM_zeta_0_5_chi_0_5_p_150.py|stress_p_150.out|stress_p_150_error.out|stress_p_150"
    "1D_constant_confining_stress_FEM_zeta_0_5_chi_0_5_p_250.py|stress_p_250.out|stress_p_250_error.out|stress_p_250"
    "1D_constant_volume_FEM_zeta_0_5_chi_0_75_p_200.py|volume_chi_75.out|volume_chi_75_error.out|volume_chi_75"
    "1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_150.py|volume_p_150.out|volume_p_150_error.out|volume_p_150"
    "1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_250.py|volume_p_250.out|volume_p_250_error.out|volume_p_250"
)

# Run each simulation and wait for completion
for sim in "${simulations[@]}"; do
    IFS='|' read -r script output_file error_file description <<< "$sim"
    
    echo "$(date): Starting $description simulation..."
    nohup $MPI_PYTHON_EXEC "$script" > "$output_file" 2> "$error_file" &
    sim_pid=$!
    
    # Wait for this specific simulation to complete
    wait $sim_pid
    exit_code=$?
    
    if [ $exit_code -eq 0 ]; then
        echo "$(date): ✓ $description completed successfully"
    else
        echo "$(date): ✗ $description failed with exit code $exit_code - check $error_file for details"
        echo "$(date): Continuing with next simulation..."
    fi
done

echo "$(date): All simulations completed!"

# Deactivate the virtual environment
conda deactivate

echo "$(date): Script finished"