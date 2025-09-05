#!/bin/bash
# filepath: FEM_simulations.sh

# Set the MPI Python executable to be multithreaded
N_THREADS=10
MPI_PYTHON_EXEC="mpirun -n $N_THREADS python3"

# Set the virtual environment name
VENV_NAME="CBM_env"

# Initialise conda just in case it's not already
eval "$(conda shell.bash hook)"
conda init

# Activate the virtual environment in conda
conda activate $VENV_NAME

# Run the FEM simulations using nohup and writing to specified out and error files, and set to background mode, starting with the constant volume simulation
nohup $MPI_PYTHON_EXEC model_codes/FEM/1D_constant_volume.py > volume.out 2> volume_error.out &
# Once this simulation is complete, we can run the constant confining stress simulation
nohup $MPI_PYTHON_EXEC model_codes/FEM/1D_constant_confining_stress.py > stress.out 2> stress_error.out &

# Now run the xdmf extractor Julia code to get the data in a more workable format
julia ./model_codes/FEM/xdmf_extractor.jl

# Now run the cosine fitting Julia code to get the wavelength of the instability
julia ./model_codes/FEM/cosine_fitting.jl

# Deactivate the virtual environment
conda deactivate