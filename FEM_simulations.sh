#!/bin/bash
# filepath: FEM_simulations.sh

# Set the MPI Python executable to be multithreaded
N_THREADS=4
MPI_PYTHON_EXEC="mpirun -n $N_THREADS python3"

# Set the virtual environment name
VENV_NAME="CBM_env"

# Change to the right directory
cd model_codes/FEM

# Initialise conda just in case it's not already
eval "$(conda shell.bash hook)"
conda init

# Run the simulations in the background so that they can be monitored
{   # Activate the virtual environment in conda
    conda activate $VENV_NAME
    # Constant volume varying chi
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_0_p_200.py > volume_chi_0_0.out 2> volume_chi_0_0_error.out
    # Deactivate and reactivate to avoid any memory issues
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_25_p_200.py > volume_chi_0_25.out 2> volume_chi_0_25_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_200.py > volume_chi_0_5.out 2> volume_chi_0_5_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_75_p_200.py > volume_chi_0_75.out 2> volume_chi_0_75_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_1_0_p_200.py > volume_chi_1_0.out 2> volume_chi_1_0_error.out
    conda deactivate
    conda activate $VENV_NAME
    # Constant volume varying p
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_100.py > volume_p_100.out 2> volume_p_100_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_150.py > volume_p_150.out 2> volume_p_150_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_250.py > volume_p_250.out 2> volume_p_250_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_volume_FEM_zeta_0_5_chi_0_5_p_300.py > volume_p_300.out 2> volume_p_300_error.out
    conda deactivate
    conda activate $VENV_NAME
    # Constant confining stress varying chi
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_0_p_200.py > stress_chi_0_0.out 2> stress_chi_0_0_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_25_p_200.py > stress_chi_0_25.out 2> stress_chi_0_25_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_5_p_200.py > stress_chi_0_5.out 2> stress_chi_0_5_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_75_p_200.py > stress_chi_0_75.out 2> stress_chi_0_75_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_1_0_p_200.py > stress_chi_1_0.out 2> stress_chi_1_0_error.out
    conda deactivate
    conda activate $VENV_NAME
    # Constant confining stress varying p
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_5_p_100.py > stress_p_100.out 2> stress_p_100_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_5_p_150.py > stress_p_150.out 2> stress_p_150_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_5_p_250.py > stress_p_250.out 2> stress_p_250_error.out
    conda deactivate
    conda activate $VENV_NAME
    nohup $MPI_PYTHON_EXEC 1D_constant_confining_stress_zeta_0_5_chi_0_5_p_300.py > stress_p_300.out 2> stress_p_300_error.out
    conda deactivate
    
    # Now run the xdmf extractor Julia code to get the data in a more workable format
    julia xdmf_extractor.jl
    
    # Now run the cosine fitting Julia code to get the wavelength of the instability
    julia cosine_fitting.jl
} &

# Change back to the original directory
cd ../../