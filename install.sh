#!/bin/bash
# filepath: install.sh

# Copyright (C) 2025 Nicholas Anton Collins-Craft
#
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>."""

# Get the directory where this script is located
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Get the parent directory (one level above SCRIPT_DIR)
PARENT_DIR="$(dirname "$SCRIPT_DIR")"

# Change into the parent directory
cd "$PARENT_DIR"

# Software heritage permanent id of the Numerical Geolab revision is located at: https://archive.softwareheritage.org/swh:1:dir:0cdf8bb9499f9a10d4458df650f4c2f2bb3640be;origin=https://github.com/AlexSTA1993/numerical_geolab;visit=swh:1:snp:98f1a88c8a6128a66fd89cbb8b68ec02840e8dc1;anchor=swh:1:rev:ecad099c55f25d5e976c1be5d4a7331e61c859f0
# Clone Numerical Geolab and checkout the appropriate commit
git clone https://github.com/AlexSTA1993/numerical_geolab.git
cd numerical_geolab
git checkout ecad099c55f25d5e976c1be5d4a7331e61c859f0
# Navigate further down and set the umat lib path correctly within Numerical Geolab
cd Numerical_Geolab/ngeoFE
# Update the umat_lib_path in ngeo_parameters.py
sed -i "s|umat_lib_path = '/path/to/numerical_geolab/numerical_geolab_materials/UMATERIALS/'|umat_lib_path = '$PARENT_DIR/numerical_geolab/numerical_geolab_materials/UMATERIALS/'|" ngeo_parameters.py
# Now go back to the script directory
cd "$SCRIPT_DIR"
# Add Numerical Geolab to the PYTHONPATH
echo "" >> ~/.bashrc
echo "# This line added by the Numerical Geolab installation process" >> ~/.bashrc
echo "export PYTHONPATH=\"$PARENT_DIR/numerical_geolab/Numerical_Geolab:\$PYTHONPATH\"" >> ~/.bashrc
echo "export PYTHONPATH=\"$PARENT_DIR/numerical_geolab/geolab_materials:\$PYTHONPATH\"" >> ~/.bashrc
# Source .bashrc to apply the PATH change immediately
source ~/.bashrc

# Instantiate the Julia environment
JULIA_EXEC="julia +1.11.6"
$JULIA_EXEC -e '
    using Pkg
    Pkg.activate("CBMProject")
    Pkg.instantiate()
    Pkg.precompile()
'

# Now make the conda environment
conda create --name CBM_env --file spec-file.txt
eval "$(conda shell.bash hook)"
conda init bash
# Activate the environment and install JuliaCall
conda run -n CBM_env pip install juliacall==0.9.25

# Set up Julia environment for JuliaCall using juliapkg.json
echo "Setting up Julia environment for JuliaCall..."

# Configure JuliaCall to use the conda environment's Julia depot
export JULIA_DEPOT_PATH="$CONDA_PREFIX/share/julia"

# Initialize JuliaCall with the juliapkg.json configuration
conda run -n CBM_env python -c "
import juliacall
import os

# Set the Julia depot path to be within the conda environment
os.environ['JULIA_DEPOT_PATH'] = os.path.join(os.environ['CONDA_PREFIX'], 'share', 'julia')

# Initialize JuliaCall - this will read juliapkg.json and install packages
print('Initializing JuliaCall and installing Julia packages from juliapkg.json...')
jl = juliacall.Main

# Force installation of packages specified in juliapkg.json
import juliapkg
juliapkg.resolve()

# Precompile all packages in the JuliaCall environment
print('Precompiling Julia packages for JuliaCall...')
jl.seval('using Pkg; Pkg.precompile()')

print('Julia environment setup complete!')
"

# Verify the Julia environment is working
echo "Verifying Julia environment..."
conda run -n CBM_env python -c "
import juliacall
jl = juliacall.Main
print('Julia version:', jl.VERSION)
print('Available packages:')
jl.seval('using Pkg; Pkg.status()')
"

echo "Installation complete!"