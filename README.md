# The influence of grain crushing and pore collapse on the formation of faults

This software suite supports the paper [The influence of grain crushing and pore collapse on the formation of faults](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025JB033062), by N.A. Collins-Craft, I. Stefanou, J. Sulem & I. Einav. A version is also available on [HAL](https://hal.science/hal-05282559).

While this repository is the preferred method of obtaining the codes, they are also available as a [deposit](https://doi.org/10.5281/zenodo.17199355) on Zenodo, as well as the [data](https://doi.org/10.5281/zenodo.17199463) that was generated when we ran the simulations.

The codes in this repository were run on the Ubuntu 24.04 operating system and using the bash terminal, but they should run without difficulty on any Linux-based operating system. They may require some small modifications to run on Mac or with other terminals. Windows users are strongly encouraged to run the codes in a Windows Subsystem for Linux environment, as all commands and filepaths assume a Unix-like system.

## Installation

In order to run the codes in this repository, the user requires working installations of Python 3 and Julia 1.11.6. We recommend obtaining Python using a package manager such as [Conda](https://www.anaconda.com/download), [Mamba](https://mamba.readthedocs.io/en/latest/installation/mamba-installation.html) or [uv](https://docs.astral.sh/uv/guides/install-python/). For the purposes of the provided scripts we have assumed the usage of Conda, but these can be easily adapted if neeed be. We recommend obtaining Julia using [juliaup](https://julialang.org/install/). If possible, we recommend installing only Julia 1.11.6, and not installing any more recent versions of Julia.

Once Python and Julia are installed, and this repository is present on the user's computer (either by git clone or by downloading the Zenodo deposit), the codes within can be installed either manually or automatically. While we _strongly_ recommend automatic installation, the user is encouraged to read the documentation of the manual installation as well to ensure that they properly understand what has been installed and where.

### Manual installation

In order to run the codes in this repository, several different Python and Julia packages must be installed, in addition to the [Numerical Geolab](https://github.com/AlexSTA1993/numerical_geolab/tree/dev) software.  
Starting with the installation of Numerical Geolab, the repository must be cloned into a location of the user's choice (we recommend that this be done at the same level as this directory, so if this file is located at /path/to/parent_directory/The_influence_of_grain_crushing_and_pore_collapse_on_the_formation_of_faults/README.md, it is best to install Numerical Geolab at /path/to/parent_directory/numerical_geolab). This can be done by typing  

`cd /path/to/parent_directory`  
`git clone https://github.com/AlexSTA1993/numerical_geolab.git`  
`cd numerical_geolab`  
`git checkout ecad099c55f25d5e976c1be5d4a7331e61c859f0`  

This changes Numerical Geolab onto the dev branch and uses the appropriate commit with the necessary functionality to run these codes.  
Then, the user must enter the directory `numerical_geolab/Numerical_Geolab/ngeoFE` and modify the file `ngeo_parameters.py` so that the variable `umat_lib_path` has the correct path to the `numerical_geolab` directory. The `env_lib` variable points to the standard location of liblapack, but in the event the user has a non-standard installation it will also need to be modified to point to the correct location.  
Finally, the path to Numerical Geolab must be added to the `PYTHONPATH` variable in the user's .bashrc file. This can be achieved by adding the following lines to the end of that file:  

`export PYTHONPATH="/path/to/numerical_geolab/Numerical_Geolab:$PYTHONPATH"`  
`export PYTHONPATH="/path/to/numerical_geolab/geolab_materials:$PYTHONPATH"`  

where the user must insert the appropriate path to the numerical_geolab directory. Then, the user can ensure availability by closing and then reopening any terminals that are open, or by typing  

`source ~/.bashrc`  

in an already open terminal. 

The next step is to install the Julia environment. We ran the codes using Julia 1.11.6. The recommended installation method which will equip the environment with the exact package versions that we used is to start Julia's REPL and activate the CBMProject present in this folder by typing  

`julia +1.11.6`  
`]`  
`activate("CBMProject")`  
`instantiate()`  
`precompile()`  

This should download, install and precompile the exact packages that we used. However, the user can also install the packages listed in `./CBMProject/Project.toml` without enforcing the specific versions (of either Julia or the packages) by  

`julia`  
`]`  
`add CSV`  

and so on for each package, then running the activate (with a different environment name as preferred), instantiate and precompile commands as desired (the activate and instantiate commands are only required if creating an environment, this is not necessary if installing the packages into the base Julia). Alternatively, the relevant packages will be automatically precompiled the first time codes calling them are run. This completes the installation of the main Julia environment.  

The final step is to create a Python environment and install the appropriate files within. We ran the codes on Python 3.10.6, and this is the latest version on which the codes can be run due to the dependence of Numerical Geolab on FEniCS. We have provided a `spec-file.txt` in order to recreate the Python environment exactly. This can be done by typing 

`conda create --name name_of_your_env --file spec-file.txt`  

where the user can change `name_of_your_env` to their preferred environment name (throughout we assume the name `CBM_env`). Alternatively, the user can manually install FEniCS by following the instructions [here](https://anaconda.org/conda-forge/fenics), and then manually installing any other missing packages.  
Proper initialisation of Conda can be ensured by typing  

`eval "$(conda shell.bash hook)"`  
`conda init bash`  

although in general the codes should work without typing these lines. Then, install JuliaCall by typing  

`conda run -n CBM_env pip install juliacall==0.9.25`  

which will ensure the same version of the package that we used will be installed (enforcing the package version is strongly recommended, as this package is under active development and there is no guarantee future package versions will not break the commands that are used in this suite).  
Now the user must install a Julia environment within the Python environment (this is different from the Julia environment created previously). This can be achieved by typing the following commands:  

`export JULIA_DEPOT_PATH="$CONDA_PREFIX/share/julia"`  
`conda run -n CBM_env python -c "`  
`import juliacall`  
`import os`  
`os.environ['JULIA_DEPOT_PATH'] = os.path.join(os.environ['CONDA_PREFIX'], 'share', 'julia')`  
`jl = juliacall.Main`  
`import juliapkg`  
`juliapkg.resolve()`  
`jl.seval('using Pkg; Pkg.precompile()')`  
`"`  

Alternatively, the user can write a script to manually install the packages that are listed in `juliapkg.json`.  

This completes the installation of the Python and Julia packages necessary to replicate our simulations. The user can test their installation of Numerical Geolab if so desired by following the instructions of Numerical Geolab's README.rst (and ensuring that the Python environment into which FEniCS was installed is active with `conda activate insert_your_environment_name`).

### Automatic installation

Automatic installation can be achieved by typing the following commands:  

`chmod +x install.sh`  
`./install.sh`  

## Replication

In order to replicate the simulations that we have conducted, the user can either exploit automatic scripts (recommended) or run individual files.  

### Manual simulations

In order to replicate the single element simulations of the original model, the user can manually modify the parameters found in the file `./model_codes/original/original_CBM_material_parameters.jl` to reflect the desired set, and then run the following codes:  

`julia +1.11.6 -t X --project=CBMProject ./model_codes/original_codes/original_CBM_element_integration.jl`  
`julia +1.11.6 -t X --project=CBMProject ./model_codes/original_codes/original_CBM_element_incremental_matrices.jl`  
`julia +1.11.6 -t X --project=CBMProject ./model_codes/bifurcation/original_horizontal_band_time_bifurcation.jl`  

where `X` should be replaced with the desired number of threads, and `CBMProject` with the desired project name (if a different project is used, or `--project=CBMProject` can be removed entirely if running in the base Julia). The user can also manually edit the codes to change the assumed save location, which is otherwise within the folder `/data` present in this repository. This will conduct an integration of one set of material parameters, calculate the corresponding incremental matrices, then perform a linear stability analysis and obtain the acoustic tensor of the system.  

Then, to replicate the single element simulations of the new model, the user can manually modify the parameters found in the file `./model_codes/nonlinear/nonlinear_CBM_material_parameters.jl` to reflect the desired set, and then run the following codes:  

`julia +1.11.6 -t X --project=CBMProject ./model_codes/nonlinear/nonlinear_CBM_element_integration.jl`  
`julia +1.11.6 -t X --project=CBMProject ./model_codes/nonlinear_codes/nonlinear_CBM_element_incremental_matrices.jl`  
`julia +1.11.6 -t X --project=CBMProject ./model_codes/bifurcation/nonlinear_horizontal_band_time_bifurcation.jl`  

once again replacing `X` and `CBMProject` as required or desired. This will perform the same actions as for the original model, but using the new model presented in the paper that this code repository supports.

### Automatic simulations

The user should first modify the files `original_CBM.sh` and `nonlinear_CBM.sh` to change the line `N_THREADS=6` that is present in both, to either decrease or increase the number of threads (_N.B._ if more threads are requested than are available, the code will not run). Then, completely automated parametric studies of the old model and its comparison with experimental data can be performed by typing:  

`chmod +x original_CBM.sh`  
`./original_CBM.sh`  

and for the new model by typing:  

`chmod +x nonlinear_CBM.sh`  
`./nonlinear_CBM.sh`  

_N.B._ that the `chmod` commands only need to be run once, and do not need to be typed again if the shell scripts are run a second time. Each shell script will take some time (on the order of one to a few hours, depending on the user's CPU clock speed, the number of threads _etc._) to complete, but will provide a complete set of the sensitivity analyses conducted in the paper.

### Finite element simulations

The finite element simulations must be run one-by-one. _N.B._ that each will take on the order of hours to possibly multiple days (again depending on the user's clock speed, the number of processes allocated, whether other codes are running simultaneously _etc._). In general the constant confining stress simulations will complete faster than the constant volume simulations. The recommended way to run these simulations is to navigate to the corresponding directory with `cd ./model_codes/FEM`, and then type the following commands:  

`conda activate CBM_env`  
`nohup mpirun -np X python3 name_of_simulation.py > name_of_log_file.out 2> name_of_error_file.out &`  

where `X` should be replaced with the desired number of threads (_N.B._ this must be less than or equal to the available number of threads on the computer on which the simulation is run), `name_of_simulation.py` should be replaced with whichever simulation corresponds to the loading condition and parameter set of interest, and `name_of_log_file.out` and `name_of_error_file.out` should be replaced with convenient names that reflect the parameter set and loading condition. Running this command will make the simulation run as a background process, and so the terminal can be closed without losing any progress. It can take a little bit of time for the simulation to begin producing output in the log file, so it is recommended to pass the command  

`tail -f name_of_log_file.out`  

to show the outputs of the system as this will be automatically updated as they begin to be produced. If nothing occurs after a short period (of perhaps two minutes), the user is recommended to check the contents of the error file, using `tail`, `nano` or similar, to determine what (if any) is the source of the problem. In general the installation shell script should have pre-compiled the Julia environment that is called within the finite element codes, but juliacall is not always completely reliable, and so there may be some compilation of the relevant Julia packages that occurs on the first thread. This can disrupt the simulation, and so if the simulation appears to be stuck, it is recommended to allow any ongoing compilation to complete, then kill the simulation, remove the log and error files so that they are not contaminated with information from the previous simulation, and then start it again.  

After either the user has compled the replication of all finite element simulations, or has downloaded the data deposit from Zenodo and copied it into the relevant folders, the simulations can be post-processed. This can be achieved by typing  

`chmod +x FEM_postprocessing.sh`  
`./FEM_postprocessing.sh`  

or running the Julia codes individually by  

`julia +1.11.6 --project=CBMProject ./model_codes/FEM/xdmf_extractor.jl`  
`julia +1.11.6 --project=CBMProject ./model_codes/FEM/cosine_fitting.jl`

modifying the save and load paths to point to different directories, if required.

## Plotting

We also include the codes and images necessary to plot all of the figures present in the paper. These codes assume the presence of the complete data set in the `/data/` folder, so if the data is stored elsewhere the files will have to be modified in order to point to the correct locations. Once again, the plotting codes can be run manually and individually, or automatically using a shell script, which is the recommended approach. If the codes are run manually, it is strongly recommended to do so from within Julia's REPL, which can be done by typing:  
  
`julia +1.11.6 --project=CBMProject`  
`include("plotting_codes/name_of_code.jl")`  

where `name_of_code.jl` is replaced with the code of particular concern. _N.B._ that very often within the REPL, the first figure produced will not include the LaTeX elements correctly. As long as the REPL environment is maintained, simply re-running the code should produce a correct figure, and then each subsequent figure produced within the same REPL should be correct. In order to automatically produce the figures, the user should type  

`chmod +x plotting.sh`  
`./plotting.sh`  

Once again, if the script is re-run, there is no need to call `chmod` a second time.

## Uninstallation

If the user has finished with the codes in this repository, the Python environment can be removed by typing  

`conda remove -n CBM_env --all`

and accepting the prompts that appear. This will also remove the Julia environment built within the Python environment (but not the standalone Julia environment, which can simply be deleted like any other directory). The user should also remove the lines added to their .bashrc file in order to stop prepending the Numerical Geolab folders to the Python path.

## Citation, contact and copyright

Users of this software should cite the associated paper, and also each software listed above where appropriate.

Contact: nick[dot]collins-craft[at]murdoch[dot]edu[dot]au or ioannis[dot]stefanou[at]ensta[dot]fr

This software copyright © the authors 2025 and is provided under the GNU General Publice License v3.0.