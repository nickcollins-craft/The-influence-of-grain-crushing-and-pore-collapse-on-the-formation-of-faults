#!/bin/bash
# filepath: FEM_postprocessing.sh

# Run the xdmf extractor Julia code to get the data in a more workable format
julia --project=CBMProject ./model_codes/FEM/xdmf_extractor.jl

# Now run the cosine fitting Julia code to get the wavelength of the instability
julia --project=CBMProject ./model_codes/FEM/cosine_fitting.jl