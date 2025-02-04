using ForwardDiff
using NonlinearSolve
using PreallocationTools
using NaNMath
include("nonlinear_material_parameters.jl")
include("nonlinear_model_functions.jl")
include("lsa_functions.jl")


# This file 