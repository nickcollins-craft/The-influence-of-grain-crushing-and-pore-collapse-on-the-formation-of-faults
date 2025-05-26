#= This is a code to fit a cosine to the results of a finite element simulation to obtain the width of the shear band (possibly multiple) =#
using FileIO
using JLD2
using NLopt


"""
    fit_cosine(x::Vector{Float64}, y::Vector{Float64}, p0::Vector{Float64})
Fit a cosine function to the data points (x, y) using the initial guess p0.
Returns the optimized parameters p and the final cost.
"""
function fit_cosine(x::Vector{Float64}, y::Vector{Float64}, p0::Vector{Float64})
    # Define the cosine function
    function cosine_func(p, x)
        A, ω, φ, c = p
        cos_curve = A*cos.(ω*x .+ φ) .+ c
        # Set all values outside the range of -π/2 to π/2 to 0.0
        cos_curve[ω*x .+ φ .< -π/2 .| ω*x .+ φ .> π/2] .= 0.0
        return cos_curve
    end

    # Define the cost function to minimize
    function cost_function(p, grad, x, y)
        residuals = y .- cosine_func(p, x)
        return sum(residuals.^2)
    end

    # Set up the optimization problem
    opt = NLopt.Opt(:LN_NELDERMEAD, length(p0))
    NLopt.set_min_objective(opt, cost_function, (x, y))
    NLopt.set_xtol_rel(opt, 1e-6)
    NLopt.set_maxeval(opt, 1000)

    # Perform the optimization
    (p_opt, minf) = NLopt.optimize(opt, p0)

    return p_opt, minf
end


# Load the data from the JLD2 file
data_file_name = "constant_volume_chi_0_p_200.jld2"
data = load("/scratch/ncc/data/FEM/constant_volume_chi_0_p_200.jld2", "data")

# Try fitting on B
B = data["B"]
x = collect(1:size(B, 2))
y = B[1, :]  # Take the first row for fitting
