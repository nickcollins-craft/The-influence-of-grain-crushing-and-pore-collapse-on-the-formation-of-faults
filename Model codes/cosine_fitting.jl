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
folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_100_elements/"
file_name = folder_name * "processed_file.jld2"
data = load(file_name)

# Try fitting on B
B = data["B"]
x = collect(range(-50/2, 50/2, size(B, 1)))
println("x = ", x)
y = B[:, end]  # Take the last row for fitting
println("y = ", y)
p0 = [1.0, 2π/100.0, 0.0, 0.0]  # Initial guess for parameters [A, ω, φ, c]
p_opt, minf = fit_cosine(x, y, p0)
# Print the optimized parameters and the final cost
println("Optimized parameters: ", p_opt)
println("Final cost: ", minf)

