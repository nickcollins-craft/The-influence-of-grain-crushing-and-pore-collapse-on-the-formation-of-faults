#= This is a code to fit a cosine to the results of a finite element simulation to obtain the width of the shear band (possibly multiple) =#
using FileIO
using JLD2
using NLopt


# Define the cosine function
function cosine_func(p, x)
    A, ω, φ = p
    cos_curve = A*cos.(ω*x .+ φ)
    # Anything outside the plus/minus π/2 range is set to zero
    cos_curve[abs.(ω*x .+ φ) .> π/2] .= 0.0
    return cos_curve
end


# Define the cost function to minimize
function cost_function(p, grad, x, y)
    residuals = y .- cosine_func(p, x)
    return sum(residuals.^2)
end


# Load the data from the JLD2 file
folder_name = "/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"
file_name = folder_name * "processed_file.jld2"
data = load(file_name)

# Try fitting on B
B = data["B"]
x = collect(range(-50/2, 50/2, size(B, 1)))
y = B[:, end]  # Take the last row for fitting
p0 = [1.0, 2π/100.0, 0.0]  # Initial guess for parameters [A, ω, φ]
println("fit cosine(x, y, p0): ", fit_cosine(x, y, p0))
#p_opt, minf = fit_cosine(x, y, p0)
# Print the optimized parameters and the final cost
#println("Optimized parameters: ", p_opt)
#println("Final cost: ", minf)

