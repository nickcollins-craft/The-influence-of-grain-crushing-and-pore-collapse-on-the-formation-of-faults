# This is a code to check my analytic solution to the evolution of φ under purely elastic loading
import Plots

# Set the parameters
φ_0 = 0.5
φ_min = 0.49
φ_Max = 0.51
ε_v_e_dot = 0.001
# The time step for forward Euler
Δt = 0.00001


# Write the χ function just to be sure
function χ(φ)
    return (φ - φ_min)/(φ_Max - φ_min)
end


# Now the helper constants
A = ε_v_e_dot*(1 + φ_min/(φ_Max - φ_min))
B = ε_v_e_dot/(φ_Max - φ_0)
dodoby = Complex((A/φ_0) - B)
C = (-1/A)*log(Complex((A/φ_0) - B))
println("exp(C) = ", exp(C))
readline()

# The analytic solution function in terms of t
function φ_analytic(t)
    φ_val = A/(((1/(exp(C)*exp(t)))^A) + B)
    return φ_val
end


# Create the time vector
t = 0:Δt:10

# Create the φ_analytic vector
φ_analytic_vec = real(φ_analytic.(t))

# Create the φ_numerical vector
φ_numerical = zeros(length(t))
φ_numerical[1] = φ_0
for i = 2:length(t)
    φ_numerical[i] = φ_numerical[i - 1] + Δt*ε_v_e_dot*(1 - χ(φ_numerical[i - 1]))*φ_numerical[i - 1]
end

# Plot the results
Plots.plot(t, φ_analytic_vec, label = "Analytic")
Plots.plot!(t, φ_numerical, label = "Numerical")
Plots.xlabel!("Time")
Plots.ylabel!("φ")
