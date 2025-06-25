from juliacall import Main as jl
import juliapkg

# Demand a new verion of Julia
#juliapkg.require_julia("1.11.5")
# Update Julia packages (unclear if this actually does an update)
#juliapkg.resolve(force=False, dry_run=False)
#juliapkg.update(dry_run=False)
juliapkg.add("LinearAlgebra", "37e2e46d-f89d-539d-b4ee-838fcccc9c8e")
juliapkg.add("ForwardDiff", "f6369f11-7733-5829-9624-2563aa707210")
juliapkg.add("NonlinearSolve", "8913a72c-1f9b-4ce2-8d82-65094dcecaec")
juliapkg.add("PreallocationTools","d236fae5-4411-538c-8e31-a6e3d9e00b46")
juliapkg.add("NaNMath", "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3")
