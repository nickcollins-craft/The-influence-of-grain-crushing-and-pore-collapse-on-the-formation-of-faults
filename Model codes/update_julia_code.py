from juliacall import Main as jl
import juliapkg

# Demand a new verion of Julia
juliapkg.require_julia("1.11.5")
# Update Julia packages (unclear if this actually does an update)
#juliapkg.resolve(force=False, dry_run=False)
#juliapkg.update(dry_run=False)