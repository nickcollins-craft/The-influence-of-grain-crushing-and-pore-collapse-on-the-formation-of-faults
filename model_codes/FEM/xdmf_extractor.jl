#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a file to postprocess simulations that are saved into .xdmf/hdf5 file format and extract the data for more formal plotting =#
using EzXML, HDF5
using FileIO
using JLD2
using ProgressMeter


# Define a function that reads an xdmf file representing a time series
function read_xdmf_time_series(xdmf_file::String)
    # Parse the XML
    doc = EzXML.readxml(xdmf_file)
    root = EzXML.root(doc)

    # Find all DataItem nodes under Attribute Name="State_Variables"
    nodes = EzXML.findall("//Attribute[@Name='State_Variables']/DataItem", root)
    if isempty(nodes)
        error("no <Attribute Name='State_Variables'> found in $xdmf_file")
    end

    # Read each slice into a 2D array
    slices = Vector{Any}(undef, length(nodes))
    for (i, di) in enumerate(nodes)
        text = strip(EzXML.nodecontent(di))
        parts = split(text, ":", limit=2)
        h5file = parts[1]
        dataset = length(parts)>1 ? parts[2] : "/State_Variables"
        h5path = joinpath(dirname(xdmf_file), h5file)
        slices[i] = h5read(h5path, dataset)
    end

    # Stack into a 3D array along the time dimension
    A1 = slices[1]
    (n1, n2) = size(A1)
    nt = length(slices)
    T = similar(A1, eltype(A1), n1, n2, nt)
    for i in 1:nt
        T[:, :, i] = slices[i]
    end

    # Also extract the time steps from the XDMF file
    time_nodes = EzXML.findall("//Time", root)
    time_steps = Vector{Float64}(undef, length(time_nodes))
    for (i, node) in enumerate(time_nodes)
        time_steps[i] = parse(Float64, node["Value"])
    end
    return T, time_steps
end


# Now, we get the data from the xdmf file
bc_list = ["constant_volume", "constant_confining_stress"]
χ_posttag = "_p_200"
χ_centre = "zeta_0_5_chi_"
χ_list = ["0_0", "0_25", "0_5", "0_75", "1_0"]
p_centre = "zeta_0_5_chi_0_5_p_"
p_list = ["100", "150", "200", "250", "300"]
progress = Progress(length(bc_list)*(length(χ_list) + length(p_list)) + 1, color=:white)
for bc_type in bc_list
    script_dir = @__DIR__
    project_root = dirname(dirname(script_dir))  # Go up two levels
    data_dir = joinpath(project_root, "data", "FEM")
    # Construct the folder pretag depending on the boundary conditions
    folder_pretag = data_dir * "/" * bc_type * "/" * bc_type * "_"

    # Loop through the different χ values
    for χ in χ_list
        # Construct the folder name appropriately
        folder_centre = χ_centre * χ
        folder_name = folder_pretag * folder_centre * χ_posttag
        file_name = joinpath(folder_name, bc_type * "_" * χ_centre * χ * χ_posttag * ".xdmf")

        # Load the data
        data3d, time_vec = read_xdmf_time_series(file_name)

        # Extract the data into terms with clear names
        τ_e = data3d[1:9, :, :]
        μ = data3d[10:18, :, :]
        η = data3d[19, :, :]
        p_t = data3d[20, :, :]
        EB = data3d[21, :, :]
        τ = data3d[22:30, :, :]
        p_e = data3d[31, :, :]
        s_e = data3d[32:40, :, :]
        μ_p = data3d[41, :, :]
        m = data3d[42:50, :, :]
        l_e = data3d[51, :, :]
        q = data3d[52, :, :]
        φmin = data3d[53, :, :]
        φmax = data3d[54, :, :]
        χ = data3d[55, :, :]
        F = data3d[56, :, :]
        β_Lode = data3d[57, :, :]
        M_0 = data3d[58, :, :]
        M = data3d[59, :, :]
        y = data3d[60, :, :]
        ω = data3d[61, :, :]
        e_p_bar = data3d[62:70, :, :]
        κ_p_bar = data3d[71:79, :, :]
        φ_p_bar = data3d[80, :, :]
        B_bar = data3d[81, :, :]
        γ_p_bar = data3d[82:90, :, :]
        γ_e = data3d[91:99, :, :]
        κ_e = data3d[100:108, :, :]
        ρ = data3d[109, :, :]
        φ = data3d[110, :, :]
        B = data3d[111, :, :]
        λ = data3d[112, :, :]
        γ_t = data3d[113:121, :, :]
        κ_t = data3d[122:130, :, :]
        γ_p = data3d[131:139, :, :]
        κ_p = data3d[140:148, :, :]
        ε_v_e = data3d[149, :, :]
        e_e = data3d[150:158, :, :]
        z_e = data3d[159:167, :, :]
        γ_s = data3d[168, :, :]
        ε_v_t = data3d[169, :, :]
        e_t = data3d[170:178, :, :]
        z_t = data3d[179:187, :, :]
        γ_s_t = data3d[188, :, :]
        ε_v_p = data3d[189, :, :]
        e_p = data3d[190:198, :, :]
        z_p = data3d[199:207, :, :]
        γ_s_p = data3d[208, :, :]
        tortuosity = data3d[209, :, :]
        d_H = data3d[210, :, :]
        permeability = data3d[211, :, :]

        # Save the data, using a dictionary to preserve the ease of access
        save(joinpath(folder_name, "processed_file.jld2"), Dict(
            "τ_e"=>τ_e, "μ"=>μ, "η"=>η, "p_t"=>p_t, "EB"=>EB, "τ"=>τ, "p_e"=>p_e, "s_e"=>s_e, "μ_p"=>μ_p, "m"=>m, "l_e"=>l_e, "q"=>q, "φmin"=>φmin, "φmax"=>φmax, "χ"=>χ, "F"=>F, "β_Lode"=>β_Lode, "M_0"=>M_0, "M"=>M, "y"=>y, "ω"=>ω, "e_p_bar"=>e_p_bar, "κ_p_bar"=>κ_p_bar, "φ_p_bar"=>φ_p_bar, "B_bar"=>B_bar, "γ_p_bar"=>γ_p_bar, "γ_e"=>γ_e, "κ_e"=>κ_e, "ρ"=>ρ, "φ"=>φ, "B"=>B, "λ"=>λ, "γ_t"=>γ_t, "κ_t"=>κ_t, "γ_p"=>γ_p, "κ_p"=>κ_p, "ε_v_e"=>ε_v_e, "e_e"=>e_e, "z_e"=>z_e, "γ_s"=>γ_s, "ε_v_t"=>ε_v_t, "e_t"=>e_t, "z_t"=>z_t, "γ_s_t"=>γ_s_t, "ε_v_p"=>ε_v_p, "e_p"=>e_p, "z_p"=>z_p, "γ_s_p"=>γ_s_p, "tortuosity"=>tortuosity, "d_H"=>d_H, "permeability"=>permeability, "time_vec"=>time_vec
            ))

        # Update the progress meter
        next!(progress)
    end

    # Loop through the different p values
    for p in p_list
        # Construct the folder name appropriately
        folder_centre = p_centre * p
        folder_name = folder_pretag * folder_centre * "/"
        file_name = joinpath(folder_name, bc_type * "_" * p_centre * p * ".xdmf")

        # Load the data
        data3d, time_vec = read_xdmf_time_series(file_name)

        # Extract the data into terms with clear names
        τ_e = data3d[1:9, :, :]
        μ = data3d[10:18, :, :]
        η = data3d[19, :, :]
        p_t = data3d[20, :, :]
        EB = data3d[21, :, :]
        τ = data3d[22:30, :, :]
        p_e = data3d[31, :, :]
        s_e = data3d[32:40, :, :]
        μ_p = data3d[41, :, :]
        m = data3d[42:50, :, :]
        l_e = data3d[51, :, :]
        q = data3d[52, :, :]
        φmin = data3d[53, :, :]
        φmax = data3d[54, :, :]
        χ = data3d[55, :, :]
        F = data3d[56, :, :]
        β_Lode = data3d[57, :, :]
        M_0 = data3d[58, :, :]
        M = data3d[59, :, :]
        y = data3d[60, :, :]
        ω = data3d[61, :, :]
        e_p_bar = data3d[62:70, :, :]
        κ_p_bar = data3d[71:79, :, :]
        φ_p_bar = data3d[80, :, :]
        B_bar = data3d[81, :, :]
        γ_p_bar = data3d[82:90, :, :]
        γ_e = data3d[91:99, :, :]
        κ_e = data3d[100:108, :, :]
        ρ = data3d[109, :, :]
        φ = data3d[110, :, :]
        B = data3d[111, :, :]
        λ = data3d[112, :, :]
        γ_t = data3d[113:121, :, :]
        κ_t = data3d[122:130, :, :]
        γ_p = data3d[131:139, :, :]
        κ_p = data3d[140:148, :, :]
        ε_v_e = data3d[149, :, :]
        e_e = data3d[150:158, :, :]
        z_e = data3d[159:167, :, :]
        γ_s = data3d[168, :, :]
        ε_v_t = data3d[169, :, :]
        e_t = data3d[170:178, :, :]
        z_t = data3d[179:187, :, :]
        γ_s_t = data3d[188, :, :]
        ε_v_p = data3d[189, :, :]
        e_p = data3d[190:198, :, :]
        z_p = data3d[199:207, :, :]
        γ_s_p = data3d[208, :, :]
        tortuosity = data3d[209, :, :]
        d_H = data3d[210, :, :]
        permeability = data3d[211, :, :]

        # Save the data, using a dictionary to preserve the ease of access
        save(joinpath(folder_name, "processed_file.jld2"), Dict(
            "τ_e"=>τ_e, "μ"=>μ, "η"=>η, "p_t"=>p_t, "EB"=>EB, "τ"=>τ, "p_e"=>p_e, "s_e"=>s_e, "μ_p"=>μ_p, "m"=>m, "l_e"=>l_e, "q"=>q, "φmin"=>φmin, "φmax"=>φmax, "χ"=>χ, "F"=>F, "β_Lode"=>β_Lode, "M_0"=>M_0, "M"=>M, "y"=>y, "ω"=>ω, "e_p_bar"=>e_p_bar, "κ_p_bar"=>κ_p_bar, "φ_p_bar"=>φ_p_bar, "B_bar"=>B_bar, "γ_p_bar"=>γ_p_bar, "γ_e"=>γ_e, "κ_e"=>κ_e, "ρ"=>ρ, "φ"=>φ, "B"=>B, "λ"=>λ, "γ_t"=>γ_t, "κ_t"=>κ_t, "γ_p"=>γ_p, "κ_p"=>κ_p, "ε_v_e"=>ε_v_e, "e_e"=>e_e, "z_e"=>z_e, "γ_s"=>γ_s, "ε_v_t"=>ε_v_t, "e_t"=>e_t, "z_t"=>z_t, "γ_s_t"=>γ_s_t, "ε_v_p"=>ε_v_p, "e_p"=>e_p, "z_p"=>z_p, "γ_s_p"=>γ_s_p, "tortuosity"=>tortuosity, "d_H"=>d_H, "permeability"=>permeability, "time_vec"=>time_vec
            ))
        
        # Update the progress meter
        next!(progress)
    end
end

# Now do the ζ = 1, χ = 0.5, p = 200 MPa case
script_dir = @__DIR__
project_root = dirname(dirname(script_dir))  # Go up two levels
data_dir = joinpath(project_root, "data", "FEM")
# Construct the folder pretag depending on the boundary conditions
folder_name = data_dir * "/constant_volume/constant_volume_zeta_1_0_chi_0_5_p_200/"
file_name = joinpath(folder_name, "constant_volume_zeta_1_0_chi_0_5_p_200.xdmf")
data3d, time_vec = read_xdmf_time_series(file_name)

# Extract the data into terms with clear names
τ_e = data3d[1:9, :, :]
μ = data3d[10:18, :, :]
η = data3d[19, :, :]
p_t = data3d[20, :, :]
EB = data3d[21, :, :]
τ = data3d[22:30, :, :]
p_e = data3d[31, :, :]
s_e = data3d[32:40, :, :]
μ_p = data3d[41, :, :]
m = data3d[42:50, :, :]
l_e = data3d[51, :, :]
q = data3d[52, :, :]
φmin = data3d[53, :, :]
φmax = data3d[54, :, :]
χ = data3d[55, :, :]
F = data3d[56, :, :]
β_Lode = data3d[57, :, :]
M_0 = data3d[58, :, :]
M = data3d[59, :, :]
y = data3d[60, :, :]
ω = data3d[61, :, :]
e_p_bar = data3d[62:70, :, :]
κ_p_bar = data3d[71:79, :, :]
φ_p_bar = data3d[80, :, :]
B_bar = data3d[81, :, :]
γ_p_bar = data3d[82:90, :, :]
γ_e = data3d[91:99, :, :]
κ_e = data3d[100:108, :, :]
ρ = data3d[109, :, :]
φ = data3d[110, :, :]
B = data3d[111, :, :]
λ = data3d[112, :, :]
γ_t = data3d[113:121, :, :]
κ_t = data3d[122:130, :, :]
γ_p = data3d[131:139, :, :]
κ_p = data3d[140:148, :, :]
ε_v_e = data3d[149, :, :]
e_e = data3d[150:158, :, :]
z_e = data3d[159:167, :, :]
γ_s = data3d[168, :, :]
ε_v_t = data3d[169, :, :]
e_t = data3d[170:178, :, :]
z_t = data3d[179:187, :, :]
γ_s_t = data3d[188, :, :]
ε_v_p = data3d[189, :, :]
e_p = data3d[190:198, :, :]
z_p = data3d[199:207, :, :]
γ_s_p = data3d[208, :, :]
tortuosity = data3d[209, :, :]
d_H = data3d[210, :, :]
permeability = data3d[211, :, :]

# Save the data, using a dictionary to preserve the ease of access
save(joinpath(folder_name, "processed_file.jld2"), Dict(
    "τ_e"=>τ_e, "μ"=>μ, "η"=>η, "p_t"=>p_t, "EB"=>EB, "τ"=>τ, "p_e"=>p_e, "s_e"=>s_e, "μ_p"=>μ_p, "m"=>m, "l_e"=>l_e, "q"=>q, "φmin"=>φmin, "φmax"=>φmax, "χ"=>χ, "F"=>F, "β_Lode"=>β_Lode, "M_0"=>M_0, "M"=>M, "y"=>y, "ω"=>ω, "e_p_bar"=>e_p_bar, "κ_p_bar"=>κ_p_bar, "φ_p_bar"=>φ_p_bar, "B_bar"=>B_bar, "γ_p_bar"=>γ_p_bar, "γ_e"=>γ_e, "κ_e"=>κ_e, "ρ"=>ρ, "φ"=>φ, "B"=>B, "λ"=>λ, "γ_t"=>γ_t, "κ_t"=>κ_t, "γ_p"=>γ_p, "κ_p"=>κ_p, "ε_v_e"=>ε_v_e, "e_e"=>e_e, "z_e"=>z_e, "γ_s"=>γ_s, "ε_v_t"=>ε_v_t, "e_t"=>e_t, "z_t"=>z_t, "γ_s_t"=>γ_s_t, "ε_v_p"=>ε_v_p, "e_p"=>e_p, "z_p"=>z_p, "γ_s_p"=>γ_s_p, "tortuosity"=>tortuosity, "d_H"=>d_H, "permeability"=>permeability, "time_vec"=>time_vec
    ))

# Update the progress meter
next!(progress)