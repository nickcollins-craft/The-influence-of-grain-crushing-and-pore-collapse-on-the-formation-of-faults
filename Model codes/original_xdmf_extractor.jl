#= This is a file to postprocess simulations that are saved into .xdmf/hdf5 file format and extract the data for more formal plotting =#
using EzXML, HDF5
using FileIO
using JLD2


"""
    read_xdmf_time_series(xdmf_file::String)

Parse the XDMF file, find all <DataItem> for the Attribute
Name="State_Variables" (one per time‐step), and return a 3D
array of shape (n_state_vars, n_points, n_time_steps).
"""
function read_xdmf_time_series(xdmf_file::String)
    # 1) parse XML
    doc  = EzXML.readxml(xdmf_file)
    root = EzXML.root(doc)

    # 2) find all DataItem nodes under Attribute Name="State_Variables"
    nodes = EzXML.findall("//Attribute[@Name='State_Variables']/DataItem", root)
    if isempty(nodes)
        error("no <Attribute Name='State_Variables'> found in $xdmf_file")
    end

    # 3) read each slice into a 2D array
    slices = Vector{Any}(undef, length(nodes))
    for (i, di) in enumerate(nodes)
        txt = strip(EzXML.nodecontent(di))
        parts = split(txt, ":", limit=2)
        h5file = parts[1]
        dataset = length(parts)>1 ? parts[2] : "/State_Variables"
        h5path = joinpath(dirname(xdmf_file), h5file)
        slices[i] = h5read(h5path, dataset)
    end

    # 4) stack into a 3D array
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
folder_name ="./reference_data/original_"#"/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"
xdmf = folder_name * "_constant_volume_omega_0_p_200.xdmf"
data3d, time_vec = read_xdmf_time_series(xdmf)

# Extract the data into terms with clear names
τ = data3d[1:9, :, :]
μ = data3d[10:18, :, :]
EB = data3d[19, :, :]
p = data3d[20, :, :]
s = data3d[21:29, :, :]
μ_p = data3d[30, :, :]
m = data3d[31:39, :, :]
l_e = data3d[40, :, :]
q = data3d[41, :, :]
y = data3d[42, :, :]
γ_p_bar = data3d[43:51, :, :]
κ_p_bar = data3d[52:60, :, :]
B_bar = data3d[61, :, :]
γ_e = data3d[62:70, :, :]
κ_e = data3d[71:79, :, :]
B = data3d[80, :, :]
λ = data3d[81, :, :]
γ_t = data3d[82:90, :, :]
κ_t = data3d[91:99, :, :]
γ_p = data3d[100:108, :, :]
κ_p = data3d[109:117, :, :]
ε_v_e = data3d[118, :, :]
e_e = data3d[119:127, :, :]
z_e = data3d[128:136, :, :]
γ_s = data3d[137, :, :]
ε_v_t = data3d[138, :, :]
e_t = data3d[139:147, :, :]
z_t = data3d[148:156, :, :]
γ_s_t = data3d[157, :, :]
ε_v_p = data3d[158, :, :]
e_p = data3d[159:167, :, :]
z_p = data3d[168:176, :, :]
γ_s_p = data3d[177, :, :]

# Save the data, using a dictionary to preserve the ease of access
save_path = folder_name * "processed_file.jld2"
save(save_path, Dict(
    "τ"=>τ, "μ"=>μ, "EB"=>EB, "p"=>p, "s"=>s, "μ_p"=>μ_p, "m"=>m, "l_e"=>l_e, "q"=>q, "y"=>y, "γ_p_bar"=>γ_p_bar, "κ_p_bar"=>κ_p_bar, "B_bar"=>B_bar, "γ_e"=>γ_e, "κ_e"=>κ_e, "B"=>B, "λ"=>λ, "γ_t"=>γ_t, "κ_t"=>κ_t, "γ_p"=>γ_p, "κ_p"=>κ_p, "ε_v_e"=>ε_v_e, "e_e"=>e_e, "z_e"=>z_e, "γ_s"=>γ_s, "ε_v_t"=>ε_v_t, "e_t"=>"e_t", "z_t"=>z_t, "γ_s_t"=>γ_s_t, "ε_v_p"=>ε_v_p, "e_p"=>e_p, "z_p"=>z_p, "γ_s_p"=>γ_s_p, "time_vec"=>time_vec
))