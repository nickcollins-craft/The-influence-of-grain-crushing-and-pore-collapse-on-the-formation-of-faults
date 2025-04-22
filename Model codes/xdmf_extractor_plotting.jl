#= This is a file to postprocess simulations that are saved into .xdmf/hdf5 file format and extract the data for more formal plotting =#
using PyPlot
using LaTeXStrings
using EzXML, HDF5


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

    return T
end


# example usage:
xdmf = "/home/ncollins/Desktop/constant_volume_chi_0_p_200.xdmf"
data3d = read_xdmf_time_series(xdmf)


# Now create the spatial coordinates
x = -30:1:30
y = data3d[1, :, end]

width_in_inches = (8.27 - 2*1.5/2.54)
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.325*width_in_inches))
colour_map = get_cmap("viridis")

ax0 = plt.subplot(111)
ax0.plot(x, y, color=colour_map(0), linestyle="-", label=L"$\chi=0.5$")
#line = coloured_line_between_pts(x, y, dydx, ax2; linewidth=2, cmap="viridis")

ax0.set_xlim(-30, 30)
#ax2.set_ylim(-1.1, 1.1)

plt.show()