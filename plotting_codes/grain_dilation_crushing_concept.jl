#= Copyright (C) 2025 Nicholas Anton Collins-Craft

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.=#

#= This is a code to plot the conceptual difference between dilating grains and crushing grains =#
using PyPlot
using LaTeXStrings
using Images
using ImageFiltering


# Specify the save location
script_dir = @__DIR__
project_root = dirname(script_dir)  # Go up one level
figure_dir = joinpath(project_root, "images", "concept")
figure_filename = joinpath(figure_dir, "grain_dilation_crushing_concept.pdf")


# Write a function to smooth an image found at the location of img_path, with the given edge enhancements and gaussian factors
function smooth_image(img_path, edge_enhance_factor=0.3, gaussian_factor=0.5)
    # Load and process image
    img = load(img_path)
    
    # Convert to Array format that PyPlot can handle
    if eltype(img) <: Colorant
        img_array = channelview(img)
        if ndims(img_array) == 3 && size(img_array, 1) == 3
            img_array = permutedims(img_array, (3, 2, 1))
        elseif ndims(img_array) == 3 && size(img_array, 1) == 4
            img_array = permutedims(img_array[1:3, :, :], (3, 2, 1))
        end
    else
        img_array = Array(img)
    end
    
    img_float = Float64.(img_array)
    
    # Use bilateral-like filtering approach
    if ndims(img_float) == 3
        filtered = zeros(size(img_float))
        for i in 1:size(img_float, 3)
            # Light smoothing
            smooth_light = imfilter(img_float[:, :, i], Kernel.gaussian(gaussian_factor), "reflect")
            # Edge detection using Laplacian
            edges = imfilter(smooth_light, Kernel.Laplacian(), "reflect")
            # Enhance edges while keeping smooth areas smooth
            filtered[:, :, i] = smooth_light - edge_enhance_factor*edges
        end
    else
        smooth_light = imfilter(img_float, Kernel.gaussian(gaussian_factor), "reflect")
        edges = imfilter(smooth_light, Kernel.Laplacian(), "reflect")
        filtered = smooth_light - edge_enhance_factor*edges
    end
    
    # Clamp values to make sure they are in [0, 1]
    filtered = clamp.(filtered, 0.0, 1.0)
    
    return filtered
end


# Load and smooth the images
original_img = smooth_image(joinpath(figure_dir, "original_grains.png"), 0.3, 0.5)
dilated_img = smooth_image(joinpath(figure_dir, "dilated_grains.png"), 0.3, 0.5)
broken_img = smooth_image(joinpath(figure_dir, "broken_grains.png"), 0.3, 0.5)

# Set the matplotlib defaults to get the right font
matplotlib.pyplot.rc("text", usetex=true)
matplotlib.pyplot.rc("font", family="serif")
matplotlib.pyplot.rc("font", serif="Computer Modern Roman")

# Create figure and subplots
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig = figure(figsize=(width_in_inches, 0.65*width_in_inches))

# Original grains
ax1 = fig.add_axes([0.05, 0.35, 0.35, 0.35])
imshow(original_img)
axis("off")

# Dilated grains
ax2 = fig.add_axes([0.6, 0.55, 0.35, 0.35])
imshow(dilated_img)
axis("off")

# Broken grains
ax3 = fig.add_axes([0.6, 0.1, 0.35, 0.35])
imshow(broken_img)
axis("off")

# Add arrows and labels from original to transformations
# Arrow from original to dilated 
annotate("", xy=(0.65, 0.78), xytext=(0.38, 0.52), 
         xycoords="figure fraction", textcoords="figure fraction",
         arrowprops=Dict("arrowstyle"=>"->", "lw"=>2, "color"=>"black"))
text(0.515, 0.655, L"\textrm{Dilation}", fontsize=12, color="black",
     transform=fig.transFigure, ha="center", rotation=30)
# Arrow from original to broken
annotate("", xy=(0.65, 0.22), xytext=(0.38, 0.48),
         xycoords="figure fraction", textcoords="figure fraction", 
         arrowprops=Dict("arrowstyle"=>"->", "lw"=>2, "color"=>"black"))
text(0.515, 0.20, L"\textrm{Crushing}", fontsize=12, color="black",
     transform=fig.transFigure, ha="center", rotation=-30)

# Horizontal lines above and below dilated and broken grains
# Line above dilated grains
matplotlib.pyplot.plot([0.66, 0.885], [0.92, 0.92], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line above dilated grains
matplotlib.pyplot.plot([0.885, 0.87], [0.92, 0.93], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Line below dilated grains
matplotlib.pyplot.plot([0.66, 0.885], [0.53, 0.53], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line below dilated grains
matplotlib.pyplot.plot([0.66, 0.675], [0.53, 0.52], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Line above broken grains
matplotlib.pyplot.plot([0.66, 0.885], [0.47, 0.47], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line above broken grains
matplotlib.pyplot.plot([0.885, 0.87], [0.47, 0.48], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Line below broken grains
matplotlib.pyplot.plot([0.66, 0.885], [0.08, 0.08], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line below broken grains
matplotlib.pyplot.plot([0.66, 0.675], [0.08, 0.07], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)

# Tighten it
tight_layout()

# Save the figure
savefig(figure_filename)
