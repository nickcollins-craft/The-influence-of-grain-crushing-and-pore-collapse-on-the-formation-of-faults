#= This is a code to plot the conceptual difference between dilating grains and crushing grains =#

using PyPlot
using LaTeXStrings
using Images, ImageFiltering


# Specify the save location
figure_folder = "../Images/concept/"
figure_filename = figure_folder * "grain_dilation_crushing_concept.pdf"


# Write a function to smooth an image found at the location of img_path
function smooth_image(img_path)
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
            smooth_light = imfilter(img_float[:, :, i], Kernel.gaussian(0.5), "reflect")
            # Edge detection using Laplacian
            edges = imfilter(smooth_light, Kernel.Laplacian(), "reflect")
            # Enhance edges while keeping smooth areas smooth
            filtered[:, :, i] = smooth_light - 0.3 * edges
        end
    else
        smooth_light = imfilter(img_float, Kernel.gaussian(0.5), "reflect")
        edges = imfilter(smooth_light, Kernel.Laplacian(), "reflect")
        filtered = smooth_light - 0.3 * edges
    end
    
    # Clamp values
    filtered = clamp.(filtered, 0.0, 1.0)
    
    return filtered
end


# Load and smooth the images
original_img = smooth_image(figure_folder * "original_grains.png")
dilated_img = smooth_image(figure_folder * "dilated_grains.png") 
broken_img = smooth_image(figure_folder * "broken_grains.png")

# Set the matplotlib defaults to get the right font
matplotlib.pyplot.rc("text", usetex=true)
matplotlib.pyplot.rc("font", family="serif")
matplotlib.pyplot.rc("font", serif="Computer Modern Roman")

# Create figure and subplots
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig = figure(figsize=(width_in_inches, 0.65*width_in_inches))

# Original grains (left, mid height)
ax1 = fig.add_axes([0.05, 0.35, 0.35, 0.35])
imshow(original_img)
axis("off")

# Dilated grains (top right)
ax2 = fig.add_axes([0.6, 0.55, 0.35, 0.35])
imshow(dilated_img)
axis("off")

# Broken grains (bottom right)
ax3 = fig.add_axes([0.6, 0.1, 0.35, 0.35])
imshow(broken_img)
axis("off")

# Add arrows and labels from original to transformations
# Arrow from original to dilated (upward)
annotate("", xy=(0.65, 0.78), xytext=(0.38, 0.52), 
         xycoords="figure fraction", textcoords="figure fraction",
         arrowprops=Dict("arrowstyle"=>"->", "lw"=>2, "color"=>"black"))
text(0.515, 0.655, L"\textrm{Dilation}", fontsize=12, color="black",
     transform=fig.transFigure, ha="center", rotation=30)
# Arrow from original to broken (downward)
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
# Half-arrowhead for line below dilated grains (pointing left)
matplotlib.pyplot.plot([0.66, 0.675], [0.53, 0.52], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Line above broken grains
matplotlib.pyplot.plot([0.66, 0.885], [0.47, 0.47], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line above broken grains
matplotlib.pyplot.plot([0.885, 0.87], [0.47, 0.48], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Line below broken grains
matplotlib.pyplot.plot([0.66, 0.885], [0.08, 0.08], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)
# Half-arrowhead for line below broken grains (pointing left)
matplotlib.pyplot.plot([0.66, 0.675], [0.08, 0.07], transform=fig.transFigure, color="black", linewidth=2, clip_on=false)

# Tighten it
tight_layout()

# Save the figure
if !isdir(figure_folder)
    mkpath(figure_folder)
end
savefig(figure_filename)
