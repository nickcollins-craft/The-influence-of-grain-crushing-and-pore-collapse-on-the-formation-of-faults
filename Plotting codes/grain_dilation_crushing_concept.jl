#= This is a code to plot the conceptual difference between dilating grains and crushing grains =#

using PyPlot
using LaTeXStrings

# Load the images
original_img = imread("../Images/concept/original_grains.png")
dilated_img = imread("../Images/concept/dilated_grains.png")
broken_img = imread("../Images/concept/broken_grains.png")

# Create figure and subplots
width_in_inches = (8.27 - 2*1.5/2.54)/1.5
fig = figure(figsize=(width_in_inches, 0.625*width_in_inches))

# Original grains (left, mid height) - moved further left
ax1 = subplot2grid((4, 6), (1, 0), rowspan=2, colspan=2)
imshow(original_img)
axis("off")

# Dilated grains (top right) - moved further right
ax2 = subplot2grid((4, 6), (0, 4), rowspan=2, colspan=2)
imshow(dilated_img)
axis("off")

# Broken grains (bottom right) - moved further right
ax3 = subplot2grid((4, 6), (2, 4), rowspan=2, colspan=2)
imshow(broken_img)
axis("off")

# Add arrows and labels
# Arrow from original to dilated (upward) - moved start point further right to avoid overlap
annotate("", xy=(0.65, 0.78), xytext=(0.38, 0.55), 
         xycoords="figure fraction", textcoords="figure fraction",
         arrowprops=Dict("arrowstyle"=>"->", "lw"=>2, "color"=>"black"))
text(0.50, 0.68, "Dilation", fontsize=12, color="black", 
     transform=fig.transFigure, ha="center", rotation=25)

# Arrow from original to broken (downward) - moved start point further right and adjusted text position
annotate("", xy=(0.65, 0.22), xytext=(0.38, 0.45),
         xycoords="figure fraction", textcoords="figure fraction", 
         arrowprops=Dict("arrowstyle"=>"->", "lw"=>2, "color"=>"black"))
text(0.50, 0.34, "Crushing", fontsize=12, color="black",
     transform=fig.transFigure, ha="center", rotation=-25)

tight_layout()
savefig("../Images/concept/grain_dilation_crushing_concept.pdf")
show()