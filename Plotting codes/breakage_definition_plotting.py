
"""
This is a code to plot the definition of breakage with respect to the grain size distributions.
"""

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import scipy.integrate as sp
matplotlib.rcParams['text.usetex'] = True


def ultimate_gsd(dmin, dmax, alpha, x):
    """"Define the ultimate gsd"""
    gu_x = (3-alpha)*((x**(2-alpha))/((dmax**(3-alpha))-(dmin**(3-alpha))))
    return gu_x


def current_distribution_func(dmin, dmax, alpha, x, B):
    """Define the current distribution as a function of B, ignoring the Heaviside component for plotting purposes"""
    g_x = B*ultimate_gsd(dmin, dmax, alpha, x)
    return g_x


# Set the save file name
save_folder = '../Images/concept/'
save_file = save_folder + 'breakage_definition.pdf'
# Set material parameters
dmin = 0.001
dmax = 1
alpha = 2.6

# Get the ultimate distribution
grain_sizes = np.arange(dmin, dmax, dmin)
ultimate_distribution = ultimate_gsd(dmin, dmax, alpha, grain_sizes)
passing_fraction = sp.cumulative_trapezoid(ultimate_distribution, grain_sizes)
passing_fraction = np.insert(passing_fraction, 0, 0)

# Get the current distribution (this is ad-hoc to look aesthetically pleasing,
# it doesn't correspond to anything calculated with breakage mechanics)
current_distribution = ultimate_gsd(dmin, dmax, alpha - 0.4, grain_sizes)
current_passing_fraction = sp.cumulative_trapezoid(current_distribution, grain_sizes)
current_passing_fraction = np.insert(current_passing_fraction, 0, 0)

# Get the true current distribution calculated with breakage mechanics with 
# respect to the universal initial distribution
true_current_distribution = current_distribution_func(dmin, dmax, alpha, grain_sizes, 0.6)
true_current_passing_fraction = sp.cumulative_trapezoid(true_current_distribution, grain_sizes)
true_current_passing_fraction = np.insert(true_current_passing_fraction, 0, 0)

# Plot the distributions
# Set the size
width_in_inches = (8.27 - 2*1.5/2.54)/2
fig, axes = plt.subplots(nrows=1, ncols=1, figsize=(width_in_inches, 0.625*width_in_inches))
plt.rc('text', usetex=True)
plt.rc('font', family='serif')
colour_split = plt.cm.viridis(np.linspace(0, 1, 6))
line_split = ['-', '--', '-.', ':', '-', '--']
# Draw the initial curve, the ultimate curve and the current curve for the 
# ad-hoc current curve
ax0 = plt.subplot(111)
ax0.axvline(x=1, ymin=0, ymax=1, color=colour_split[2], linestyle=line_split[0], linewidth = 3, label = r'$\hat{F}_{0}(w)$')
plt.plot(grain_sizes, passing_fraction, color=colour_split[1], linestyle=line_split[2], linewidth=2, label=r'$\hat{F}_{u}(w)$')
plt.plot(grain_sizes, current_passing_fraction, color=colour_split[0], linestyle=line_split[1], linewidth=2, label=r'$\hat{F}(w, B)$')
plt.fill_between(grain_sizes, current_passing_fraction, color=colour_split[0], alpha=0.7, label=r'$B_{t}$')
plt.fill_between(grain_sizes, passing_fraction, color=colour_split[1], alpha=0.5, label=r'$B_{p}$')
plt.xscale('log')
plt.xlim(0.001, 1)
plt.ylim(0, 1)
plt.xlabel(r'Grain size $w$ (log scale)', fontsize=10)
plt.ylabel(r'Fraction finer', fontsize=10)
plt.yticks(fontsize=10)
plt.xticks([0.001, 1], (r'$d_{min}$', r'$d_{Max}$'), fontsize=10)
plt.minorticks_off()
plt.legend(fontsize=10)
ax0.text(0.025, 0.7, r'$B=B_{t}/B_{p}$', fontsize=10)
plt.tight_layout()

plt.savefig(save_file)#"/home/ncollins/Cosserat_Breakage_Mechanics_with_porosity/Images/concept/breakage_definition.pdf", format='pdf')
plt.show()

