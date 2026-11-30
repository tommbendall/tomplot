"""
A tomplot example, for making a quick single plot from a Firedrake Function.
"""
from os.path import abspath, dirname
from firedrake import *
import matplotlib.pyplot as plt
from tomplot import *

# ---------------------------------------------------------------------------- #
# Directory for results and plots
# ---------------------------------------------------------------------------- #
# When copying this example these should not be relative to this file
plot_dir = f'{abspath(dirname(__file__))}/../tests/tmp_figures'
plot_name = f'{plot_dir}/example_firedrake_quick.png'

# --------------------------------------------------------------------------- #
# Things that should be altered based on the plot
# --------------------------------------------------------------------------- #

# Divergent colourscheme
color_scheme = "RdBu_r"
# Remove the zero contour between peak/troughs
remove_contour = 0
# Underlying matplotlib plotting function
contour_method = "tricontour"
# Base title of the plot
plot_title = "Firedrake example"
# add the data min/max to the plot title.
show_minmax = True

# --------------------------------------------------------------------------- #
# Generate a Firedrake Function with a simple 2D sinusoidal profile
# --------------------------------------------------------------------------- #

nx = 50
mesh = UnitSquareMesh(nx, nx)
x, y = SpatialCoordinate(mesh)

V = FunctionSpace(mesh, "CG", 1)
u = Function(V, name='Firedrake data').interpolate(sin(2*pi*x)*cos(2*pi*y))

# --------------------------------------------------------------------------- #
# Extract numpy arrays for (x, y) coordinates and field data
# --------------------------------------------------------------------------- #

coords = mesh.coordinates
with coords.sub(0).dat.vec_ro as xvec:
    coords_X = xvec.array_r.copy()
with coords.sub(1).dat.vec_ro as yvec:
    coords_Y = yvec.array_r.copy()
with u.dat.vec_ro as uvec:
    field_data = uvec.array_r.copy()

# ---------------------------------------------------------------------------- #
# Plot data
# ---------------------------------------------------------------------------- #

set_tomplot_style()
fig, ax = plt.subplots(1, 1, figsize=(5, 5))

contours = tomplot_contours(field_data)
cmap, lines = tomplot_cmap(
    contours,
    color_scheme=color_scheme,
    remove_contour=remove_contour,
)

cf, _ = plot_contoured_field(
    ax,
    coords_X,
    coords_Y,
    field_data,
    method=contour_method,
    contours=contours,
    cmap=cmap,
    line_contours=lines,
)
add_colorbar_ax(
    ax,
    cf,
    u.name(),
)
tomplot_field_title(
    ax,
    plot_title,
    minmax=show_minmax,
    field_data=field_data,
)
plt.show()

# ---------------------------------------------------------------------------- #
# Save figure
# ---------------------------------------------------------------------------- #
print(f'Saving figure to {plot_name}')
fig.savefig(plot_name, bbox_inches='tight')
plt.close()
