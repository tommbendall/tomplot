"""
A tomplot example, for plotting a Firedrake Function on an icosahedral sphere.
"""
from os.path import abspath, dirname
import matplotlib.pyplot as plt
from firedrake import *
from gusto.core.coord_transforms import lonlatr_from_xyz
from tomplot import *

# --------------------------------------------------------------------------- #
# Directory for results and plots
# --------------------------------------------------------------------------- #
# When copying this example these should not be relative to this file
plot_dir = f'{abspath(dirname(__file__))}/../tests/tmp_figures'
plot_name = f'{plot_dir}/example_firedrake_sphere.png'

# --------------------------------------------------------------------------- #
# Things that should be altered based on the plot
# --------------------------------------------------------------------------- #

# Divergent colourscheme
color_scheme = "RdBu_r"
# Remove the zero contour between peak/troughs
remove_contour = None
# Underlying matplotlib plotting function
contour_method = "tricontour"
# number of contour lines
min_num_bins = 10
# units for coordinate
coords_units = 'deg'
# latitude limit for plot in degrees
plot_max_lat_deg = 60
# Base title of the plot
plot_title = "Firedrake spherical data"

# --------------------------------------------------------------------------- #
# Generate a Firedrake Function on an icosahedral sphere mesh
# --------------------------------------------------------------------------- #

mesh = IcosahedralSphereMesh(
    radius=1.0,
    refinement_level=4,
    degree=1,
)
x, y, z = SpatialCoordinate(mesh)
lon, lat, r = lonlatr_from_xyz(x, y, z, angle_units='rad')

V = FunctionSpace(mesh, "CG", 2)

u = Function(V, name='Spherical data')
u.interpolate(sin(2*lon + 0.4*pi)*cos(3.0*lat)*cos(lat))

# --------------------------------------------------------------------------- #
# Extract numpy arrays for (lon, lat) coordinates and field data
# --------------------------------------------------------------------------- #
lon, lat, r = lonlatr_from_xyz(x, y, z, angle_units=coords_units)

with Function(V).interpolate(lon).dat.vec_ro as vec:
    coords_lon = vec.array_r.copy()
with Function(V).interpolate(lat).dat.vec_ro as vec:
    coords_lat = vec.array_r.copy()
with u.dat.vec_ro as vec:
    field_data = vec.array_r.copy()

# --------------------------------------------------------------------------- #
# Plot data
# --------------------------------------------------------------------------- #

set_tomplot_style()
fig, ax = plt.subplots(1, 1, figsize=(5, 5))

contours = tomplot_contours(
    field_data,
    min_num_bins=min_num_bins,
)

cmap, lines = tomplot_cmap(
    contours,
    color_scheme=color_scheme,
    remove_contour=remove_contour,
)

cf, _ = plot_contoured_field(
    ax,
    coords_lon,
    coords_lat,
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
    location='bottom',
)

plot_icosahedral_sphere_panels(ax, units=coords_units)

if coords_units == 'deg':
    lat_lim_min = -plot_max_lat_deg
    lat_lim_max = plot_max_lat_deg
    lon_lim_min = -180
    lon_lim_max = 180
elif coords_units == 'rad':
    lat_lim_min = -plot_max_lat_deg * (pi/180)
    lat_lim_max = plot_max_lat_deg * (pi/180)
    lon_lim_min = -pi
    lon_lim_max = pi

ax.set_xlim(lon_lim_min, lon_lim_max)
ax.set_ylim(lat_lim_min, lat_lim_max)

plt.show()

# --------------------------------------------------------------------------- #
# Save figure
# --------------------------------------------------------------------------- #
print(f'Saving figure to {plot_name}')
fig.savefig(plot_name, bbox_inches='tight')
plt.close()
