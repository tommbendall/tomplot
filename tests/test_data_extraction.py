"""Check field, coordinate and height extraction against netCDF data."""

from pathlib import Path

import numpy as np
import pytest
from netCDF4 import Dataset
from numpy.testing import assert_allclose, assert_array_equal

from tomplot import (extract_gusto_coords, extract_gusto_field,
                     extract_lfric_coords, extract_lfric_field,
                     extract_lfric_heights)


DATA_DIR = Path(__file__).parent / 'data'


def test_gusto_field():
    with Dataset(DATA_DIR / 'gusto_slice_2d_field_output.nc') as data:
        rho = data['rho']['field_values'][:]
        assert_array_equal(extract_gusto_field(data, 'rho'), rho)
        assert_array_equal(extract_gusto_field(data, 'rho', time_idx=1),
                           rho[:, 1])


def test_gusto_spherical_coords():
    with Dataset(DATA_DIR / 'gusto_sphere_3d_field_output.nc') as data:
        lon, lat, height = extract_gusto_coords(data, 'theta')
        radius = data['r_theta'][:]
        assert_allclose(lon, np.rad2deg(data['lon_theta'][:]))
        assert_allclose(lat, np.rad2deg(data['lat_theta'][:]))
        assert_allclose(height, radius - radius.min())


@pytest.fixture
def lfric_data():
    # The LFRic diagnostic files have only one time step. Use distinct axis
    # lengths and values to catch selection of the wrong time or level.
    with Dataset('lfric.nc', 'w', diskless=True, persist=False) as data:
        data.createDimension('time', 2)
        data.createDimension('full_levels', 3)
        data.createDimension('nMesh2d_face', 5)
        yield data


def test_lfric_time_and_level(lfric_data):
    dims = ('time', 'full_levels', 'nMesh2d_face')
    theta = np.arange(30).reshape(2, 3, 5)
    lfric_data.createVariable('theta', 'i4', dims)[:] = theta

    assert_array_equal(extract_lfric_field(lfric_data, 'theta'), theta)
    assert_array_equal(extract_lfric_field(lfric_data, 'theta', time_idx=1),
                       theta[1])
    assert_array_equal(extract_lfric_field(lfric_data, 'theta', level=2),
                       theta[:, 2])
    result = extract_lfric_field(lfric_data, 'theta', time_idx=1, level=2)
    assert_array_equal(result, theta[1, 2])


@pytest.mark.parametrize('time_dim, kwargs', [
    ('time', {}),
    ('time_counter', {}),
    ('time_instant', {}),
    ('forecast_time', {'time_variable': 'forecast_time'}),
])
def test_lfric_time_varying_surface(lfric_data, time_dim, kwargs):
    if time_dim != 'time':
        lfric_data.createDimension(time_dim, 2)
    dims = (time_dim, 'nMesh2d_face')
    pressure = np.arange(10).reshape(2, 5)
    lfric_data.createVariable('pressure', 'i4', dims)[:] = pressure

    result = extract_lfric_field(lfric_data, 'pressure', time_idx=1, **kwargs)
    assert_array_equal(result, pressure[1])


def test_lfric_static_fields():
    with Dataset(DATA_DIR / 'biperiodic_3d_lfric_initial.nc') as data:
        assert_array_equal(extract_lfric_field(data, 'theta', level=2),
                           data['theta'][2, :])
        assert_array_equal(extract_lfric_field(data, 'Mesh2d_face_x'),
                           data['Mesh2d_face_x'][:])


def test_lfric_unsupported_dimensions(lfric_data):
    lfric_data.createDimension('component', 2)
    dims = ('time', 'component', 'full_levels', 'nMesh2d_face')
    lfric_data.createVariable('wind', 'i4', dims)
    with pytest.raises(RuntimeError, match='4 dimensions'):
        extract_lfric_field(lfric_data, 'wind')


@pytest.mark.parametrize('domain, units, scale', [
    ('biperiodic', 'km', 0.001),
    ('sphere', 'rad', np.pi / 180),
])
def test_lfric_coords(domain, units, scale):
    with Dataset(DATA_DIR / f'{domain}_3d_lfric_diag.nc') as data:
        x, y = extract_lfric_coords(data, 'theta', units=units)
        assert_allclose(x, data['Mesh2d_face_x'][:] * scale)
        assert_allclose(y, data['Mesh2d_face_y'][:] * scale)


@pytest.mark.parametrize('dimension, x_name, y_name', [
    ('dim0', 'dynamics_face_x', 'dynamics_face_y'),
    ('cell_checkpoint_W3', 'lon_checkpoint_W3', 'lat_checkpoint_W3'),
    ('cell_Mesh2d', 'lon_Mesh2d', 'lat_Mesh2d'),
])
def test_lfric_coord_names(lfric_data, dimension, x_name, y_name):
    lfric_data.createDimension(dimension, 3)
    lfric_data.createVariable('field', 'f8', ('time', dimension))
    lfric_data.createVariable(x_name, 'f8', (dimension,))[:] = [1, 2, 3]
    lfric_data.createVariable(y_name, 'f8', (dimension,))[:] = [4, 5, 6]

    x, y = extract_lfric_coords(lfric_data, 'field')
    assert_array_equal(x, [1, 2, 3])
    assert_array_equal(y, [4, 5, 6])


def test_lfric_full_level_heights():
    with Dataset(DATA_DIR / 'sphere_3d_lfric_initial.nc') as initial, \
            Dataset(DATA_DIR / 'sphere_3d_lfric_diag.nc') as diag:
        heights = initial['height_wth'][:]
        assert_array_equal(extract_lfric_heights(initial, diag, 'theta'),
                           heights)
        result = extract_lfric_heights(initial, diag, 'theta', level=2)
        assert_array_equal(result, heights[2])


def test_lfric_half_level_heights(lfric_data):
    lfric_data.createDimension('half_levels', 2)
    dims = ('time', 'half_levels', 'nMesh2d_face')
    lfric_data.createVariable('rho', 'f8', dims)
    heights = np.arange(20).reshape(2, 2, 5)
    lfric_data.createVariable('height_w3', 'f8', dims)[:] = heights

    # Heights with a time dimension are read from the first time step.
    result = extract_lfric_heights(lfric_data, lfric_data, 'rho', level=1)
    assert_array_equal(result, heights[0, 1])
