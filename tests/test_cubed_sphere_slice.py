"""Tests for vertical slices in cubed sphere coordinates."""

from os.path import abspath, dirname

from netCDF4 import Dataset
import numpy as np
import pytest

from tomplot import (extract_gusto_coords, extract_gusto_field,
                     extract_gusto_vertical_slice, extract_lfric_coords,
                     extract_lfric_field, extract_lfric_vertical_slice,
                     lonlat_to_alphabeta)


@pytest.mark.parametrize('slice_along, panel', [('alpha', 1), ('beta', 5)])
def test_gusto_cubed_sphere_slice(slice_along, panel):
    results_dir = f'{abspath(dirname(__file__))}/data'
    # Each panel spans pi/2 and has 10 by 10 columns. Slice through the
    # first row of cell centres on the positive side of the midpoint.
    slice_at = np.pi/40
    tolerance = 1e-3
    with Dataset(f'{results_dir}/gusto_sphere_3d_field_output.nc') as data:
        field, x, y, z = extract_gusto_vertical_slice(
            data, 'theta', -1, slice_along, slice_at,
            panel=panel, tolerance=tolerance)
        lon, lat, height = extract_gusto_coords(data, 'theta')
        theta = extract_gusto_field(data, 'theta', -1)

    assert field.shape == (10, 11)
    assert len(np.unique(x[:, 0])) == 10
    assert np.all(np.diff(z, axis=1) > 0)

    # Compare each column with the points in the unstructured input.
    alpha, beta, panels = lonlat_to_alphabeta(lon, lat)
    fixed, varying = (alpha, beta) if slice_along == 'alpha' else (beta, alpha)
    on_slice = (panels == panel) & (np.abs(fixed - slice_at) < tolerance)
    for i, coord in enumerate(x[:, 0]):
        column = np.where(on_slice & (np.abs(varying - coord) < tolerance))[0]
        column = column[np.argsort(height[column])]
        np.testing.assert_allclose(field[i], theta[column])
        np.testing.assert_allclose(z[i], height[column])
        np.testing.assert_allclose(x[i], varying[column], atol=1e-5)
        np.testing.assert_allclose(y[i], fixed[column], atol=1e-5)


@pytest.mark.parametrize('slice_along, panel', [('alpha', 1), ('beta', 5)])
def test_lfric_cubed_sphere_slice(slice_along, panel):
    results_dir = f'{abspath(dirname(__file__))}/data'
    # The LFRic grid has 12 by 12 columns on each panel.
    slice_at = np.pi/48
    tolerance = 1e-3
    levels = [1, 4, 8]
    with Dataset(f'{results_dir}/sphere_3d_lfric_diag.nc') as data:
        field, x, y, z = extract_lfric_vertical_slice(
            data, 'theta', 0, slice_along, slice_at, levels=levels,
            panel=panel, tolerance=tolerance)
        lon, lat = extract_lfric_coords(data, 'theta')
        theta = extract_lfric_field(data, 'theta', 0)

    alpha, beta, panels = lonlat_to_alphabeta(lon, lat)
    fixed, varying = (alpha, beta) if slice_along == 'alpha' else (beta, alpha)
    on_slice = (panels == panel) & (np.abs(fixed - slice_at) < tolerance)
    assert field.shape == (12, len(levels))
    for i, level in enumerate(levels):
        np.testing.assert_allclose(field[:, i], theta[level, on_slice])
        np.testing.assert_allclose(x[:, i], varying[on_slice])
        np.testing.assert_allclose(y[:, i], fixed[on_slice])
        np.testing.assert_allclose(z[:, i], level)
