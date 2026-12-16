# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the I/O interface using ASDF files.
"""
import os

import asdf
import pytest
from astropy.utils.data import get_pkg_data_filename

from regions.core.regions import Region, Regions
from regions.io.asdf.converters.tests import examples

from .. import connect


def test_read_write(tmp_path):
    """
    Test the Regions read/write interface.
    """
    region = examples.regions()
    filename = tmp_path / 'region.asdf'
    Regions.write(region, filename, format='asdf')
    result = Regions.read(filename, format='asdf')

    assert isinstance(result, type(region))
    assert region.regions == result.regions

    # Test the file is identified without specifying the format
    result = Regions.read(filename)
    assert isinstance(result, type(region))
    assert region.regions == result.regions


def test_read_write_single(tmp_path):
    """
    Test the Regions read/write interface on a single region.
    """
    region = examples.ellipse_pixel_region()
    filename = tmp_path / 'region.asdf'
    Region.write(region, filename, format='asdf')
    result = Regions.read(filename, format='asdf')

    assert isinstance(result.regions[0], type(region))
    assert result.regions[0] == region


def test_get_formats():
    """
    Test the ASDF format is listed in the formats table.
    """
    tab = Regions.get_formats()
    row0_values = list(tab[0].values())
    assert row0_values == ['asdf', 'No', 'Yes', 'Yes', 'Yes', 'Yes']


def _roundtrip_regions(tmp_path, regions):
    asdf_file = tmp_path / 'region.asdf'
    Regions.write(regions, asdf_file, format='asdf')
    result = Regions.read(asdf_file)
    assert isinstance(result, type(regions))
    assert result.regions == regions.regions


@pytest.mark.parametrize('filename', ['ds9.color.reg',
                                      'ds9.color.spaces.reg'])
def test_ds9_regions(tmp_path, filename):
    """
    Test DS9 regions in the package roundtrip with the ASDF format.
    """
    fname = get_pkg_data_filename(
        'data/' + filename, package='regions.io.ds9.tests')
    ds9_regions = Regions.read(fname, format='ds9')
    _roundtrip_regions(tmp_path, ds9_regions)


def test_identify(tmp_path):
    region = examples.ellipse_pixel_region()
    fname = tmp_path / 'region.asdf'
    with asdf.AsdfFile() as af:
        af['reg'] = region
        af.write_to(fname)
    assert connect.is_asdf('read', fname)
    assert connect.is_asdf('write', fname)
    yaml_name = tmp_path / 'region.yaml'
    os.rename(fname, yaml_name)
    assert connect.is_asdf('read', yaml_name)
    assert not connect.is_asdf('write', yaml_name)
