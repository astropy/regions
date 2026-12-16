# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the fits subpackage.
"""

import warnings

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.table import QTable
from astropy.utils.data import get_pkg_data_filenames
from astropy.utils.exceptions import AstropyUserWarning
from numpy.testing import assert_equal

from regions.core import PixCoord, RegionMeta, Regions
from regions.io.fits.core import FITSParserError
from regions.shapes import (CircleAnnulusPixelRegion, CirclePixelRegion,
                            CircleSkyRegion, EllipseAnnulusPixelRegion,
                            EllipsePixelRegion, LinePixelRegion,
                            PointPixelRegion, PolygonPixelRegion,
                            RectangleAnnulusPixelRegion, RectanglePixelRegion,
                            TextPixelRegion)
from regions.tests.helpers import assert_region_allclose


def test_roundtrip(tmpdir):
    filenames = get_pkg_data_filenames('data', pattern='*.fits')

    # AstropyUserWarning will be emitted only for some of the files
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', AstropyUserWarning)
        # Check that all test files are readable
        for filename in filenames:
            regions = Regions.read(filename, format='fits')
            assert len(regions) > 0

        tempfile = tmpdir.join('tmp.fits').strpath
        regions.write(tempfile, format='fits', overwrite=True)
        regions2 = Regions.read(tempfile, format='fits')
        for reg1, reg2 in zip(regions, regions2, strict=True):
            assert_region_allclose(reg1, reg2)


def test_only_pixel_regions():
    reg_sky = CircleSkyRegion(SkyCoord(1, 2, unit='deg'), 5 * u.deg)
    reg = Regions([reg_sky])

    match = 'Sky regions cannot be serialized'
    with pytest.warns(AstropyUserWarning, match=match):
        result = reg.serialize(format='fits')
        assert len(result) == 0

    reg_pix = CirclePixelRegion(PixCoord(10, 10), 5)
    reg = Regions([reg_sky, reg_pix])
    match = 'Sky regions cannot be serialized'
    with pytest.warns(AstropyUserWarning, match=match):
        result = reg.serialize(format='fits')
        assert len(result) == 1


def test_valid_columns():
    t = QTable([[1, 2, 3]], names=('a'))
    match = "'a' is not a valid column name"
    with pytest.raises(FITSParserError, match=match):
        Regions.parse(t, format='fits')


def test_invalid_regions():
    center = PixCoord(42, 43)
    region1 = RectangleAnnulusPixelRegion(center, 4.2, 5.2, 7.2, 8.2,
                                          angle=15 * u.deg)
    region2 = LinePixelRegion(start=center, end=PixCoord(x=52, y=53))
    region3 = TextPixelRegion(center, text='Example Text')
    regions = (region1, region2, region3)

    match = 'cannot be serialized using the FITS format'
    for reg in regions:
        with pytest.warns(AstropyUserWarning, match=match):
            _ = reg.serialize(format='fits')


def test_valid_row():
    x = [1] * u.pix
    y = [2] * u.pix
    shapes = ['CIRCLE']
    tbl = QTable([x, y, shapes], names=('X', 'Y', 'SHAPE'))
    match = 'Table columns are missing'
    with pytest.warns(AstropyUserWarning, match=match):
        Regions.parse(tbl, format='fits')

    # test invalid shape
    shapes = ['INVALID']
    tbl2 = QTable([x, y, shapes], names=('X', 'Y', 'SHAPE'))
    match = "'invalid' is not a valid FITS region shape"
    with pytest.raises(FITSParserError, match=match):
        Regions.parse(tbl2, format='fits')

    shapes = ['PIE']
    rotang = [[20, 30]] * u.deg
    tbl3 = QTable([x, y, shapes, rotang], names=('X', 'Y', 'SHAPE', 'ROTANG'))
    match = "'pie' is not supported"
    with pytest.warns(AstropyUserWarning, match=match):
        Regions.parse(tbl3, format='fits')


def test_shape_with_whitespace():
    # FITS character columns are fixed-width and space-padded; some writers
    # (e.g., CSCView output, or cross-platform/encoding quirks) leave trailing
    # whitespace on the SHAPE value. Such a value must still be recognized
    # instead of raising a spurious FITSParserError (see GH #637).
    x = [1] * u.pix
    y = [2] * u.pix
    r = [3] * u.pix

    tbl = QTable([x, y, r, ['circle  ']],
                 names=('X', 'Y', 'R', 'SHAPE'))
    regions = Regions.parse(tbl, format='fits')
    assert len(regions) == 1
    assert isinstance(regions[0], CirclePixelRegion)
    assert_equal(regions[0].center.x, 1)
    assert_equal(regions[0].radius, 3)

    # The exclude prefix ('!') must still be honored after stripping.
    tbl_excl = QTable([x, y, r, [' !circle ']],
                      names=('X', 'Y', 'R', 'SHAPE'))
    regions = Regions.parse(tbl_excl, format='fits')
    assert len(regions) == 1
    assert regions[0].meta.get('include') == 0


def test_components():
    center = PixCoord(10, 10)
    regions = Regions((CirclePixelRegion(center, 3),
                       CirclePixelRegion(center, 5),
                       CirclePixelRegion(center, 7),
                       CirclePixelRegion(center, 9)))
    tbl1 = regions.serialize(format='fits')
    assert 'COMPONENT' not in tbl1.colnames

    components = [None, None, None, None]
    for region, component in zip(regions, components, strict=True):
        region.meta = RegionMeta({'component': component})
    tbl2 = regions.serialize(format='fits')
    assert 'COMPONENT' not in tbl2.colnames

    components = np.arange(4)
    for region, component in zip(regions, components, strict=True):
        region.meta = RegionMeta({'component': component})
    tbl3 = regions.serialize(format='fits')
    assert 'COMPONENT' in tbl3.colnames
    assert_equal(tbl3['COMPONENT'], components)

    components = [1, 2, None, 4]
    for region, component in zip(regions, components, strict=True):
        region.meta = RegionMeta({'component': component})
    tbl4 = regions.serialize(format='fits')
    assert 'COMPONENT' in tbl4.colnames
    assert_equal(tbl4['COMPONENT'], [1, 2, 5, 4])


@pytest.mark.parametrize('meta', [{}, {'include': 0},
                                  {'include': 0, 'component': 3}])
def test_roundtrip_shapes(tmp_path, meta):
    center = PixCoord(50, 40)
    angle = 30 * u.deg
    regions = Regions([
        PointPixelRegion(center),
        CirclePixelRegion(center, 3),
        EllipsePixelRegion(center, 10, 6, angle=angle),
        CircleAnnulusPixelRegion(center, 3, 6),
        EllipseAnnulusPixelRegion(center, 3, 6, 5, 10, angle=angle),
        RectanglePixelRegion(center, 10, 6, angle=angle),
        PolygonPixelRegion(PixCoord([10, 20, 15], [10, 10, 20])),
        PolygonPixelRegion(PixCoord([1, 5, 6, 3, 0], [1, 1, 4, 7, 4])),
    ])
    for region in regions:
        region.meta = RegionMeta(meta)

    filename = tmp_path / 'regions.fits'
    regions.write(filename, format='fits')
    result = Regions.read(filename, format='fits')
    for reg1, reg2 in zip(regions, result, strict=True):
        assert_region_allclose(reg1, reg2)
        assert reg2.meta == meta


def test_ellipse_annulus_axes():
    # FITS defines (inner a, inner b, outer a, outer b) semi-axis lengths
    region = EllipseAnnulusPixelRegion(PixCoord(50, 40), 6, 12, 10, 20,
                                       angle=30 * u.deg)
    tbl = region.serialize(format='fits')
    assert_equal(tbl['R'][0].value, [3, 5, 6, 10])
    assert_region_allclose(Regions.parse(tbl, format='fits')[0], region)


def test_polygon_padding():
    # a repeated first vertex marks the end of the polygon
    regions = Regions([
        PolygonPixelRegion(PixCoord([10, 20, 15], [10, 10, 20])),
        PolygonPixelRegion(PixCoord([1, 5, 6, 3, 0], [1, 1, 4, 7, 4])),
    ])
    tbl = regions.serialize(format='fits')
    assert_equal(tbl['X'][0].value, [10, 20, 15, 10, 10])
    assert_equal(tbl['Y'][0].value, [10, 10, 20, 10, 10])
