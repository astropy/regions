# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the crtf subpackage.
"""

import re

import astropy.units as u
import pytest
from astropy.coordinates import Angle, SkyCoord
from astropy.tests.helper import assert_quantity_allclose
from astropy.utils.data import get_pkg_data_filename
from numpy.testing import assert_allclose

from regions._utils.optional_deps import HAS_MATPLOTLIB
from regions.core import PixCoord, RegionMeta, Regions, RegionVisual
from regions.io.crtf.core import CRTFRegionParserError
from regions.io.crtf.read import _CRTFParser
from regions.shapes import (CircleAnnulusPixelRegion, CirclePixelRegion,
                            EllipsePixelRegion, LinePixelRegion,
                            PointPixelRegion, PolygonPixelRegion,
                            RectanglePixelRegion)
from regions.shapes.circle import CircleSkyRegion
from regions.shapes.ellipse import EllipseSkyRegion

implemented_region_types = ('ellipse', 'circle', 'rectangle', 'poly', 'point',
                            'text', 'symbol')


def test_global_parser():
    """
    Checks that the global_parser does what's expected.
    """
    global_test_str = ('global coord=B1950_VLA, frame=BARY, corr=[I, Q], '
                       'color=blue')
    global_parser = _CRTFParser(global_test_str)
    expected = {'coord': 'B1950_VLA', 'frame': 'BARY',
                'corr': ['I', 'Q'], 'color': 'blue'}
    assert dict(global_parser.global_meta) == expected


def test_valid_crtf_line():
    """
    Checks whether a the line is valid CRTF format.
    """
    line_str = 'coord=B1950_VLA, frame=BARY, corr=[I, Q], color=blue'

    match = 'Not a valid CRTF line:'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(line_str, format='crtf')


def test_valid_region_type():
    """
    Checks whether the region type is valid in CRTF format.
    """
    reg_str = 'hyperbola[[18h12m24s, -23d11m00s], 2.3arcsec]'

    match = 'Not a valid CRTF Region type: "hyperbola"'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str, format='crtf')


def test_valid_global_meta_key():
    """
    Checks whether the global key is valid or not.
    """
    global_test_str = ('global label=B1950_VLA, frame=BARY, corr=[I, Q], '
                       'color=blue')
    match = '"label" is not a valid global meta key'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(global_test_str, format='crtf')


def test_valid_meta_key():
    """
    Checks whether the key is valid or not.
    """
    meta_test_str = ('annulus[[17h51m03.2s, -45d17m50s], [0.10deg, 4.12deg]], '
                     'hello="My label here"')
    match = '"hello" is not a valid meta key'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(meta_test_str, format='crtf')


def test_valid_region_syntax():
    """
    Checks whether the region has valid parameters.
    """
    reg_str1 = 'circle[[18h12m24s, -23d11m00s], [2.3arcsec,4.5arcsec]'
    match = re.escape("Not in proper format: ('2.3arcsec', '4.5arcsec') "
                      'should be a single length')
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str1, format='crtf')

    reg_str2 = ('symbol[[32.1423deg, 12.1412deg], 12deg], linewidth=2, '
                'coord=J2000, symsize=2')
    match = 'Not in proper format: "12deg" should be a symbol'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str2, format='crtf')

    reg_str3 = 'circle[[18h12m24s, -23d11m00s]'
    match = ('Does not contain expected number of parameters for the region '
             '"circle"')
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str3, format='crtf')

    reg_str4 = 'poly[[1, 2], [4, 5]]'
    match = 'polygon should have >= 3 coordinates'
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str4, format='crtf')

    reg_str6 = 'rotbox[[12h01m34.1s, 12d23m33s], [3arcmin,], 12deg]'
    match = re.escape("('3arcmin', '') should be a pair of lengths")
    with pytest.raises(CRTFRegionParserError, match=match):
        Regions.parse(reg_str6, format='crtf')


def test_issue_312_regression():
    """
    Make sure there is no trailing comma when writing a CRTF string with
    no metadata.
    """
    reg = EllipseSkyRegion(center=SkyCoord(279.174990 * u.deg,
                                           -21.257123 * u.deg, frame='fk5'),
                           width=0.001571 * u.deg, height=0.001973 * u.deg,
                           angle=111.273322 * u.deg)
    crtfstr = reg.serialize(format='crtf', coordsys='fk5', fmt='.6f',
                            radunit='deg')
    assert crtfstr.strip()[-1] != ','


@pytest.mark.parametrize(('meta', 'expected'),
                         [({'corr': ['XX']}, 'deg], corr=[XX]'),
                          ({'range': ['1000MHz', '2000MHz']},
                           'deg], range=[1000MHz, 2000MHz]')])
def test_issue_322_regression(meta, expected):
    """
    Make sure there is no doubled comma when writing a CRTF string
    where range or corr is the only metadata.
    """
    reg = EllipseSkyRegion(center=SkyCoord(279.486483 * u.deg,
                                           -20.683327 * u.deg, frame='fk5'),
                           width=0.009218 * u.deg, height=0.005954 * u.deg,
                           angle=100.410911 * u.deg, meta=RegionMeta(meta))
    crtfstr = reg.serialize(format='crtf', coordsys='fk5', fmt='.6f',
                            radunit='deg')
    assert ', ,' not in crtfstr
    assert expected in crtfstr


@pytest.mark.parametrize(('filename', 'outname', 'coordsys', 'fmt'),
                         [('data/CRTFgeneral.crtf',
                           'data/CRTFgeneraloutput.crtf',
                           'fk4', '.3f'),
                          ('data/CRTFgeneraloutput.crtf',
                           'data/CRTFgeneraloutput.crtf',
                           'fk4', '.3f'),
                          ('data/CRTF_labelcolor.crtf',
                           'data/CRTF_labelcolor_output.crtf',
                           'fk5', '.6f')])
def test_file_crtf(filename, outname, coordsys, fmt):
    """
    The "labelcolor" example is a regression test for Issue 405 The
    others are just a general serialization self-consistency check.
    """
    filename = get_pkg_data_filename(filename)
    regs = Regions.read(filename, errors='warn', format='crtf')
    actual_output = regs.serialize(format='crtf', coordsys=coordsys,
                                   fmt=fmt).strip()

    with open(get_pkg_data_filename(outname)) as fh:
        ref_output = fh.read().strip()

    # since metadata is not required to preserve order, we have to do a more
    # complex comparison
    desired_lines = [set(line.split(',')) for line in ref_output.split('\n')]
    actual_lines = [set(line.split(',')) for line in actual_output.split('\n')]
    for split_line in actual_lines:
        assert split_line in desired_lines

    for split_line in desired_lines:
        assert split_line in actual_lines


def test_crtf_header():
    """
    Regression test for issue #239.
    """
    crtf_str = ('#CRTFv0 CASA Region Text Format version 0\n'
                'circle[[42deg, 43deg], 3deg], coord=J2000, color=green')
    reg = Regions.parse(crtf_str, format='crtf')[0]
    assert isinstance(reg, CircleSkyRegion)
    assert reg.center.ra.value == 42.0
    assert reg.center.ra.unit == 'deg'
    assert reg.center.dec.value == 43.0
    assert reg.center.dec.unit == 'deg'
    assert reg.radius.value == 3.0
    assert reg.radius.unit == 'deg'


def test_space_after_regname():
    """
    Regression test for #271: space is allowed.
    """
    reg_str = 'circle [[42deg, 43deg], 3deg], coord=J2000, color=green'
    reg = Regions.parse(reg_str, format='crtf')[0]
    assert isinstance(reg, CircleSkyRegion)


def test_no_comma_after_region():
    reg_str = 'circle [[42deg, 43deg], 3deg] coord=J2000, color=green'
    reg = Regions.parse(reg_str, format='crtf')[0]
    assert isinstance(reg, CircleSkyRegion)
    assert reg.center.ra.value == 42.0
    assert reg.center.ra.unit == 'deg'
    assert reg.center.dec.value == 43.0
    assert reg.center.dec.unit == 'deg'
    assert reg.radius.value == 3.0
    assert reg.radius.unit == 'deg'


def test_casa_file_crtf():
    filename = get_pkg_data_filename('data/CRTF_CARTA.crtf')
    regions = Regions.read(filename, format='crtf')
    assert len(regions) == 2


@pytest.mark.skipif(not HAS_MATPLOTLIB, reason='matplotlib is required')
def test_hex_color_artist():
    """
    Test that a CRTF hex color, which has no leading "#", can be
    plotted.
    """
    region_str = '#CRTFv0\ncircle[[10pix, 10pix], 3pix], color=2ee6d6'
    region = Regions.parse(region_str, format='crtf')[0]
    assert region.visual['color'] == '2ee6d6'
    expected = (46 / 255, 230 / 255, 214 / 255, 1)
    assert_allclose(region.as_artist().get_edgecolor(), expected)


def test_angle_serialization():
    """
    Regression test for issue #223 to ensure Angle arcsec inputs are
    correctly converted to degrees.
    """
    reg = Regions([CircleSkyRegion(SkyCoord(10, 20, unit='deg'),
                                   Angle(1, 'arcsec'))])
    regstr = reg.serialize(format='crtf')
    expected = ('#CRTFv0\nglobal coord=J2000\ncircle[[10.000009deg, '
                '20.000002deg], 0.000278deg]\n')
    assert regstr == expected


def test_read_sexagesimal_regression407():
    filename = 'data/crtf_carta_sexagesimal.crtf'
    filename = get_pkg_data_filename(filename)
    regs = Regions.read(filename, errors='warn', format='crtf')

    assert_quantity_allclose(
        regs[0].center.ra, 281.93342096 * u.deg, rtol=1e-9)


PIXEL_REGIONS = [
    (CirclePixelRegion(PixCoord(10, 10), 3),
     'circle[[10.000000pix, 10.000000pix], 3.000000pix]'),
    (EllipsePixelRegion(PixCoord(10, 10), 4, 6, angle=30 * u.deg),
     'ellipse[[10.000000pix, 10.000000pix], [3.000000pix, 2.000000pix], '
     '30.000000deg]'),
    (RectanglePixelRegion(PixCoord(10, 10), 4, 6, angle=30 * u.deg),
     'rotbox[[10.000000pix, 10.000000pix], [4.000000pix, 6.000000pix], '
     '30.000000deg]'),
    (CircleAnnulusPixelRegion(PixCoord(10, 10), 3, 5),
     'annulus[[10.000000pix, 10.000000pix], [3.000000pix, 5.000000pix]]'),
    (PolygonPixelRegion(PixCoord([1, 5, 3], [1, 1, 4])),
     'poly[[1.000000pix, 1.000000pix], [5.000000pix, 1.000000pix], '
     '[3.000000pix, 4.000000pix]]'),
    (LinePixelRegion(PixCoord(1, 2), PixCoord(3, 4)),
     'line[[1.000000pix, 2.000000pix], [3.000000pix, 4.000000pix]]'),
    (PointPixelRegion(PixCoord(10, 10), visual=RegionVisual(symbol='+')),
     'symbol[[10.000000pix, 10.000000pix], +]'),
]

# A point without a symbol is written as a "point" region, which the
# CRTF reader does not parse.
PIXEL_POINT = (PointPixelRegion(PixCoord(10, 10)),
               'point[[10.000000pix, 10.000000pix]]')


@pytest.mark.parametrize(('region', 'expected'),
                         [*PIXEL_REGIONS, PIXEL_POINT])
def test_serialize_pixel_region_default_coordsys(region, expected):
    """
    Regression test for issue #471 to ensure a pixel region serializes
    in image coordinates when the output frame is a sky frame.
    """
    crtf_str = region.serialize(format='crtf')
    assert crtf_str == (f'#CRTFv0\nglobal coord=J2000\n{expected}, '
                        'coord=IMAGE\n')


@pytest.mark.parametrize(('region', 'expected'),
                         [*PIXEL_REGIONS, PIXEL_POINT])
def test_serialize_pixel_region_image_coordsys(region, expected):
    """
    Test that pixel values are written with the pix unit.
    """
    crtf_str = region.serialize(format='crtf', coordsys='image')
    assert crtf_str == f'#CRTFv0\nglobal coord=IMAGE\n{expected}\n'


@pytest.mark.parametrize('coordsys', ['fk5', 'image'])
@pytest.mark.parametrize('region', [item[0] for item in PIXEL_REGIONS])
def test_pixel_region_roundtrip(region, coordsys):
    crtf_str = region.serialize(format='crtf', coordsys=coordsys)
    regions = Regions.parse(crtf_str, format='crtf')
    assert len(regions) == 1
    result = regions[0]

    # The reader adds metadata that the input region does not have.
    assert result == region.copy(meta=result.meta, visual=result.visual)


def test_serialize_sky_and_pixel_regions():
    """
    Test that the output frame and the radius unit apply only to the sky
    regions.
    """
    regions = Regions([CircleSkyRegion(SkyCoord(10, 20, unit='deg'),
                                       1 * u.deg),
                       CirclePixelRegion(PixCoord(10, 10), 3)])
    crtf_str = regions.serialize(format='crtf', radunit='arcsec')
    expected = ('#CRTFv0\nglobal coord=J2000\n'
                'circle[[10.000009deg, 20.000002deg], 3600.000000"]\n'
                'circle[[10.000000pix, 10.000000pix], 3.000000pix], '
                'coord=IMAGE\n')
    assert crtf_str == expected

    result = Regions.parse(crtf_str, format='crtf')
    assert isinstance(result[0], CircleSkyRegion)
    assert isinstance(result[1], CirclePixelRegion)
