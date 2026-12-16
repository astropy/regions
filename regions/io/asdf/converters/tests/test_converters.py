# Licensed under a 3-clause BSD style license - see LICENSE.rst
import asdf
import numpy as np
import pytest
from asdf import schema as asdf_schema
from asdf.exceptions import ValidationError
from astropy.utils.data import get_pkg_data_filename
from numpy.testing import assert_array_equal

from regions.core import PixCoord
from regions.core.metadata import RegionMeta, RegionVisual
from regions.io.asdf.converters import PixCoordConverter
from regions.io.asdf.tests.helpers import ignore_datatype_warning

from . import examples

# The asdf schema validator records the nodes it has already validated
# in a single context shared by all threads, so concurrent writes and
# reads can skip checks or report spurious validation errors. See
# https://github.com/asdf-format/asdf/issues/2154.
pytestmark = pytest.mark.thread_unsafe(
    reason='asdf schema validation is not thread-safe')


@pytest.mark.parametrize('example', [examples.pixcoord,
                                     examples.pixcoord_float,
                                     examples.pixcoord_nonfinite,
                                     examples.pixcoord_array,
                                     examples.pixcoord_array_float32,
                                     examples.pixcoord_array_2d,
                                     examples.pixcoord_array_empty],
                         ids=lambda example: example.__name__)
def test_pixcoord_converter(tmp_path, example):
    """
    Test that the ``PixCoord`` converter can round-trip a ``PixCoord``
    object with its values, types, data types, and shapes unchanged.
    """
    pixcoord = example()
    filename = tmp_path / 'pixcoord.asdf'
    with asdf.AsdfFile() as af:
        af['pixcoord'] = pixcoord
        af.write_to(filename)

    with asdf.open(filename) as af:
        result = af['pixcoord']

    assert isinstance(result, PixCoord)
    for name in ('x', 'y'):
        value = getattr(result, name)
        expected = getattr(pixcoord, name)
        assert type(value) is type(expected)
        assert_array_equal(value, expected, strict=True)


@pytest.mark.parametrize('example', [examples.circle_pixel_region,
                                     examples.circle_sky_region,
                                     examples.circle_spherical_sky_region,
                                     examples.meta,
                                     examples.visual_meta,
                                     examples.rectangle_pixel_region,
                                     examples.rectangle_sky_region,
                                     examples.ellipse_pixel_region,
                                     examples.ellipse_sky_region,
                                     examples.ds9_dashed_region,
                                     examples.polygon_pixel_region,
                                     examples.polygon_sky_region,
                                     examples.polygon_spherical_sky_region,
                                     examples.point_pixel_region,
                                     examples.point_sky_region],
                         ids=lambda example: example.__name__)
def test_region_converter(tmp_path, example):
    """
    Test that the region and metadata converters can round-trip an
    object to an equal object.
    """
    region = example()
    filename = tmp_path / 'region.asdf'
    with asdf.AsdfFile() as af:
        af['reg'] = region
        af.write_to(filename)

    with asdf.open(filename) as af:
        result = af['reg']

    assert isinstance(result, type(region))
    assert result == region


@pytest.mark.parametrize('pixcoord', [
    PixCoord(1 + 2j, 3),
    PixCoord(np.array([1j, 2j]), np.array([3j, 4j])),
    PixCoord(np.array(['a', 'b']), np.array(['c', 'd'])),
], ids=['complex_scalar', 'complex_array', 'string_array'])
@ignore_datatype_warning
def test_pixcoord_invalid_write(tmp_path, pixcoord):
    """
    Test that a PixCoord whose values are not real numbers cannot be
    written.
    """
    af = asdf.AsdfFile({'pixcoord': pixcoord})
    match = 'is not valid under any of the given schemas'
    with pytest.raises(ValidationError, match=match):
        af.write_to(tmp_path / 'pixcoord.asdf')


@pytest.mark.parametrize(('x', 'y'), [
    ('a', 2.0),
    (None, 2.0),
    (1.0, [1j, 2j]),
    (['a', 'b'], [1.0, 2.0]),
], ids=['string', 'null', 'complex_list', 'string_list'])
def test_pixcoord_invalid_read(x, y):
    """
    Test that the converter rejects values that are not real numbers.

    These values can reach the converter when a file is read without
    being validated against the schema.
    """
    converter = PixCoordConverter()
    with pytest.raises(TypeError, match='must be real numbers'):
        converter.from_yaml_tree({'x': x, 'y': y}, None, None)


@pytest.mark.parametrize('key', ['color', 'edgecolor', 'facecolor',
                                 'labelcolor'])
@pytest.mark.parametrize('color', ['red', '#48f', '00ff7f', [0.5, 0.5, 0.5],
                                   [0.5, 0.5, 0.5, 0.5]])
def test_visual_meta_converter(tmp_path, key, color):
    """
    Test that the RegionVisual converter can round-trip a RegionVisual object.
    """
    meta = examples.visual_meta()
    meta[key] = color
    filename = tmp_path / 'meta.asdf'
    with asdf.AsdfFile() as af:
        af['meta'] = meta
        af.write_to(filename)

    with asdf.open(filename) as af:
        meta2 = af['meta']

    assert isinstance(meta2, type(meta))
    assert meta2 == meta


@pytest.mark.parametrize('keys, schema',
                         [(RegionMeta.valid_keys, 'meta-1.0.0.yaml'),
                          (RegionVisual.valid_keys, 'visual-1.0.0.yaml')])
def test_valid_keys(keys, schema):
    """
    Test that the metadata converters allow all and only valid keys.
    """
    schema = get_pkg_data_filename(
        'schemas/' + schema, package='regions.io.asdf.resources')
    schema = asdf_schema.load_schema(schema)
    keys = list(keys)
    assert sorted(keys) == sorted(schema['properties'])


@pytest.mark.parametrize('example', [examples.regions,
                                     examples.regions_empty])
def test_regions(tmp_path, example):
    """
    Test a Regions object roundtrips.
    """
    region = example()
    filename = tmp_path / 'region.asdf'
    with asdf.AsdfFile() as af:
        af['reg'] = region
        af.write_to(filename)

    with asdf.open(filename) as af:
        result = af['reg']

    assert isinstance(result, type(region))
    assert region.regions == result.regions


def test_invalid_member(tmp_path):
    """
    Test that only valid region tags are serialized.
    """
    reg = examples.regions_empty()
    reg.regions.append(examples.pixcoord())
    filename = tmp_path / 'region.asdf'
    with asdf.AsdfFile() as af:
        af['reg'] = reg
        with pytest.raises(ValidationError):
            af.write_to(filename)
