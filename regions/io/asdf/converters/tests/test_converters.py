# Licensed under a 3-clause BSD style license - see LICENSE.rst
import asdf
import pytest

from . import examples


@pytest.mark.parametrize('example', [examples.pixcoord,
                                     examples.pixcoord_array],
                         ids=lambda example: example.__name__)
def test_pixcoord_converter(tmp_path, example):
    """
    Test that the ``PixCoord`` converter can round-trip a ``PixCoord``
    object.
    """
    region = example()
    filename = tmp_path / 'region.asdf'
    with asdf.AsdfFile() as af:
        af['region'] = region
        af.write_to(filename)

    with asdf.open(filename) as af:
        region2 = af['region']

    assert isinstance(region2, type(region))
    assert region2 == region
