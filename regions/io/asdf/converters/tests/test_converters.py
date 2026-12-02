# Licensed under a 3-clause BSD style license - see LICENSE.rst

import asdf
import pytest

from .. import _ASDF_INSTALLED
from . import examples

if not _ASDF_INSTALLED:
    pytest.skip('ASDF is not installed', allow_module_level=True)


@pytest.mark.parametrize('example', [examples.pixcoord,
                                     examples.pixcoord_array],
                         ids=lambda example: example.__name__)
def test_region_converters(tmp_path, example):
    """
    Test that the Region converters can round-trip a Region object.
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
