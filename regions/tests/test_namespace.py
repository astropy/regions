# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the top-level regions namespace.
"""

import sys
import types

import pytest

import regions


def test_core_is_package():
    """
    Test that ``regions.core`` is the ``regions.core`` package and not
    the ``regions.core.core`` submodule.
    """
    assert regions.core is sys.modules['regions.core']

    import regions.core.metadata as metadata_module

    assert metadata_module is sys.modules['regions.core.metadata']
    assert regions.core.metadata is metadata_module


@pytest.mark.parametrize('name', ['annulus', 'circle', 'compound', 'crtf',
                                  'ds9', 'fits', 'metadata', 'pixcoord',
                                  'regions'])
def test_no_leaked_submodules(name):
    """
    Test that the subpackage submodules are not exposed on ``regions``.
    """
    assert not hasattr(regions, name)


def test_subpackage_api():
    """
    Test that the public API of each subpackage is available on
    ``regions`` and that no module objects are exported.
    """
    for subpackage in (regions.core, regions.io, regions.shapes):
        assert subpackage.__all__
        for name in subpackage.__all__:
            obj = getattr(regions, name)
            assert obj is getattr(subpackage, name)
            assert not isinstance(obj, types.ModuleType)

    for name in ('PixCoord', 'CirclePixelRegion', 'CircleSkyRegion',
                 'Regions', 'RegionMeta', 'RegionVisual',
                 'CRTFRegionParserError', 'make_example_dataset'):
        assert hasattr(regions, name)
