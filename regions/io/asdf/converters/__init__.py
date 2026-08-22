# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converters.
"""
from importlib.util import find_spec

_ASDF_INSTALLED = find_spec('asdf') is not None

_ASDF_ASTROPY_INSTALLED = (_ASDF_INSTALLED
                           and find_spec('asdf_astropy') is not None)


__all__ = []


if _ASDF_INSTALLED:
    from .circle_region import CirclePixelConverter
    from .pixel_coords import PixCoordConverter
    from .metadata import RegionMetaConverter, RegionVisualConverter

    __all__ = [
        'CirclePixelConverter',
        'PixCoordConverter',
        'RegionMetaConverter',
        'RegionVisualConverter',
    ]

if _ASDF_ASTROPY_INSTALLED:
    from .circle_region import (
        CircleSkyConverter,
        CircleSphericalSkyConverter,
    )
    from .ellipse_region import EllipseConverter
    from .rectangle_region import RectangleConverter

    __all__ += [
        'CircleSkyConverter',
        'CircleSphericalSkyConverter',
        'EllipseConverter',
        'RectangleConverter',
    ]
