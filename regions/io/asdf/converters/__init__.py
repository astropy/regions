# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converters.
"""
from importlib.util import find_spec

_ASDF_INSTALLED = find_spec('asdf') is not None


__all__ = []


if _ASDF_INSTALLED:
    from .circle_region import (
        CirclePixelConverter, CircleSkyConverter, CircleSphericalSkyConverter)
    from .ellipse_rectangle_region import (
        EllipsePixelConverter, EllipseSkyConverter,
        RectanglePixelConverter, RectangleSkyConverter)
    from .pixel_coords import PixCoordConverter
    from .line_region import LinePixelConverter, LineSkyConverter
    from .lune_region import LuneSphericalSkyConverter
    from .metadata import RegionMetaConverter, RegionVisualConverter
    from .range_spherical_sky import RangeSphericalSkyConverter
    from .regions import RegionsConverter

    __all__ = [
        'CirclePixelConverter',
        'CircleSkyConverter',
        'CircleSphericalSkyConverter',
        'PixCoordConverter',
        'RegionMetaConverter',
        'RegionVisualConverter',
        'EllipsePixelConverter',
        'EllipseSkyConverter',
        'LinePixelConverter',
        'LineSkyConverter',
        'LuneSphericalSkyConverter',
        'RangeSphericalSkyConverter',
        'RectanglePixelConverter',
        'RectangleSkyConverter',
        'RegionsConverter',
    ]
