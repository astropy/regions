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
    from .point_region import PointPixelConverter, PointSkyConverter
    from .polygon_region import (
        PolygonPixelConverter, PolygonSkyConverter,
        PolygonSphericalSkyConverter)
    from .metadata import RegionMetaConverter, RegionVisualConverter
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
        'PointPixelConverter',
        'PointSkyConverter',
        'PolygonPixelConverter',
        'PolygonSkyConverter',
        'PolygonSphericalSkyConverter',
        'RectanglePixelConverter',
        'RectangleSkyConverter',
        'RegionsConverter',
    ]
