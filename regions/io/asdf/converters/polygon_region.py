# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converters for Polygon regions in pixel, sky and spherical coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'PolygonPixelConverter',
    'PolygonSkyConverter',
    'PolygonSphericalSkyConverter',
]


class _PolygonConverter(Converter):
    """
    Base class for ASDF converter for polygon regions.
    """

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'vertices': obj.vertices,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    def _from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        vertices = node['vertices']
        meta = node.get('meta')
        visual = node.get('visual')
        return (vertices, meta, visual)


class PolygonPixelConverter(_PolygonConverter):
    """
    ASDF converter for polygon regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/polygon_pixel_region-*',)
    types = ('regions.shapes.polygon.PolygonPixelRegion',
             'regions.shapes.polygon.RegularPolygonPixelRegion')

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.polygon import PolygonPixelRegion
        vertices, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return PolygonPixelRegion(vertices, meta=meta, visual=visual)


class PolygonSkyConverter(_PolygonConverter):
    """
    ASDF converter for polygon regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/polygon_sky_region-*',)
    types = ('regions.shapes.polygon.PolygonSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.polygon import PolygonSkyRegion
        vertices, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return PolygonSkyRegion(vertices, meta=meta, visual=visual)


class PolygonSphericalSkyConverter(_PolygonConverter):
    """
    ASDF converter for polygon regions in spherical coordinates.
    """

    tags = ('tag:astropy.org:regions/polygon_spherical_sky_region-*',)
    types = ('regions.shapes.polygon.PolygonSphericalSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.polygon import PolygonSphericalSkyRegion
        vertices, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return PolygonSphericalSkyRegion(vertices, meta=meta, visual=visual)
