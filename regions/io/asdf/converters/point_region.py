# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converters for Point regions in pixel and sky coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'PointPixelConverter',
    'PointSkyConverter',
]


class _PointConverter(Converter):
    """
    Base class for ASDF converter for point regions.
    """

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'center': obj.center,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    def _from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        center = node['center']
        meta = node.get('meta')
        visual = node.get('visual')
        return (center, meta, visual)


class PointPixelConverter(_PointConverter):
    """
    ASDF converter for point regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/point_pixel_region-*',)
    types = ('regions.shapes.point.PointPixelRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.point import PointPixelRegion
        center, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return PointPixelRegion(center, meta=meta, visual=visual)


class PointSkyConverter(_PointConverter):
    """
    ASDF converter for point regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/point_sky_region-*',)
    types = ('regions.shapes.point.PointSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.point import PointSkyRegion
        center, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return PointSkyRegion(center, meta=meta, visual=visual)
