# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converter for Circle regions in pixel, sky and spherical coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'CirclePixelConverter',
    'CircleSkyConverter',
    'CircleSphericalSkyConverter',
]


class _CircleConverter(Converter):
    """
    Base class for ASDF converters for circular regions.
    """

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'center': obj.center,
            'radius': obj.radius,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    def _from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        center = node['center']
        radius = node['radius']
        meta = node.get('meta')
        visual = node.get('visual')
        return (center, radius, meta, visual)


class CirclePixelConverter(_CircleConverter):
    """
    ASDF converter for circle regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/circle_pixel_region-*',)
    types = ('regions.shapes.circle.CirclePixelRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.circle import CirclePixelRegion
        center, radius, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return CirclePixelRegion(center=center, radius=radius,
                                 meta=meta, visual=visual)


class CircleSkyConverter(_CircleConverter):
    """
    ASDF converter for circle regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/circle_sky_region-*',)
    types = ('regions.shapes.circle.CircleSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.circle import CircleSkyRegion
        center, radius, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return CircleSkyRegion(center=center, radius=radius,
                               meta=meta, visual=visual)


class CircleSphericalSkyConverter(_CircleConverter):
    """
    ASDF converter for circle regions in spherical sky coordinates.
    """

    tags = ('tag:astropy.org:regions/circle_spherical_sky_region-*',)
    types = ('regions.shapes.circle.CircleSphericalSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.circle import CircleSphericalSkyRegion
        center, radius, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return CircleSphericalSkyRegion(center=center, radius=radius,
                                        meta=meta, visual=visual)
