# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converters for ellipse and rectangle regions in pixel and sky coordinates.
"""
from asdf.extension import Converter
from astropy import units as u

__all__ = [
    'EllipsePixelConverter', 'EllipseSkyConverter',
    'RectanglePixelConverter', 'RectangleSkyConverter',
]


class _BaseEllipseRectangleConverter(Converter):
    """
    Base class for ellipse and rectangle converters.
    """

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'center': obj.center,
            'width': obj.width,
            'height': obj.height,
            'angle': obj.angle,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    def _from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        center = node['center']
        width = node['width']
        height = node['height']
        angle = node.get('angle', 0 * u.deg)
        meta = node.get('meta')
        visual = node.get('visual')
        return center, width, height, angle, meta, visual


class EllipsePixelConverter(_BaseEllipseRectangleConverter):
    """
    ASDF converter for ellipse regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/ellipse_pixel_region-*',)
    types = ('regions.shapes.ellipse.EllipsePixelRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.ellipse import EllipsePixelRegion
        pars = self._from_yaml_tree(node, tag, ctx)
        center, width, height, angle, meta, visual = pars

        return EllipsePixelRegion(center=center,
                                  width=width,
                                  height=height,
                                  angle=angle,
                                  meta=meta,
                                  visual=visual)


class EllipseSkyConverter(_BaseEllipseRectangleConverter):
    """
    ASDF converter for ellipse regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/ellipse_sky_region-*',)
    types = ('regions.shapes.ellipse.EllipseSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.ellipse import EllipseSkyRegion
        pars = self._from_yaml_tree(node, tag, ctx)
        center, width, height, angle, meta, visual = pars

        return EllipseSkyRegion(center=center,
                                width=width,
                                height=height,
                                angle=angle,
                                meta=meta,
                                visual=visual)


class RectanglePixelConverter(_BaseEllipseRectangleConverter):
    """
    ASDF converter for rectangle regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/rectangle_pixel_region-*',)
    types = ('regions.shapes.rectangle.RectanglePixelRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.rectangle import RectanglePixelRegion
        pars = self._from_yaml_tree(node, tag, ctx)
        center, width, height, angle, meta, visual = pars
        return RectanglePixelRegion(center=center,
                                    width=width,
                                    height=height,
                                    angle=angle,
                                    meta=meta, visual=visual)


class RectangleSkyConverter(_BaseEllipseRectangleConverter):
    """
    ASDF converter for rectangle regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/rectangle_sky_region-*',)
    types = ('regions.shapes.rectangle.RectangleSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.rectangle import RectangleSkyRegion
        pars = self._from_yaml_tree(node, tag, ctx)
        center, width, height, angle, meta, visual = pars
        return RectangleSkyRegion(center=center,
                                  width=width,
                                  height=height,
                                  angle=angle,
                                  meta=meta, visual=visual)
