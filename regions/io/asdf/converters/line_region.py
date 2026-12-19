# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converter for Line regions in pixel and sky coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'LinePixelConverter',
    'LineSkyConverter',
]


class _LineConverter(Converter):
    """
    Base class for ASDF converters for line regions.
    """

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'start': obj.start,
            'end': obj.end,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    def _from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        start = node['start']
        end = node['end']
        meta = node.get('meta')
        visual = node.get('visual')
        return (start, end, meta, visual)


class LinePixelConverter(_LineConverter):
    """
    ASDF converter for line regions in pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/line_pixel_region-*',)
    types = ('regions.shapes.line.LinePixelRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.line import LinePixelRegion
        start, end, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return LinePixelRegion(start=start, end=end,
                               meta=meta, visual=visual)


class LineSkyConverter(_LineConverter):
    """
    ASDF converter for line regions in sky coordinates.
    """

    tags = ('tag:astropy.org:regions/line_sky_region-*',)
    types = ('regions.shapes.line.LineSkyRegion',)

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.line import LineSkyRegion
        start, end, meta, visual = self._from_yaml_tree(node, tag, ctx)
        return LineSkyRegion(start=start, end=end,
                             meta=meta, visual=visual)
