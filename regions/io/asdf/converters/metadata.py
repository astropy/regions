# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converter for RegionMeta and RegionVisual.
"""
from asdf.extension import Converter

__all__ = [
    'RegionMetaConverter',
    'RegionVisualConverter',
]


class RegionMetaConverter(Converter):
    """
    ASDF converter for RegionMeta.
    """

    tags = ('tag:astropy.org:regions/meta-*',)
    types = ('regions.core.metadata.RegionMeta',)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002

        meta = dict(obj.items())
        return meta

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.core.metadata import RegionMeta
        return RegionMeta(**node)


class RegionVisualConverter(Converter):
    """
    ASDF converter for RegionVisual.
    """

    tags = ('tag:astropy.org:regions/visual-*',)
    types = ('regions.core.metadata.RegionVisual',)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        return dict(obj.items())

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.core.metadata import RegionVisual

        # asdf reads an (offset, dashes) tuple back as a list, but
        # matplotlib accepts only the tuple form
        node = dict(node)
        linestyle = node.get('linestyle')
        if isinstance(linestyle, list):
            offset, dashes = linestyle
            node['linestyle'] = (offset, tuple(dashes))
        return RegionVisual(**node)
