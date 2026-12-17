# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converter for Lune regions in spherical sky coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'LuneSphericalSkyConverter',
]


class LuneSphericalSkyConverter(Converter):
    """
    ASDF converter for lune regions in spherical coordinates.
    """

    tags = ('tag:astropy.org:regions/lune_spherical_sky_region-*',)
    types = ('regions.shapes.lune.LuneSphericalSkyRegion',)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'center_gc1': obj.center_gc1,
            'center_gc2': obj.center_gc2,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    
    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.lune import LuneSphericalSkyRegion
        cen_gc1 = node['center_gc1']
        cen_gc2 = node['center_gc2']
        meta = node.get('meta')
        visual = node.get('visual')
        return LuneSphericalSkyRegion(center_gc1=cen_gc1, center_gc2=cen_gc2,
                                      meta=meta, visual=visual)
