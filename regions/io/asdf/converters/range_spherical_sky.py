# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
ASDF converter for Range regions in spherical sky coordinates.
"""
from asdf.extension import Converter

__all__ = [
    'RangeSphericalSkyConverter',
]


class RangeSphericalSkyConverter(Converter):
    """
    ASDF converter for range regions in spherical coordinates.
    """

    tags = ('tag:astropy.org:regions/range_spherical_sky_region-*',)
    types = ('regions.shapes.range.RangeSphericalSkyRegion',)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002
        node = {
            'frame': obj.frame,
            'longitude_range': obj.longitude_range,
            'latitude_range': obj.latitude_range,
            'meta': obj.meta,
            'visual': obj.visual}
        return node

    
    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.shapes.range import RangeSphericalSkyRegion
        frame = node['frame']
        longitude_range = node['longitude_range']
        latitude_range = node['latitude_range']
        meta = node.get('meta')
        visual = node.get('visual')
        return RangeSphericalSkyRegion(frame=frame,
                                       longitude_range=longitude_range,
                                       latitude_range=latitude_range,
                                       meta=meta, visual=visual)
