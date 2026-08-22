# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""
ASDF converter for PixCoord object.
"""

from asdf.extension import Converter


class RegionsConverter(Converter):
    tags = ('tag:astropy.org:regions/sregions-*',)
    types = ('regions.core.regions.Regions',)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002

        return obj.regions

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        from regions.core.regions import Regions
        print('node', node)
        return Regions(node)
