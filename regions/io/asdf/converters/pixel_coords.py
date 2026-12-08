# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""
ASDF converter for PixCoord object.
"""
import numpy as np
from asdf.extension import Converter

from regions.core.pixcoord import PixCoord

__all__ = [
    'PixCoordConverter',
]


class PixCoordConverter(Converter):
    """
    ASDF converter for pixel coordinates.
    """

    tags = ('tag:astropy.org:regions/pixcoord-*',)
    types = (PixCoord,)

    def to_yaml_tree(self, obj, tag, ctx):  # noqa: ARG002

        return {
            'x': obj.x,
            'y': obj.y,
        }

    def from_yaml_tree(self, node, tag, ctx):  # noqa: ARG002
        # A file is not always validated against the schema when it is
        # read, so values that the schema does not allow are rejected
        # here.
        coords = {}
        for name in ('x', 'y'):
            value = np.asarray(node[name])
            if value.dtype.kind not in 'biuf':
                msg = (f'The PixCoord {name!r} values must be real '
                       f'numbers, but have dtype {value.dtype}.')
                raise TypeError(msg)
            coords[name] = value
        return PixCoord(**coords)
