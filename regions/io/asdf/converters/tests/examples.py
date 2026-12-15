# Licensed under a 3-clause BSD style license - see LICENSE.rst
import numpy as np
from astropy import units as u

from regions.core import PixCoord


def pixcoord():
    return PixCoord(1, 2)


def pixcoord_float():
    return PixCoord(1.5, 2.5)


def pixcoord_nonfinite():
    return PixCoord(np.nan, np.inf)


def pixcoord_array():
    return PixCoord(np.array([1, 2]), np.array([3, 4]))


def pixcoord_array_float32():
    return PixCoord(np.array([1.5, 2.5], dtype=np.float32),
                    np.array([3.5, 4.5], dtype=np.float32))


def pixcoord_array_2d():
    return PixCoord(np.arange(6.0).reshape(2, 3),
                    np.arange(6.0, 12.0).reshape(2, 3))


def pixcoord_array_empty():
    return PixCoord(np.array([]), np.array([]))


def meta():
    from regions.core.metadata import RegionMeta
    meta = {
        'background': 1,
        'comment': 'This is a test',
        'corr': 'LL',
        'delete': 1,
        'edit': 1,
        'fixed': 1,
        'frame': 'LSRD',
        'include': 1,
        'label': 'Test',
        'line': [1, 1],
        'move': 1,
        'range': [-320 * u.m / u.s, -330 * u.m / u.s],
        'restfreq': 1.42 * u.GHz,
        'rotate': 1,
        'select': 1,
        'source': 0,
        'tag': ['{Group 1}', '{Group 2}'],
        'veltype': 'RADIO',
    }
    return RegionMeta(**meta)


def visual_meta():
    from regions.core.metadata import RegionVisual
    visual_meta = {
        'color': 'red',
        'linestyle': '-',
        'linewidth': 1.0,
        'fill': 1,
    }
    return RegionVisual(**visual_meta)
