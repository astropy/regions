# Licensed under a 3-clause BSD style license - see LICENSE.rst
import numpy as np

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
