# Licensed under a 3-clause BSD style license - see LICENSE.rst
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from regions.core import PixCoord
from regions.shapes.circle import (CirclePixelRegion, CircleSkyRegion,
                                   CircleSphericalSkyRegion)
from regions.shapes.ellipse import EllipsePixelRegion, EllipseSkyRegion
from regions.shapes.rectangle import RectanglePixelRegion, RectangleSkyRegion

parameters = {
    'PixCoord': ['x', 'y'],
    'CirclePixelRegion': ['center', 'radius'],
    'CircleSkyRegion': ['center', 'radius'],
    'CircleSphericalSkyRegion': ['center', 'radius'],
    'EllipsePixelRegion': ['center', 'width', 'height', 'angle'],
    'EllipseSkyRegion': ['center', 'width', 'height', 'angle'],
    'RectanglePixelRegion': ['center', 'width', 'height', 'angle'],
    'RectangleSkyRegion': ['center', 'width', 'height', 'angle'],
    'RegionMeta': [],
    'RegionVisual': [],
}


def pixcoord():
    return PixCoord(1, 2), parameters['PixCoord']


def pixcoord_float():
    return PixCoord(1.5, 2.5), parameters['PixCoord']


def pixcoord_nonfinite():
    return PixCoord(np.nan, np.inf), parameters['PixCoord']


def pixcoord_array():
    return PixCoord(np.array([1, 2]), np.array([3, 4])), parameters['PixCoord']


def pixcoord_array_float32():
    return (PixCoord(np.array([1.5, 2.5], dtype=np.float32),
                     np.array([3.5, 4.5], dtype=np.float32)),
            parameters['PixCoord'])


def pixcoord_array_2d():
    return PixCoord(np.arange(6.0).reshape(2, 3),
                    np.arange(6.0, 12.0).reshape(2, 3)), parameters['PixCoord']


def pixcoord_array_empty():
    return PixCoord(np.array([]), np.array([])), parameters['PixCoord']


def circle_pixel_region():
    return (CirclePixelRegion(PixCoord(1, 2), 3),
            parameters['CirclePixelRegion'])


def circle_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return (CircleSkyRegion(center, 3 * u.arcsec),
            parameters['CircleSkyRegion'])


def circle_spherical_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return (CircleSphericalSkyRegion(center, 3 * u.arcsec),
            parameters['CircleSphericalSkyRegion'])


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
    return RegionMeta(**meta), parameters['RegionMeta']


def visual_meta():
    from regions.core.metadata import RegionVisual
    visual_meta = {
        'color': 'red',
        'linestyle': '-',
        'linewidth': 1.0,
        'fill': 1,
    }
    return RegionVisual(**visual_meta), parameters['RegionVisual']


def ellipse_pixel_region():
    return (EllipsePixelRegion(PixCoord(1, 2), 3, 4),
            parameters['EllipsePixelRegion'])


def ellipse_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return EllipseSkyRegion(center, 3 * u.arcsec, 4 * u.arcsec,
                            angle=30 * u.deg), parameters['EllipseSkyRegion']


def rectangle_pixel_region():
    return (RectanglePixelRegion(PixCoord(1, 2), 3, 4,
            angle=30 * u.deg, meta={'comment': 'test'},
            visual={'color': 'red'}),
            parameters['RectanglePixelRegion'])


def rectangle_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return (RectangleSkyRegion(center, 3 * u.arcsec, 4 * u.arcsec),
            parameters['RectangleSkyRegion'])
