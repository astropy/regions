# Licensed under a 3-clause BSD style license - see LICENSE.rst
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from regions.core import PixCoord
from regions.core.regions import Regions
from regions.shapes.circle import (CirclePixelRegion, CircleSkyRegion,
                                   CircleSphericalSkyRegion)
from regions.shapes.ellipse import EllipsePixelRegion, EllipseSkyRegion
from regions.shapes.point import PointPixelRegion, PointSkyRegion
from regions.shapes.polygon import (PolygonPixelRegion, PolygonSkyRegion,
                                    PolygonSphericalSkyRegion)
from regions.shapes.rectangle import RectanglePixelRegion, RectangleSkyRegion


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


def circle_pixel_region():
    return CirclePixelRegion(PixCoord(1, 2), 3,
                             meta=meta(), visual=visual_meta())


def circle_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return CircleSkyRegion(center, 3 * u.arcsec,
                           meta=meta(), visual=visual_meta())


def circle_spherical_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return CircleSphericalSkyRegion(center, 3 * u.arcsec,
                                    meta=meta(), visual=visual_meta())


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


def ellipse_pixel_region():
    return EllipsePixelRegion(PixCoord(1, 2), 3, 4, angle=23.2 * u.deg)


def ellipse_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return EllipseSkyRegion(center, 3 * u.arcsec, 4 * u.arcsec,
                            angle=30 * u.deg,
                            meta=meta(), visual=visual_meta())


def rectangle_pixel_region():
    return RectanglePixelRegion(PixCoord(1, 2), 3, 4,
                                angle=30 * u.deg,
                                meta={'comment': 'test'},
                                visual={'color': 'red'})


def rectangle_sky_region():
    center = SkyCoord(ra=1 * u.deg, dec=2 * u.deg, frame='icrs')
    return RectangleSkyRegion(center, 3 * u.arcsec, 4 * u.arcsec,
                              meta=meta(), visual=visual_meta())


def ds9_dashed_region():
    from regions import Regions
    region_str = 'image\ncircle(10,10,3) # fill=1 dash=1 dashlist=4 2'
    return Regions.parse(region_str, format='ds9')[0]


def regions():
    ellipse_sky = ellipse_sky_region()
    ellipse = ellipse_pixel_region()
    circle = circle_pixel_region()
    circle_sky = circle_sky_region()
    circle_sph_sky = circle_spherical_sky_region()
    rectangle = rectangle_pixel_region()
    rectangle_sky = rectangle_sky_region()
    regs = Regions([circle, circle_sky,
                    circle_sph_sky, rectangle, rectangle_sky,
                    ellipse_sky, ellipse])
    return regs


def regions_empty():
    return Regions()


# vertices for polygons
x, y = [45, 45, 55, 60], [75, 70, 65, 75]


def polygon_pixel_region():
    return PolygonPixelRegion(vertices=PixCoord(x, y))


def polygon_sky_region():
    vertices = SkyCoord(ra=x * u.deg, dec=y * u.deg, frame='icrs')
    return PolygonSkyRegion(vertices=vertices)


def polygon_spherical_sky_region():
    vertices = SkyCoord(ra=x * u.deg, dec=y * u.deg, frame='fk4')
    return PolygonSphericalSkyRegion(vertices=vertices)


def point_pixel_region():
    return PointPixelRegion(center=PixCoord(45., 75.))


def point_sky_region():
    center = SkyCoord(ra=45. * u.deg, dec=75. * u.deg, frame='icrs')
    return PointSkyRegion(center=center)
