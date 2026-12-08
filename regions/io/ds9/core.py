# Licensed under a 3-clause BSD style license - see LICENSE.rst
import itertools

from regions._utils.markers import arrow, boxcircle
from regions.shapes import (CircleAnnulusPixelRegion, CircleAnnulusSkyRegion,
                            CirclePixelRegion, CircleSkyRegion,
                            EllipseAnnulusPixelRegion, EllipseAnnulusSkyRegion,
                            EllipsePixelRegion, EllipseSkyRegion,
                            LinePixelRegion, LineSkyRegion, PointPixelRegion,
                            PointSkyRegion, PolygonPixelRegion,
                            PolygonSkyRegion, RectangleAnnulusPixelRegion,
                            RectangleAnnulusSkyRegion, RectanglePixelRegion,
                            RectangleSkyRegion, TextPixelRegion, TextSkyRegion)

__all__ = []


def make_region_template():
    return itertools.chain(('coord', 'coord'), itertools.cycle(('length',)))


def make_polygon_template():
    return itertools.cycle(('coord',))


# mappings from DS9 frames to astropy coordinates frames
ds9_frame_map = {'image': 'image',
                 'icrs': 'icrs',
                 'fk5': 'fk5',
                 'j2000': 'fk5',
                 'fk4': 'fk4',
                 'b1950': 'fk4',
                 'galactic': 'galactic',
                 'ecliptic': 'barycentricmeanecliptic'}

# mappings from DS9 shape to region class
pixel_map = {'circle': CirclePixelRegion,
             'ellipse': EllipsePixelRegion,
             'box': RectanglePixelRegion,
             'polygon': PolygonPixelRegion,
             'annulus': CircleAnnulusPixelRegion,
             'ellipse_annulus': EllipseAnnulusPixelRegion,
             'rectangle_annulus': RectangleAnnulusPixelRegion,
             'line': LinePixelRegion,
             'point': PointPixelRegion,
             'text': TextPixelRegion}

sky_map = {'circle': CircleSkyRegion,
           'ellipse': EllipseSkyRegion,
           'box': RectangleSkyRegion,
           'polygon': PolygonSkyRegion,
           'annulus': CircleAnnulusSkyRegion,
           'ellipse_annulus': EllipseAnnulusSkyRegion,
           'rectangle_annulus': RectangleAnnulusSkyRegion,
           'line': LineSkyRegion,
           'point': PointSkyRegion,
           'text': TextSkyRegion}

ds9_shape_to_region = {}
ds9_shape_to_region['pixel'] = pixel_map
ds9_shape_to_region['sky'] = sky_map


ds9_params_template = {'point': ('coord', 'coord'),
                       'text': ('coord', 'coord'),
                       'circle': ('coord', 'coord', 'length'),
                       'line': ('coord', 'coord', 'coord', 'coord'),
                       'ellipse': make_region_template(),
                       'annulus': make_region_template(),
                       'box': make_region_template(),
                       'polygon': make_polygon_template()}


# mapping from regions shapes to ds9 shape formats
# unsupported ds9 shapes:
# vector, ruler, compass, projection, panda, epanda, bpanda
ds9_shape_templates = {'circle': ('circle',
                                  '{center},{radius}'),
                       'ellipse': ('ellipse',
                                   '{center},{width},{height}'
                                   ',{angle}'),
                       'rectangle': ('box',
                                     '{center},{width},{height},{angle}'),
                       'circleannulus': ('annulus',
                                         '{center},{inner_radius},'
                                         '{outer_radius}'),
                       'ellipseannulus': ('ellipse',
                                          '{center},{inner_width},'
                                          '{inner_height},'
                                          '{outer_width},'
                                          '{outer_height},{angle}'),
                       'rectangleannulus': ('box',
                                            '{center},{inner_width},'
                                            '{inner_height},{outer_width},'
                                            '{outer_height},{angle}'),
                       'polygon': ('polygon',
                                   '{vertices}'),
                       'line': ('line',
                                '{start},{end}'),
                       'point': ('point', '{center}'),
                       'text': ('text', '{center}')}


# mapping from ds9 point symbols to matplotlib marker symbols
ds9_valid_symbols = {'circle': 'o',
                     'box': 's',
                     'diamond': 'D',
                     'x': 'x',
                     'cross': '+',
                     'arrow': arrow,
                     'boxcircle': boxcircle}


class DS9ParserError(Exception):
    """
    A custom exception for DS9 parsing errors.
    """
