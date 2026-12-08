# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This subpackage defines region shapes.
"""

from . import (annulus, circle, ellipse, line, lune, point, polygon, range,
               rectangle, text)
from .annulus import *  # noqa: F403
from .circle import *  # noqa: F403
from .ellipse import *  # noqa: F403
from .line import *  # noqa: F403
from .lune import *  # noqa: F403
from .point import *  # noqa: F403
from .polygon import *  # noqa: F403
from .range import *  # noqa: F403
from .rectangle import *  # noqa: F403
from .text import *  # noqa: F403

__all__ = (annulus.__all__
           + circle.__all__
           + ellipse.__all__
           + line.__all__
           + lune.__all__
           + point.__all__
           + polygon.__all__
           + range.__all__
           + rectangle.__all__
           + text.__all__)
