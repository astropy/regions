# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This subpackage provides tools for reading and writing region files.
"""

from . import asdf, crtf, ds9, fits
from .asdf.connect import *  # noqa: F403
from .asdf.read import *  # noqa: F403
from .asdf.write import *  # noqa: F403
from .crtf.connect import *  # noqa: F403
from .crtf.core import *  # noqa: F403
from .crtf.read import *  # noqa: F403
from .crtf.write import *  # noqa: F403
from .ds9.connect import *  # noqa: F403
from .ds9.core import *  # noqa: F403
from .ds9.read import *  # noqa: F403
from .ds9.write import *  # noqa: F403
from .fits.connect import *  # noqa: F403
from .fits.core import *  # noqa: F403
from .fits.read import *  # noqa: F403
from .fits.write import *  # noqa: F403

__all__ = (asdf.connect.__all__
           + asdf.read.__all__
           + asdf.write.__all__
           + crtf.connect.__all__
           + crtf.core.__all__
           + crtf.read.__all__
           + crtf.write.__all__
           + ds9.connect.__all__
           + ds9.core.__all__
           + ds9.read.__all__
           + ds9.write.__all__
           + fits.connect.__all__
           + fits.core.__all__
           + fits.read.__all__
           + fits.write.__all__)
