# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Regions is an Astropy coordinated package to provide tools for region
handling.
"""

from ._utils.examples import *  # noqa: F403
from .core import *  # noqa: F403
from .io import *  # noqa: F403
from .shapes import *  # noqa: F403

try:
    from .version import version as __version__
except ImportError:
    __version__ = ''


def __getattr__(name):
    if name == 'Meta':  # deprecated in 0.14
        from .core.metadata import _get_deprecated_meta
        return _get_deprecated_meta()
    msg = f'module {__name__!r} has no attribute {name!r}'
    raise AttributeError(msg)
