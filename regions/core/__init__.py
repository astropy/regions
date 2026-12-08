# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This subpackage provides the core functionality for regions.
"""

from .attributes import *  # noqa: F403
from .bounding_box import *  # noqa: F403
from .compound import *  # noqa: F403
from .core import *  # noqa: F403
from .mask import *  # noqa: F403
from .metadata import *  # noqa: F403
from .pixcoord import *  # noqa: F403
from .regions import *  # noqa: F403


def __getattr__(name):
    if name == 'Meta':  # deprecated in 0.14
        from .metadata import _get_deprecated_meta
        return _get_deprecated_meta()
    msg = f'module {__name__!r} has no attribute {name!r}'
    raise AttributeError(msg)
