# Licensed under a 3-clause BSD style license - see LICENSE.rst

import asdf

from regions.core import Regions
from regions.core.registry import RegionsRegistry

__all__ = []


@RegionsRegistry.register(Regions, 'read', 'asdf')
def _read_asdf(filename, cache=False):
    """
    Read an ASDF region file.

    Parameters
    ----------
    filename : str
        The filename of the file to access.

    cache : bool or 'update', optional
        Whether to cache the contents of remote URLs. If 'update', check
        the remote URL for a new version but store the result in the
        cache.

    Returns
    -------
    regions : `regions.Regions`
        A `Regions` object containing a list of `~regions.Region`
        objects.
    """
    with asdf.open(filename) as fh:
        return fh['regions']
