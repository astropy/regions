# Licensed under a 3-clause BSD style license - see LICENSE.rst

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
        Not used. This argument is accepted because `Regions.read`
        always passes it to the reader.

    Returns
    -------
    regions : `regions.Regions`
        A `Regions` object containing a list of `~regions.Region`
        objects.
    """
    import asdf

    with asdf.open(filename) as fh:
        return fh['regions']
