# Licensed under a 3-clause BSD style license - see LICENSE.rst
import os

from regions.core import Region, Regions
from regions.core.registry import RegionsRegistry

__all__ = []


@RegionsRegistry.register(Region, 'serialize', 'asdf')
@RegionsRegistry.register(Regions, 'serialize', 'asdf')
def _serialize_asdf(regions):
    """
    Serialize a `~regions.core.Region` or `~regions.core.Regions` object to
    an ASDF-compatible object.

    Parameters
    ----------
    regions : list or `~regions.Region`
        A list of `~regions.Region` objects or a single region.

    Returns
    -------
    result : `~regions.core.Regions`
        A `~regions.core.Regions` object that can be serialized to ASDF.
    """
    if isinstance(regions, Region):
        regions = Regions([regions])
    else:
        regions = Regions(regions)
    return regions


@RegionsRegistry.register(Region, 'write', 'asdf')
@RegionsRegistry.register(Regions, 'write', 'asdf')
def _write_asdf(regions, filename, *, overwrite=False):
    """
    Write a ``Regions`` object to an ASDF file.

    Parameters
    ----------
    regions : list
        A list of `~regions.Region` objects.

    filename : str
        The output region filename.

    overwrite : bool, optional
        If `True`, overwrite the output file if it exists. If `False`
        (default) and the output file exists, an `OSError` is raised.
    """
    import asdf

    if os.path.lexists(filename) and not overwrite:
        raise OSError(f'{filename} already exists')

    output = _serialize_asdf(regions)
    fh = asdf.AsdfFile()
    fh['regions'] = output
    fh.write_to(filename)
