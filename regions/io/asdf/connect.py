# Licensed under a 3-clause BSD style license - see LICENSE.rst
from astropy.utils.data import get_readable_fileobj

from regions.core import Region, Regions
from regions.core.registry import RegionsRegistry

__all__ = []


@RegionsRegistry.register(Region, 'identify', 'asdf')
@RegionsRegistry.register(Regions, 'identify', 'asdf')
def is_asdf(methodname, filepath):
    """
    Identify an ASDF region file.

    Parameters
    ----------
    methodname : {'read', 'write'}
        The method name called that needs auto-identification.

    filepath : str
        The path to the file.

    Returns
    -------
    result : bool
        Returns `True` if the given file is an ASDF file.
    """
    all_exten = ('.asdf',)
    exten = {'read': all_exten[0], 'write': all_exten[0]}

    if methodname == 'write':
        return str(filepath).endswith(exten[methodname])

    elif methodname == 'read':
        if str(filepath).endswith(exten[methodname]):
            return True
        else:
            with get_readable_fileobj(filepath, encoding='binary') as fileobj:
                signature = b'#ASDF'
                return fileobj.read(len(signature)) == signature

    else:
        return False
