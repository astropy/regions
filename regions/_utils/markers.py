# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This module provides the matplotlib markers for the DS9 point symbols.
"""
from regions._utils.optional_deps import HAS_MATPLOTLIB

__all__ = []

if not HAS_MATPLOTLIB:
    boxcircle = '8'  # octagon
    arrow = '^'  # triangle
else:
    import matplotlib.path as mpath

    vertices = [[0., -1.], [0.2652031, -1.],
                [0.51957987, -0.89463369], [0.70710678, -0.70710678],
                [0.89463369, -0.51957987], [1., -0.2652031],
                [1., 0.], [1., 0.2652031], [0.89463369, 0.51957987],
                [0.70710678, 0.70710678], [0.51957987, 0.89463369],
                [0.2652031, 1.], [0., 1.], [-0.2652031, 1.],
                [-0.51957987, 0.89463369], [-0.70710678, 0.70710678],
                [-0.89463369, 0.51957987], [-1., 0.2652031],
                [-1., 0.], [-1., -0.2652031],
                [-0.89463369, -0.51957987],
                [-0.70710678, -0.70710678],
                [-0.51957987, -0.89463369], [-0.2652031, -1.],
                [0., -1.], [0., -1.], [0., -1.], [1., -1.], [1., 1.],
                [-1., 1.], [-1., -1.], [0., -1.]]
    codes = [1, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
             4, 4, 4, 4, 4, 4, 4, 79, 1, 2, 2, 2, 2, 79]
    boxcircle = mpath.Path(vertices, codes)

    arrow_verts = [[-1, 0], [0, 0], [-1, 1], [0, 0], [0, 1]]
    arrow = mpath.Path(arrow_verts, codes=None)


# mapping from ds9 point symbols to matplotlib marker symbols
ds9_valid_symbols = {'circle': 'o',
                     'box': 's',
                     'diamond': 'D',
                     'x': 'x',
                     'cross': '+',
                     'arrow': arrow,
                     'boxcircle': boxcircle}


def parse_ds9_symbol(symbol):
    """
    Parse a DS9 point symbol into its name and size.

    A DS9 point symbol is a name that a size can follow (e.g.,
    ``'diamond 11'``).

    Parameters
    ----------
    symbol : str
        The DS9 point symbol.

    Returns
    -------
    result : tuple of str or `None`
        The name and the size of the DS9 point symbol. The size is
        `None` if it is not input. `None` is returned if the input is
        not a DS9 point symbol.
    """
    parts = symbol.split()
    if not 1 <= len(parts) <= 2 or parts[0] not in ds9_valid_symbols:
        return None
    name = parts[0]
    size = parts[1] if len(parts) == 2 else None
    return name, size
