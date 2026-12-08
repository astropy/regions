# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This module provides classes to handle region metadata.
"""
import re
import warnings
from copy import deepcopy
from types import MappingProxyType

from astropy.utils.exceptions import AstropyDeprecationWarning

from regions._utils.markers import (boxcircle, ds9_valid_symbols,
                                    parse_ds9_symbol)

__all__ = ['RegionMeta', 'RegionVisual']

# The matplotlib keywords that set a color.
_MPL_COLOR_KEYS = ('color', 'edgecolor', 'facecolor', 'markeredgecolor',
                   'markerfacecolor')

# The matplotlib text keywords that a fontproperties keyword sets.
_MPL_FONT_KEYS = ('fontfamily', 'fontsize', 'fontstyle', 'fontweight')

# The CRTF bold font styles and the matplotlib font style for each. CASA
# reads bold italic as "bold-italic" and writes it as "itatlic_bold".
_CRTF_BOLD_FONTSTYLES = MappingProxyType({'bold': 'normal',
                                          'bold-italic': 'italic',
                                          'itatlic_bold': 'italic'})

# The visual keys that each matplotlib artist supports, paired with the
# matplotlib keyword that they set. If several keys set the same
# keyword, the last one takes precedence.
_MPL_KEYMAPS = MappingProxyType({
    'Text': (('color', 'color'),
             ('font', 'fontfamily'),
             ('fontname', 'fontfamily'),
             ('fontsize', 'fontsize'),
             ('fontstyle', 'fontstyle'),
             ('fontweight', 'fontweight'),
             ('usetex', 'usetex'),
             ('textangle', 'rotation'),
             ('rotation', 'rotation')),
    'Line2D': (('color', 'color'),
               ('linestyle', 'linestyle'),
               ('linewidth', 'linewidth'),
               ('dashes', 'dashes'),
               ('marker', 'marker'),
               ('markersize', 'markersize'),
               ('markeredgewidth', 'markeredgewidth')),
    'Patch': (('color', 'edgecolor'),
              ('color', 'facecolor'),
              ('edgecolor', 'edgecolor'),
              ('facecolor', 'facecolor'),
              ('fill', 'fill'),
              ('linestyle', 'linestyle'),
              ('linewidth', 'linewidth')),
    'point': (('color', 'color'),
              ('edgecolor', 'markeredgecolor'),
              ('facecolor', 'markerfacecolor'),
              ('fill', 'fillstyle'),
              ('symbol', 'marker'),
              ('marker', 'marker'),
              ('symsize', 'markersize'),
              ('markersize', 'markersize'),
              ('linewidth', 'markeredgewidth'),
              ('symthick', 'markeredgewidth'),
              ('markeredgewidth', 'markeredgewidth')),
})

# The matplotlib keywords that set a size or a width.
_MPL_NUMBER_KEYS = ('fontsize', 'linewidth', 'markeredgewidth', 'markersize')


def _to_number(value):
    """
    Convert a numeric string to a `float`.

    The CRTF and DS9 readers store sizes and widths as strings. Any
    other value, including a string that is not a number such as the
    ``'large'`` font size, is returned unchanged.

    Parameters
    ----------
    value : object
        The value.

    Returns
    -------
    result : object
        The `float` value of a numeric string, or the input value.
    """
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return value
    return value


def _to_bool(value):
    """
    Convert a value to a `bool`.

    The CRTF reader stores booleans as strings. The strings
    ``'false'``, ``'no'``, ``'off'``, ``'none'``, ``'0'``, and the empty
    string are `False`, in any case.

    Parameters
    ----------
    value : object
        The value.

    Returns
    -------
    result : bool
        The boolean value.
    """
    if isinstance(value, str):
        false_values = ('false', 'no', 'off', 'none', '0', '')
        return value.strip().lower() not in false_values
    return bool(value)


def _to_mpl_color(color, *, ds9_green=False):
    """
    Convert a CRTF or DS9 color to a matplotlib color.

    CRTF hex colors have no leading "#". DS9 hex colors can have three
    or four digits per channel, which are truncated to two digits. Any
    other color is returned unchanged.

    Parameters
    ----------
    color : object
        The color.

    ds9_green : bool, optional
        Whether to convert the color name green to the DS9 green, which
        is brighter than the matplotlib green.

    Returns
    -------
    result : object
        The color that matplotlib can use.
    """
    if not isinstance(color, str):
        return color
    if ds9_green and color.lower() == 'green':
        # X11/mpl green is #008000, ds9 uses #00ff00
        return '#00ff00'
    if re.fullmatch('[0-9a-fA-F]{6}', color):
        return f'#{color}'
    if re.fullmatch('#([0-9a-fA-F]{9}|[0-9a-fA-F]{12})', color):
        ndigits = (len(color) - 1) // 3
        channels = (color[idx:idx + 2]
                    for idx in range(1, len(color), ndigits))
        return f'#{"".join(channels)}'
    return color


class _Meta(dict):
    """
    A base class for region metadata.

    Only the keys in ``valid_keys`` are allowed. The keys in
    ``key_mapping`` are aliases that are stored as the valid key they
    map to. An alias can be used to get, set, or delete an item, but
    it is not in the stored keys. If a mapping has both an alias and
    its valid key, the valid key takes precedence.

    Parameters
    ----------
    seq : dict-like, optional
        A dictionary, other mapping object, or iterable of key and
        value pairs to initialize the metadata.

    **kwargs
        Additional keyword arguments to initialize the metadata.
    """

    valid_keys = ()
    key_mapping = MappingProxyType({})

    def __init__(self, seq=None, **kwargs):
        super().__init__()
        if seq is None:
            seq = ()
        self.update(seq, **kwargs)

    def _map_key(self, key):
        """
        Return the valid key for an input key, which can be an alias.
        """
        return self.key_mapping.get(key, key)

    def _validate_key(self, key):
        """
        Validate an input key, which can be an alias, and return its
        valid key.

        A `KeyError` is raised if the key is not valid.
        """
        valid_key = self._map_key(key)
        if valid_key not in self.valid_keys:
            msg = (f'{key!r} is not a valid key for '
                   f'{type(self).__name__}. The valid keys are '
                   f'{", ".join(self.valid_keys)}.')
            raise KeyError(msg)
        return valid_key

    def __setitem__(self, key, value):
        super().__setitem__(self._validate_key(key), value)

    def __getitem__(self, key):
        try:
            return super().__getitem__(self._map_key(key))
        except KeyError:
            raise KeyError(key) from None

    def __delitem__(self, key):
        try:
            super().__delitem__(self._map_key(key))
        except KeyError:
            raise KeyError(key) from None

    def __contains__(self, key):
        return super().__contains__(self._map_key(key))

    def __ior__(self, other):
        self.update(other)
        return self

    def get(self, key, default=None):
        """
        Return the value for a key, or a default if the key is not set.

        Parameters
        ----------
        key : str
            The key to look up.

        default : object, optional
            The value to return if the key is not set.

        Returns
        -------
        result : object
            The value for the key or the default.
        """
        return super().get(self._map_key(key), default)

    def pop(self, key, *args):
        """
        Remove a key and return its value.

        Parameters
        ----------
        key : str
            The key to remove.

        *args : object, optional
            The value to return if the key is not set. If it is not
            input, a `KeyError` is raised for a key that is not set.

        Returns
        -------
        result : object
            The value for the key or the default.
        """
        try:
            return super().pop(self._map_key(key), *args)
        except KeyError:
            raise KeyError(key) from None

    def update(self, *args, **kwargs):
        """
        Update the metadata with the input keys and values.

        The metadata are not changed if any of the keys are invalid.

        Parameters
        ----------
        *args : dict-like
            A dictionary, other mapping object, or iterable of key and
            value pairs to update the metadata. Only one argument can
            be input.

        **kwargs
            Additional keyword arguments to update the metadata. They
            take precedence over the positional argument.
        """
        new = {}
        for other in (dict(*args), kwargs):
            for key, value in other.items():
                valid_key = self._validate_key(key)
                if valid_key != key and valid_key in other:
                    # The valid key takes precedence over its alias.
                    continue
                new[valid_key] = value
        super().update(new)

    def setdefault(self, key, value=None):
        """
        Return the value for a key, setting it first if it is not set.

        Parameters
        ----------
        key : str
            The key to look up.

        value : object, optional
            The value to set if the key is not set.

        Returns
        -------
        result : object
            The value for the key.
        """
        return super().setdefault(self._validate_key(key), value)

    def copy(self):
        """
        Make a deep copy of this object.
        """
        return deepcopy(self)


class RegionMeta(_Meta):
    """
    A dictionary subclass that holds the meta attributes of the region.

    Only the keys in ``valid_keys`` are allowed. Like a `dict`, it is
    initialized with an optional mapping or iterable of key and value
    pairs, and optional keyword arguments.
    """

    valid_keys = ('background', 'comment', 'component', 'composite', 'corr',
                  'delete', 'edit', 'fixed', 'frame', 'highlite', 'include',
                  'label', 'line', 'move', 'name', 'range', 'restfreq',
                  'rotate', 'select', 'source', 'tag', 'text', 'textrotate',
                  'type', 'veltype')


class RegionVisual(_Meta):
    """
    A dictionary subclass which holds the visual attributes of the
    region.

    Only the keys in ``valid_keys`` are allowed. The ``'point'`` and
    ``'width'`` keys are aliases that are stored as ``'symbol'`` and
    ``'linewidth'``, respectively. Like a `dict`, it is initialized
    with an optional mapping or iterable of key and value pairs, and
    optional keyword arguments.
    """

    valid_keys = ('color', 'dash', 'dashlist', 'fill', 'font',
                  'fontname', 'fontsize', 'fontstyle', 'fontweight',
                  'labeloff', 'labelpos', 'labelcolor', 'line', 'linestyle',
                  'linewidth', 'marker', 'markersize', 'symbol', 'symsize',
                  'symthick', 'textangle', 'textrotate', 'usetex',
                  'default_style', 'dashes', 'markeredgewidth', 'rotation',
                  'facecolor', 'edgecolor')

    key_mapping = MappingProxyType({'point': 'symbol',
                                    'width': 'linewidth'})

    def _define_default_mpl_kwargs(self, artist):
        """
        Define the default matplotlib kwargs for the specified artist.

        The kwargs depend on the value of the ``'default_style'`` key,
        which is set to ``'ds9'`` when reading DS9 region files. If
        this key is not set or is set to ``'mpl'`` or `None`, then
        the matplotlib defaults are used, with two exceptions. Fill is
        turned off for the ``'Patch'`` and ``'point'`` artists, and the
        ``'point'`` artist has a circle marker.

        Parameters
        ----------
        artist : {'Text', 'Line2D', 'Patch', 'point'}
            The matplotlib artist type. 'point' is a special case for
            Line2D with a marker only.

        Returns
        -------
        result : dict
            A dictionary of matplotlib keyword arguments.
        """
        default_style = self.get('default_style')
        if default_style not in (None, 'mpl', 'ds9'):
            msg = (f'default_style {default_style!r} is not supported. It '
                   "must be 'mpl', 'ds9', or None.")
            raise ValueError(msg)

        kwargs = {}
        if default_style == 'ds9':
            green = '#00ff00'
            if artist == 'Patch':
                kwargs['edgecolor'] = green
                kwargs['facecolor'] = green
            else:
                kwargs['color'] = green

            if artist == 'Text':
                kwargs['horizontalalignment'] = 'center'
                kwargs['verticalalignment'] = 'center'
            elif artist == 'point':  # Line2D with marker only
                kwargs['marker'] = boxcircle
                kwargs['markersize'] = 11
        elif artist == 'point':  # Line2D with marker only
            kwargs['marker'] = 'o'

        if artist == 'Patch':
            kwargs['fill'] = False
        elif artist == 'point':
            kwargs['fillstyle'] = 'none'

        return kwargs

    def _to_mpl_kwargs(self, artist):
        """
        Convert the visual metadata to a dictionary of matplotlib
        keyword arguments for the given artist.

        The keys that the artist does not support and the keys with a
        value of `None` are ignored. The values that the CRTF and DS9
        readers store are converted to values that matplotlib accepts.

        Parameters
        ----------
        artist : {'Text', 'Line2D', 'Patch', 'point'}
            The matplotlib artist type. 'point' is a special case for
            Line2D with a marker only.

        Returns
        -------
        result : dict
            A dictionary of matplotlib keyword arguments.
        """
        kwargs = {}
        for key, mpl_key in _MPL_KEYMAPS[artist]:
            if self.get(key) is not None:
                kwargs[mpl_key] = self[key]

        ds9_green = self.get('default_style') == 'ds9'
        for key in _MPL_COLOR_KEYS:
            if key in kwargs:
                kwargs[key] = _to_mpl_color(kwargs[key], ds9_green=ds9_green)

        for key in ('fill', 'usetex'):
            if key in kwargs:
                kwargs[key] = _to_bool(kwargs[key])
        if 'fillstyle' in kwargs:
            filled = _to_bool(kwargs['fillstyle'])
            kwargs['fillstyle'] = 'full' if filled else 'none'

        marker = kwargs.get('marker')
        if (isinstance(marker, str)
                and (symbol := parse_ds9_symbol(marker)) is not None):
            name, size = symbol
            kwargs['marker'] = ds9_valid_symbols[name]
            if size is not None:
                kwargs.setdefault('markersize', size)

        fontsize = kwargs.get('fontsize')
        if isinstance(fontsize, str):  # CRTF font size in points
            kwargs['fontsize'] = fontsize.removesuffix('pt')

        # Matplotlib 3.10 fails to draw a patch with a string linewidth.
        for key in _MPL_NUMBER_KEYS:
            if key in kwargs:
                kwargs[key] = _to_number(kwargs[key])

        fontstyle = kwargs.get('fontstyle')
        if isinstance(fontstyle, str):
            fontstyle = fontstyle.lower()
            if fontstyle == 'roman':  # DS9 name for normal
                fontstyle = 'normal'
            elif fontstyle in _CRTF_BOLD_FONTSTYLES:
                fontstyle = _CRTF_BOLD_FONTSTYLES[fontstyle]
                kwargs.setdefault('fontweight', 'bold')
            kwargs['fontstyle'] = fontstyle

        return kwargs

    @staticmethod
    def _normalize_mpl_kwargs(artist, kwargs):
        """
        Replace the matplotlib keyword aliases with the full names.

        Parameters
        ----------
        artist : {'Text', 'Line2D', 'Patch', 'point'}
            The matplotlib artist type.

        kwargs : dict
            The matplotlib keyword arguments, which can include aliases
            such as ``lw`` for ``linewidth``.

        Returns
        -------
        result : dict
            A dictionary of matplotlib keyword arguments.
        """
        from matplotlib import cbook
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        from matplotlib.text import Text

        artist_classes = {'Text': Text, 'Line2D': Line2D, 'Patch': Patch,
                          'point': Line2D}
        return cbook.normalize_kwargs(kwargs, artist_classes[artist])

    def define_mpl_kwargs(self, artist, *, overrides=None):
        """
        Define a dictionary of matplotlib keywords for the input
        ``artist`` from the region's ``visual`` properties.

        The visual keys are translated to matplotlib keywords, which
        are returned with their full names (e.g., ``linewidth`` and
        not ``lw``). The keys that the artist does not support and the
        keys with a value of `None` are ignored. CRTF and DS9 hex
        colors are converted to matplotlib hex colors.

        Parameters
        ----------
        artist : {'Text', 'Line2D', 'Patch', 'point'}
            The matplotlib artist type. 'point' is a special case for
            Line2D with a marker only.

        overrides : dict, optional
            Matplotlib keyword arguments that override the visual
            properties. The color keywords with a value of `None` are
            ignored. A ``color`` keyword overrides all of the color
            properties, a ``linestyle`` keyword also overrides the
            ``dashes`` property, and a ``fontproperties`` keyword
            overrides all of the font properties.

        Returns
        -------
        result : dict
            A dictionary of matplotlib keyword arguments.

        Raises
        ------
        ValueError
            If ``artist`` is not supported or if the
            ``'default_style'`` key is not ``'mpl'``, ``'ds9'``, or
            `None`.
        """
        if artist not in _MPL_KEYMAPS:
            msg = f'artist "{artist}" is not supported'
            raise ValueError(msg)

        mpl_kwargs = self._define_default_mpl_kwargs(artist)
        mpl_kwargs.update(self._to_mpl_kwargs(artist))

        if overrides:
            overrides = self._normalize_mpl_kwargs(artist, overrides)
            overrides = {key: value for key, value in overrides.items()
                         if value is not None or key not in _MPL_COLOR_KEYS}
            if 'color' in overrides:
                for key in _MPL_COLOR_KEYS:
                    mpl_kwargs.pop(key, None)
            if 'linestyle' in overrides:
                mpl_kwargs.pop('dashes', None)
            if 'fontproperties' in overrides:
                # Matplotlib applies fontproperties before the other
                # keywords, so the visual font keywords would win.
                for key in _MPL_FONT_KEYS:
                    mpl_kwargs.pop(key, None)
            mpl_kwargs.update(overrides)

        return mpl_kwargs


def _get_deprecated_meta():
    """
    Return the deprecated ``Meta`` class and emit a deprecation warning.

    It is called from a module ``__getattr__`` function, so the warning
    points to the code that accessed the ``Meta`` attribute.

    Returns
    -------
    result : type
        The base class of `RegionMeta` and `RegionVisual`.
    """
    msg = ('The Meta class is deprecated and will be removed in a future '
           'version.')
    warnings.warn(msg, AstropyDeprecationWarning, stacklevel=3)
    return _Meta


def __getattr__(name):
    if name == 'Meta':  # deprecated in 0.14
        return _get_deprecated_meta()
    msg = f'module {__name__!r} has no attribute {name!r}'
    raise AttributeError(msg)
