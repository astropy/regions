# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This module provides classes to handle region metadata.
"""
import re
from copy import deepcopy

from regions._utils.markers import boxcircle

__all__ = ['RegionMeta', 'RegionVisual']


def _to_mpl_color(color):
    """
    Convert a CRTF or DS9 hex color to a matplotlib color.

    CRTF hex colors have no leading "#". DS9 hex colors can have three
    or four digits per channel, which are truncated to two digits. Any
    other color is returned unchanged.

    Parameters
    ----------
    color : object
        The color.

    Returns
    -------
    result : object
        The color that matplotlib can use.
    """
    if not isinstance(color, str):
        return color
    if re.fullmatch('[0-9a-fA-F]{6}', color):
        return f'#{color}'
    if re.fullmatch('#([0-9a-fA-F]{9}|[0-9a-fA-F]{12})', color):
        ndigits = (len(color) - 1) // 3
        channels = (color[idx:idx + 2]
                    for idx in range(1, len(color), ndigits))
        return f'#{"".join(channels)}'
    return color


class Meta(dict):
    """
    A base class for region metadata.

    Only the keys in ``valid_keys`` are allowed. The keys in
    ``key_mapping`` are aliases that are stored as the valid key they
    map to. If both an alias and its valid key are input, the valid
    key takes precedence.

    Parameters
    ----------
    seq : dict-like, optional
        A dictionary, other mapping object, or iterable of key and
        value pairs to initialize the metadata.

    **kwargs
        Additional keyword arguments to initialize the metadata.
    """

    valid_keys = ()
    key_mapping = {}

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
        Return the valid key for an input key, which can be an alias.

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
        return super().__getitem__(self._map_key(key))

    def __delitem__(self, key):
        super().__delitem__(self._map_key(key))

    def __contains__(self, key):
        return super().__contains__(self._map_key(key))

    def __or__(self, other):
        if not isinstance(other, dict):
            return NotImplemented
        new = type(self)(self)
        new.update(other)
        return new

    def __ror__(self, other):
        if not isinstance(other, dict):
            return NotImplemented
        new = type(self)(other)
        new.update(self)
        return new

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
        return super().pop(self._map_key(key), *args)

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
            Additional keyword arguments to update the metadata.
        """
        other = dict(*args, **kwargs)
        new = {}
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
        if key not in self:
            self[key] = value
        return self[key]

    def copy(self):
        """
        Make a deep copy of this object.
        """
        return deepcopy(self)


class RegionMeta(Meta):
    """
    A dictionary subclass that holds the meta attributes of the region.

    Only the keys in ``valid_keys`` are allowed.
    """

    valid_keys = ('background', 'comment', 'component', 'composite', 'corr',
                  'delete', 'edit', 'fixed', 'frame', 'highlite', 'include',
                  'label', 'line', 'move', 'name', 'range', 'restfreq',
                  'rotate', 'select', 'source', 'tag', 'text', 'textrotate',
                  'type', 'veltype')


class RegionVisual(Meta):
    """
    A dictionary subclass which holds the visual attributes of the
    region.

    Only the keys in ``valid_keys`` are allowed. The ``'point'`` and
    ``'width'`` keys are aliases that are stored as ``'symbol'`` and
    ``'linewidth'``, respectively.
    """

    valid_keys = ('color', 'dash', 'dashlist', 'fill', 'font',
                  'fontname', 'fontsize', 'fontstyle', 'fontweight',
                  'labeloff', 'labelpos', 'labelcolor', 'line', 'linestyle',
                  'linewidth', 'marker', 'markersize', 'symbol', 'symsize',
                  'symthick', 'textangle', 'textrotate', 'usetex',
                  'default_style', 'dashes', 'markeredgewidth', 'rotation',
                  'facecolor', 'edgecolor')

    key_mapping = {'point': 'symbol', 'width': 'linewidth'}

    # The visual keys that each matplotlib artist supports, mapped to
    # the matplotlib keyword. If several keys map to the same keyword,
    # the last one takes precedence.
    _mpl_keymaps = {
        'Text': {'color': 'color',
                 'font': 'family',
                 'fontname': 'fontname',
                 'fontsize': 'size',
                 'fontstyle': 'style',
                 'fontweight': 'weight',
                 'usetex': 'usetex',
                 'textangle': 'rotation',
                 'rotation': 'rotation'},
        'Line2D': {'color': 'color',
                   'linestyle': 'linestyle',
                   'linewidth': 'linewidth',
                   'dashes': 'dashes',
                   'marker': 'marker',
                   'markersize': 'markersize',
                   'markeredgewidth': 'markeredgewidth'},
        'Patch': {'color': 'edgecolor',
                  'edgecolor': 'edgecolor',
                  'facecolor': 'facecolor',
                  'fill': 'fill',
                  'linestyle': 'linestyle',
                  'linewidth': 'linewidth'},
        'point': {'color': 'markeredgecolor',
                  'fill': 'fillstyle',
                  'symbol': 'marker',
                  'marker': 'marker',
                  'symsize': 'markersize',
                  'markersize': 'markersize',
                  'linewidth': 'markeredgewidth',
                  'symthick': 'markeredgewidth',
                  'markeredgewidth': 'markeredgewidth'},
    }

    def _define_default_mpl_kwargs(self, artist):
        """
        Define the default matplotlib kwargs for the specified artist.

        The kwargs depend on the value of the ``'default_style'`` key,
        which is set to ``'ds9'`` when reading DS9 region files. If
        this key is not set or is set to ``'mpl'`` or `None`, then
        the matplotlib defaults are used, with the exception that fill
        is turned off for the ``'Patch'`` and ``'point'`` artists.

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
            kwargs['color'] = '#00ff00'  # green
            if artist == 'Text':
                kwargs['ha'] = 'center'  # text horizontal alignment
                kwargs['va'] = 'center'  # text vertical alignment
            elif artist == 'point':  # Line2D with marker only
                kwargs['marker'] = boxcircle
                kwargs['markersize'] = 11
                kwargs['markeredgecolor'] = kwargs.pop('color')
                kwargs['fillstyle'] = 'none'
            elif artist == 'Patch':
                kwargs['edgecolor'] = kwargs.pop('color')
                kwargs['fill'] = False

        elif artist == 'Patch':
            # The only change from the matplotlib defaults is no fill.
            kwargs['fill'] = False
        elif artist == 'point':  # Line2D with marker only
            kwargs['fillstyle'] = 'none'
            kwargs['marker'] = 'o'

        return kwargs

    def _to_mpl_kwargs(self, artist):
        """
        Convert the visual metadata to a dictionary of matplotlib
        keyword arguments for the given artist.

        The keys that the artist does not support are ignored. CRTF
        and DS9 hex colors are converted to matplotlib hex colors.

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
        for key, mpl_key in self._mpl_keymaps[artist].items():
            if key in self:
                kwargs[mpl_key] = self[key]

        for key in ('color', 'edgecolor', 'facecolor', 'markeredgecolor'):
            if key in kwargs:
                kwargs[key] = _to_mpl_color(kwargs[key])

        if 'fillstyle' in kwargs:
            kwargs['fillstyle'] = 'full' if kwargs['fillstyle'] else 'none'

        style = kwargs.get('style')
        if style == 'roman':  # DS9 name for normal
            kwargs['style'] = 'normal'
        elif style in ('bold', 'bold-italic'):  # CRTF font styles
            kwargs['style'] = 'italic' if 'italic' in style else 'normal'
            kwargs.setdefault('weight', 'bold')

        if self.get('default_style') == 'ds9':
            for key, val in kwargs.items():
                if isinstance(val, str) and val.lower() == 'green':
                    # X11/mpl green is #008000, ds9 uses #00ff00
                    kwargs[key] = '#00ff00'

        return kwargs

    def define_mpl_kwargs(self, artist):
        """
        Define a dictionary of matplotlib keywords for the input
        ``artist`` from the region's ``visual`` properties.

        The visual keys are translated to matplotlib keywords. The
        keys that the artist does not support are ignored.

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
        if artist not in self._mpl_keymaps:
            msg = f'artist "{artist}" is not supported'
            raise ValueError(msg)

        kwargs = self._define_default_mpl_kwargs(artist)
        kwargs.update(self._to_mpl_kwargs(artist))

        return kwargs
