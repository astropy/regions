Region Metadata
===============

A :class:`~regions.Region` object has both ``meta`` and
``visual`` attributes that store the metadata of the region. The
:class:`~regions.RegionMeta` and :class:`~regions.RegionVisual` classes
handle the general metadata and visual attributes, respectively. Both
behave like Python dictionaries.


General Metadata
----------------

The :class:`~regions.Region` ``meta`` attribute stores additional
metadata about the region such as labels, tags, comments, name, etc.
that are used for nondisplay tasks. It can also store the spectral
dimensions of the region.

The valid keys in the :class:`~regions.RegionMeta` object are:

* ``label``:

  - CRTF, DS9 (text label for a region)
  - Ex: meta['label'] = 'this is a circle'

* ``tag``:

  - DS9 (All regions may have zero or more tags associated with it,
    which may be used for grouping and searching.)

  - Ex: meta['tag'] = ['Group 1', 'Group 2']

* ``include``:

  - CRTF, DS9 (Region inclusion)
  - Possible Values: True, False
  - Ex: meta['include'] = True

* ``frame``:

  - CRTF (Frequency/Velocity Axis)
  - Possible values: 'REST', 'LSRK', 'LSRD', 'BARY', 'GEO', 'TOPO',
    'GALACTO', 'LGROUP', 'CMB'
  - Default: image value
  - Ex: meta['frame'] = 'TOPO'

* ``range``:

  - CRTF (Frequency/Velocity Range)
  - Possible units: GHz, MHz, kHz, km/s, Hz, channel, chan (=channel)
  - Default: image range
  - Format: [min, max]
  - Ex: meta['range'] = [-320 * u.m/u.sec, -330 * u.m/u.s]

* ``veltype``:

  - CRTF (Velocity Calculation)
  - Possible values: 'RADIO', 'OPTICAL', 'Z', 'BETA', 'GAMMA'
  - Default: image value
  - Ex: meta['veltype'] = 'RADIO'

* ``restfreq``:

  - CRTF (Rest Frequency)
  - Possible values: `~astropy.units.Quantity` object
  - Default: image value
  - Ex: meta['restfreq'] = Quantity("1.42GHz")

* ``corr``:

  - CRTF (Correlational Axis)
  - Possible values: 'I', 'Q', 'U', 'V', 'RR', 'RL', 'LR', 'LL',
    'XX', 'XY', 'YX', 'YY', 'RX', 'RY', 'LX', 'LY', 'XR', 'XL', 'YR',
    'YL', 'PP', 'PQ', 'QP', 'QQ', 'RCircular', 'LCircular', 'Linear',
    'Ptotal', 'Plinear', 'PFtotal', 'PFlinear', 'Pangle'
  - Default: all planes present in image
  - Ex: meta['corr'] = ['X', 'Y']

* ``comment``:

  - DS9, CRTF (Comment on the region)
  - Ex: meta['comment'] = 'Any comment for the region'

* ``line``:

  - DS9 (The line region may be rendered with arrows, one at each end.
    To indicate arrows, use the line property. A '1' indicates an arrow,
    '0' indicates no arrow.)
  - Ex: meta['line'] = [1, 1]

* ``name``:

  - The name of the region.
  - Ex: meta['name'] = 'Region 1'

* ``select``:

  - DS9 (The select property specifies if the user is allowed to select the
    region via the GUI.)
  - Ex: meta['select'] = 1

* ``highlite``:

  - DS9 (The Highlite property specifies if the edit handles become
    visible when the region is selected in the GUI.)
  - Ex: meta['highlite'] = 1

* ``fixed``:

  - DS9 (The Fixed in Size property specifies that the region does not
    change in size as the image magnification factor changes.)
  - Ex: meta['fixed'] = 1

* ``edit``:

  - DS9 (The Edit property specifies if the user is allowed to edit the
    region via the GUI.)
  - Ex: meta['edit'] = 1

* ``move``:

  - DS9 (The Move property specifies if the user is allowed to move the
    region via the GUI.)
  - Ex: meta['move'] = 1

* ``rotate``:

  - DS9 (The Rotate property specifies if the user is allowed to rotate
    the region via the GUI.)
  - Ex: meta['rotate'] = 1

* ``delete``:

  - DS9 (The Delete property specifies if the user is allowed to delete
    the region via the GUI.)
  - Ex: meta['delete'] = 1

* ``source``:

  - DS9 (The Source property flags the region as a source region
    for analysis (the opposite of background, and the default).)
  - Ex: meta['source'] = 1

* ``background``:

  - DS9 (The Background property flags the region as a background region
    for analysis (the opposite of source).)
  - Ex: meta['background'] = 1

* ``component``:

  - FITS (The component number from the COMPONENT column of a FITS
    region file. Shapes with the same component number form one region.)
  - Ex: meta['component'] = 1

* ``composite``:

  - DS9 (The Composite property groups multiple individual regions
    together so they behave and can be manipulated as a single combined
    region. This property is not currently used by regions.)
  - Ex: meta['composite'] = 1

* ``text``:

  - CRTF, DS9 (A text label attached to the region. For DS9, the label
    is stored here rather than in ``label``. CRTF also uses ``text``
    for the string of a text region.)
  - Ex: meta['text'] = "Source A"

* ``textrotate``:

  - DS9 (The Text Rotate property specifies if the text label rotates
    with the region.)
  - Ex: meta['textrotate'] = 1

* ``type``:

  - CRTF (Whether the shape is a region (``'reg'``, the default) or an
    annotation (``'ann'``). Annotations are for display only.)
  - Ex: meta['type'] = 'ann'


Visual Metadata
---------------

The :class:`~regions.Region` ``visual`` attribute stores visual
properties for the region such as color, font style, font size, line
width, line style, etc. The visual attributes are metadata meant to be
used to visualize regions, especially used by plotting libraries such as
`Matplotlib`_ .

When a region is plotted, the visual keys are translated to
`Matplotlib`_ keywords. The keys that the matplotlib artist for the
region does not support and the keys with a value of `None` are ignored.
Keywords input to the ``plot`` or ``as_artist`` methods override the
visual keys.

The valid keys in the `~regions.RegionVisual` class are:

* ``color``: CRTF, DS9 (Region, symbol and text color). It sets both
  the edge and the fill color, unless ``edgecolor`` or ``facecolor`` is
  set.

  - Possible values: any color recognized by `Matplotlib`_, including
    hex values. CRTF hex values without a leading ``#`` and DS9 hex
    values with three or four digits per channel are converted when
    plotting.
  - Default: color=green
  - Ex: visual['color'] = 'blue'

* ``dash``: Render region using dashed lines using current dashlist
  value.

* ``font``: CRTF, DS9 (Controls the typography of text labels.
  The DS9 reader splits it into ``fontname``, ``fontsize``, ``fontstyle``,
  and ``fontweight``.
  CRTF uses ``font`` for the font name.)

* ``dashlist``: Sets dashed line parameters. This does not render the
  region in dashed lines.

* ``dashes``: This is the matplotlib on/off dash sequence in points.
  The first number is the length of the dash, the second number is
  the length of the space.

* ``symsize``: Size of the symbol.

  - Ex: visual['symsize'] = 5

* ``symthick``: Thickness of the symbol.

  - Ex: visual['symthick'] = 2

* ``fontname``: Name of the font.

* ``fontsize``: Size of the font.

* ``fontstyle``: Style of the font.

* ``fontweight``: Weight of the font.

* ``usetex``: Boolean value whether the label uses TeX.

* ``default_style``: The style of the default matplotlib keyword
  arguments used when plotting the region. The DS9 reader sets it to
  'ds9', which uses the DS9 default colors and markers. If it is not
  set or is set to 'mpl', the matplotlib defaults are used, except that
  regions are not filled.

  - Ex: visual['default_style'] = 'ds9'

* ``labelcolor``: Color of the label.

* ``labelpos``: Position of the label.

* ``labeloff``: Label offset.

* ``linewidth``/``width``: Width of the line. The ``width`` key is an
  alias that is stored as ``linewidth``.

* ``linestyle``: Style of the line.

* ``marker``: Marker style.

* ``markersize``: Size of the marker.

* ``markeredgewidth``: Width of the marker edge.

* ``fill``: Boolean value whether the region is filled.

* ``line``: The line region may be rendered with arrows, one at each
  end. To indicate arrows, use the line property. A '1' indicates an
  arrow, '0' indicates no arrow.

* ``symbol``/``point``: CRTF, DS9 (Symbol for which a point region is
  described). The ``point`` key is an alias that is stored as
  ``symbol``.

  - Possible values: a DS9 point symbol name (``'circle'``, ``'box'``,
    ``'diamond'``, ``'cross'``, ``'x'``, ``'arrow'``, or
    ``'boxcircle'``) or a `Matplotlib`_ marker
  - Ex: visual['symbol'] = 'diamond'

* ``textangle``: DS9 (Angle of the text in degrees. The DS9 reader
  converts it to ``rotation`` for text regions.)

  - Ex: visual['textangle'] = 45

* ``textrotate``: DS9 (Whether the text rotates with the region. The
  DS9 reader applies ``textangle`` only if this is not 0.)

  - Ex: visual['textrotate'] = 1

* ``rotation``: Rotation angle of the text in degrees, for text regions.
  DS9 ``textangle`` is read into and written from this key.

  - Ex: visual['rotation'] = 45

* ``facecolor``: Fill color of the region. It is used only if ``fill``
  is `True`. The DS9 reader sets it from ``color``, and the DS9 writer
  writes it as ``color``.

  - Ex: visual['facecolor'] = 'red'

* ``edgecolor``: Edge color of the region. The DS9 reader sets it from
  ``color``, and the DS9 writer writes it as ``color``.

  - Ex: visual['edgecolor'] = 'blue'

* ``default_style``: The default plotting style. If set to ``'ds9'``,
  the DS9 plotting defaults are used. If not set or set to ``'mpl'`` or
  `None`, the `Matplotlib`_ defaults are used, with the exception that
  fill is turned off. The DS9 reader sets it to ``'ds9'``.

  - Ex: visual['default_style'] = 'ds9'
