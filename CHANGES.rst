0.14 (unreleased)
-----------------

General
^^^^^^^

- Add missing metadata definitions to the documentation. [#726, #735]

New Features
^^^^^^^^^^^^

- Add an ASDF extension and implement serialization of
  ``PixCoord`` objects. [#702, #736]

- Add ASDF serialization of circle, ellipse, and rectangle regions, and
  ``RegionMeta`` and ``RegionVisual`` objects. [#723]

Bug Fixes
^^^^^^^^^

- Fixed the ``contains`` and ``covers`` methods of
  ``PolygonPixelRegion`` and ``RegularPolygonPixelRegion`` to return a
  scalar instead of a shape ``(1,)`` array for a scalar position. [#729]

- Fixed an occasional spurious ``RuntimeWarning`` from the
  ``discretize_boundary`` and ``to_polygon`` methods of the spherical
  sky regions, which wrapped uninitialized longitudes while
  concatenating the boundary edges. [#730]

- Fixed serializing and writing pixel regions to the CRTF format. Pixel
  regions are now always written in image coordinates with ``pix``
  units. Previously, they raised a ``UnitConversionError`` unless
  ``coordsys='image'`` was set, in which case the pixel values were
  written with ``deg`` units. [#737]

- Fixed ``RegionMeta`` and ``RegionVisual`` key handling. The
  ``RegionVisual`` key aliases are now recognized by the ``in``
  operator, ``del``, and the ``get`` and ``pop`` methods, the
  ``setdefault`` method no longer overwrites an existing value when
  called with an alias, and the ``KeyError`` for a missing alias names
  the alias. Keys set with the ``|=`` operator are now validated, and
  a mapping that is not a ``dict`` is now accepted as the initial
  value. [#738]

- Fixed plotting of regions whose ``visual`` attributes include keys
  that the matplotlib artist does not support, such as the ``symbol``,
  ``symsize``, and ``symthick`` keys set when reading CRTF files.
  These keys are now translated to matplotlib keywords or ignored, and
  ``visual`` values of ``None`` are treated as not set. [#738]

- Fixed plotting of the ``visual`` values that the CRTF and DS9
  readers store, including string values such as ``usetex=false`` and
  ``fontsize=11pt``, the CRTF and DS9 ``fontstyle`` values, CRTF hex
  colors without a leading ``#``, and DS9 hex colors with three or four
  digits per channel. With the ``'ds9'`` default style, the DS9 green
  color is now matched case-insensitively, and an array ``visual``
  value no longer raises an error. [#738]

- Fixed the ``color`` key in ``visual`` not setting the fill color of
  filled regions, and the ``edgecolor`` and ``facecolor`` keys raising
  an error when plotting point regions. A filled region read from a DS9
  file without a color is now filled with the DS9 default green
  instead of the matplotlib default color. [#738]

- Fixed matplotlib keywords input to the ``plot`` and ``as_artist``
  methods not always overriding the ``visual`` attributes of the
  region. Keywords now override the ``visual`` attributes whether they
  use the full matplotlib name, such as ``linewidth``, or an alias,
  such as ``lw``. A ``color`` keyword overrides all of the ``visual``
  colors, a ``linestyle`` keyword overrides the ``dashes`` key, a
  ``fontproperties`` keyword overrides the font keys, and a color
  keyword with a value of ``None`` is ignored. [#738]

- Fixed DS9 point symbol names, such as ``'diamond'``, set with the
  ``symbol`` or ``point`` key in ``visual`` not being plotted or written
  to DS9 files. The DS9 writer now also writes the ``symsize`` and
  ``symthick`` keys of point regions, keeps the ``boxcircle`` and
  ``arrow`` symbols of a copied region, and warns if the symbol has no
  DS9 equivalent. [#738]

- Fixed ``regions.core`` resolving to the ``regions.core.core``
  submodule instead of the ``regions.core`` subpackage, which broke
  imports such as ``import regions.core.metadata``. The submodules of
  the ``core``, ``shapes``, and ``io`` subpackages (e.g.,
  ``regions.circle`` or ``regions.fits``) are no longer exposed as
  attributes of the top-level ``regions`` namespace. [#739]

- Fixed several bugs in reading and writing FITS region files. Excluded
  ellipses were written with twice their size, and excluded rectangles
  and annuli were written with shape names that could not be read back
  in. Ellipse annulus axes are now read and written as semi-axis lengths
  in the FITS order (inner axes, then outer axes). Polygons with fewer
  vertices than others in the same file no longer gain extra vertices at
  the origin. The ``include`` metadata is no longer lost when reading
  files with a ``COMPONENT`` column. [#742]

API Changes
^^^^^^^^^^^

- ``PixCoord`` equality now treats NaN values in the same position as
  equal. [#723]

- The ``Meta`` base class of ``RegionMeta`` and ``RegionVisual`` is
  deprecated. [#738]

- The ``RegionMeta`` and ``RegionVisual`` ``update`` method no longer
  changes the object if any of the input keys are invalid, and it
  raises a ``TypeError`` instead of a ``ValueError`` if more than one
  positional argument is input. [#738]

- ``RegionVisual.define_mpl_kwargs`` now raises a ``ValueError`` if
  the ``default_style`` key is not ``'mpl'``, ``'ds9'``, or ``None``.
  [#738]

- The ``RegionMeta`` and ``RegionVisual`` ``valid_keys`` attributes are
  now tuples instead of lists, and the ``key_mapping`` attributes are
  read-only mappings. [#738]

- ``RegionVisual.define_mpl_kwargs`` now returns the matplotlib keywords
  with their full names, such as ``fontsize`` and
  ``horizontalalignment`` instead of ``size`` and ``ha``. For point
  regions it returns ``color`` instead of ``markeredgecolor``. It also
  has a new ``overrides`` keyword for matplotlib keywords that override
  the ``visual`` attributes. [#738]


0.13 (2026-10-16)
-----------------

General
^^^^^^^

- The minimum required Python is now 3.12. [#714]

- The minimum required Astropy is now 7.0. [#708]

- The minimum required Matplotlib is now 3.10. [#708]

- The ``pytest-astropy`` package is no longer required to run the test
  suite. The ``test`` extra now lists the individual pytest plugins.
  [#714]

New Features
^^^^^^^^^^^^

- Improved the performance of the region ``to_sky`` and ``to_pixel``
  conversions. The local WCS Jacobian now evaluates the WCS once for
  all positions through the low-level WCS interface, the mean pixel
  scale is computed in closed form, and the elliptical and rectangular
  annuli convert both of their shapes with one WCS evaluation in each
  direction. [#707]

Bug Fixes
^^^^^^^^^

- Fixed a doubled comma in the serialized CRTF output when ``range`` or
  ``corr`` is the only metadata of a region. [#700]
- Fixed an issue with frame standardization impacting creating
  compound regions with ``RangeSphericalSkyRegion`` instances. [#704]

- Fixed ``PixCoord`` to always store writable ``x`` and ``y`` arrays
  when its inputs are broadcast against each other. With NumPy 2.6 the
  arrays were read-only. [#710]

- Fixed the ``to_pixel`` methods of the rotated sky regions
  (``EllipseSkyRegion``, ``RectangleSkyRegion``,
  ``EllipseAnnulusSkyRegion``, ``RectangleAnnulusSkyRegion``, and the
  ``TextSkyRegion`` rotation) for a region whose center frame differs
  from the WCS celestial frame. The rotation angle is again measured in
  the frame of the region center, as in version 0.11. [#713]

- The local WCS Jacobians and pixel scales used by the region
  ``to_sky`` and ``to_pixel`` methods are now computed with central
  finite differences (half a pixel either side of the position) instead
  of one-sided 1-pixel differences. The one-sided differences were
  biased by half the curvature of the distortion field. [#707]

- The WCS helper functions now evaluate a ``gwcs`` transform with its
  bounding box disabled. Previously, regions within half a pixel of the
  array edge received NaN pixel scales because the finite-difference
  offsets fell outside the bounding box. [#707]

API Changes
^^^^^^^^^^^

- The ``to_pixel`` and ``to_sky`` methods of the circular regions now
  use the geometric mean of the two singular values of the local WCS
  Jacobian (the square root of its absolute determinant) as the
  isotropic pixel scale for every WCS. The scale preserves the area of
  the mapped circle and inverts exactly, so a conversion to pixels and
  back returns the original radius. Previously, a distorted WCS or a
  ``gwcs`` used the arithmetic mean of the singular values, and an
  undistorted ``astropy.wcs.WCS`` used the geometric mean of the x and
  y pixel scales. The radii are unchanged for undistorted WCS with
  orthogonal pixel axes. [#707]


0.12 (2026-06-24)
-----------------

General
^^^^^^^

- The minimum required NumPy is now 2.0. [#654]

- The minimum required Astropy is now 6.1.7. [#654, #690]

- The minimum required Matplotlib is now 3.9. [#654]

New Features
^^^^^^^^^^^^

- Added a ``to_polygon`` method to all region classes that returns a
  ``PolygonPixelRegion`` or ``PolygonSkyRegion`` approximation of the
  region. [#649]

- Improved pixel–sky coordinate conversions for nondistorted WCS
  objects, providing more accurate local pixel scales and North angle
  estimates. [#650, #651]

- Improved pixel–sky coordinate conversions for distorted WCS objects
  (e.g., SIP) and non-astropy WCS implementations (e.g., GWCS), enabling
  more accurate transformations for directed regions such as ellipses and
  rectangles. [#650, #651]

- Added an ``as_ellipse`` keyword to the ``to_pixel`` and ``to_sky``
  methods of circular and circular annulus region classes that allows
  the user to specify whether to return an elliptical region instead of
  a circular region when converting between pixel and sky coordinates.
  This is useful for cases where the WCS is distorted or has different
  pixel scales along different axes and the circular region would be
  significantly distorted in pixel or sky coordinates. [#652]

- Improved the string representations of all ``Regions`` and ``Region``
  objects. [#653]

- Regions now includes ``SphericalSkyRegion`` ("region-on-celestial-sphere"),
  complementing the implicitly planar ``SkyRegion`` ("region-on-images").
  ``SphericalSkyRegion`` does not require a WCS to determine whether points
  are contained within the region or not (unlike ``SkyRegion``).
  Additionally, ``SphericalSkyRegion`` classes include the method
  ``transform_to`` to transform the regions between different
  celestial coordinate reference frames.
  It is also possible to transform between spherical and planar
  (sky or pixel) regions (with ``to_sky``, ``to_pixel``, and ``to_spherical_sky``,
  as appropriate), with the option to capture boundary distortions due to
  WCS projection effects between spherical and planar geometries
  or to ignore them (e.g., assuming a circle stays a perfect circle).
  Current spherical shapes supported include: ``CircleSphericalSkyRegion``,
  ``CircleAnnulusSphericalSkyRegion``,
  ``PolygonSphericalSkyRegion`` (currently only supports convex polygons),
  ``RangeSphericalSkyRegion``  (i.e., bounded by ranges of longitude and/or latitude), and
  ``LuneSphericalSkyRegion`` (a slice between two great circles,
  such as between two lines of longitude).
  Support for additional spherical shapes, and for all cases of
  planar <-> spherical transformation (where well defined) may be added
  at a future date. [#618]

- Added a ``covers`` method to all pixel region classes
  (``CirclePixelRegion``, ``EllipsePixelRegion``,
  ``RectanglePixelRegion``, ``PolygonPixelRegion``,
  ``LinePixelRegion``, ``PointPixelRegion``, annulus pixel regions, and
  ``CompoundPixelRegion``) and to the corresponding sky region classes
  (``SkyRegion.covers``, ``SphericalSkyRegion.covers``, and all
  spherical sky region subclasses including ``LuneSphericalSkyRegion``,
  ``RangeSphericalSkyRegion``, ``WholeSphericalSkyRegion``,
  ``PolygonSphericalSkyRegion``, and
  ``CompoundSphericalSkyRegion``). This method checks whether points
  fall inside or on the boundary of a region, consistent with Shapely's
  ``covers`` function and DE-9IM semantics. [#680]

- The ``'exact'`` masking mode (i.e., the ``to_mask`` method) for
  rectangular and polygonal regions has been implemented. [#685]

Bug Fixes
^^^^^^^^^

- Fixed reading FITS region files whose ``SHAPE`` column values contain
  leading or trailing whitespace (e.g., from fixed-width
  character-column padding or cross-platform encoding quirks), which
  previously raised a spurious ``FITSParserError``. [#674]

- Fixed the ``to_sky`` and ``to_pixel`` conversions for
  elliptical and rectangular regions (and their annulus variants)
  so that the orientation is correct for a WCS with a flipped parity
  (e.g., North down, East left). Previously, such regions were
  mirrored about the x-axis. [#676]

- Fixed the local WCS Jacobian computation used by the ``to_sky`` and
  ``to_pixel`` methods so that it is well-conditioned at the celestial
  poles and across the RA = 0/360 degree wraparound. [#676]

- Fixed rectangular regions to use the SVD-based ellipse ``to_sky``
  and ``to_pixel`` conversions so that they round-trip correctly with a
  sheared WCS. [#676]

- Fixed ``Region`` comparison behavior so that numeric
  parameters (``PixCoord``, ``astropy.units.Quantity``, and
  ``astropy.coordinates.SkyCoord``) are compared using ``np.allclose``
  rather than exact equality, making equality checks more robust to
  floating-point precision differences. [#677]

API Changes
^^^^^^^^^^^

- The ``LinePixelRegion`` ``as_artist`` method now returns a
  ``matplotlib.lines.Line2D`` object instead of a
  ``matplotlib.patches.Arrow`` object. [#668]

- The ``contains`` method now consistently excludes the region boundary
  for all pixel regions, matching Shapely's ``contains`` function and
  DE-9IM semantics. Previously, ``EllipsePixelRegion.contains`` included
  the boundary and ``PolygonPixelRegion.contains`` treated boundary
  points inconsistently. Use the new ``covers`` method to include the
  boundary. [#680]

- The ``contains`` methods of all regions now ignore the ``'include'``
  metadata attribute (which was previously used to invert evaluation
  results), making containment and covering behavior depend solely on the
  geometric shape of the region. [#680]

- The ``make_example_dataset`` function is deprecated and will be
  removed in a future release. [#682]


0.11 (2025-11-05)
-----------------

General
^^^^^^^

- The minimum required Python is now 3.11. [#598]

- The minimum required NumPy is now 1.25. [#598]

- The minimum required Astropy is now 6.0. [#598]

- The minimum required Matplotlib is now 3.8. [#598]

- The minimum required Shapely is now 2.0. [#601]

Bug Fixes
^^^^^^^^^

- No longer overwrites input ``meta`` and ``visible`` values when
  initializing a ``CompoundSkyRegion``. [#628]


0.10 (2024-09-27)
-----------------

General
^^^^^^^

- Added support for NumPy 2.1.

API Changes
^^^^^^^^^^^

- The ``regions.test`` function has been removed. Instead use the
  ``pytest --pyarg regions`` command. [#549]


0.9 (2024-04-12)
----------------

General
^^^^^^^

- Added support for NumPy 2.0.

- The minimum required Python is now 3.10. [#547]

- The minimum required NumPy is now 1.23. [#547]

- The minimum required Astropy is now 5.1. [#547]

- The minimum required pytest-astropy is now 0.11. [#547]

- The minimum required sphinx-astropy is now 1.9. [#547]

Bug Fixes
^^^^^^^^^

- Fixed a bug where the text string of ``TextPixelRegion`` and
  ``TextSkyRegion`` was dropped when serializing or writing
  to a DS9 file. [#548]


0.8 (2023-11-16)
----------------

General
^^^^^^^

- The minimum required Python is now 3.9. [#517]

- The minimum required NumPy is now 1.22. [#517]

- The minimum required Matplotlib is now 3.5. [#517]

New Features
^^^^^^^^^^^^

- The ``Regions`` class can now be initialized without any arguments.
  [#527]

- The ``Regions`` ``extend`` method now can accept another ``Regions``
  object as input. [#527]

Bug Fixes
^^^^^^^^^

API Changes
^^^^^^^^^^^

- The ``Regions`` class and its ``append`` and ``extend`` methods now
  raise a ``TypeError`` for invalid inputs. [#527]


0.7 (2022-10-27)
----------------

New Features
^^^^^^^^^^^^

- Region meta and visual metadata can be now input as a ``dict``. [#462]

Bug Fixes
^^^^^^^^^

- Fixed an issue with the CRTF for certain malformed input. [#448]

- Fixed a bug where DS9 serialization of an empty list raised an error.
  [#449]

- Added validation to ``RegionMeta`` and ``RegionVisual`` ``update`` and
  ``setdefault`` methods. [#463]

- Fixed an issue reading CRTF file with labelcolor defined. [#473]

- Fixed a bug parsing CRTF files with ":" and "." coordinate separators.
  [#407]

API Changes
^^^^^^^^^^^

- Removed the deprecated ``BoundingBox`` class. Use
  ``RegionBoundingBox`` instead. [#456]


0.6 (2022-03-21)
----------------

New Features
^^^^^^^^^^^^

- Added the DS9 'boxcircle' point symbol. [#387]

- Added the ability to add and subtract ``PixCoord`` objects. [#396]

- Added an ``origin`` keyword to ``PolygonPixelRegion`` to allow
  specifying the vertices relative to an origin pixel. [#397]

- Added a ``RegularPolygonPixelRegion`` class. [#398]

- Added the ability to compare ``Region`` objects for equality. [#421]

- Added a ``copy`` method to ``RegionMeta`` and ``RegionVisual``. [#424]

- Added the ability to handle DS9 elliptical and rectangular annuli and
  multiannuli regions. [#436]

- Added the ability to handle DS9 composite regions. [#436]

- Added the ability to serialize sky regions in the DS9 file format using
  the coordinate frame of the ``SkyCoord`` object. [#436]

- Added the ability to serialize multiple regions in the DS9 file format
  that have different coordinate frames. [#436]

- Added the ability to parse FITS region ``rectangle`` and
  ``rotrectangle`` shapes. [#444]

Bug Fixes
^^^^^^^^^

- Fixed the DS9 default point symbol to use 'boxcircle'. [#387]

- Point symbol markers are no longer filled for consistency with DS9.
  [#387]

- Fixed an issue where plotting elliptical regions were incorrectly
  filled by default. [#389]

- Fixed an issue where compound region colors were being set correctly.
  [#389]

- Fixed an issue where sky/pixel conversions did not preserve ``meta``
  and ``visual`` data for some regions. [#420, #424]

- Fixed an issue with elliptical and rectangular annulus regions where
  the outer width/height could be smaller than the inner width/height.
  [#425]

- Fixed an issue converting elliptical and rectangular annulus regions
  between pixel and sky regions. [#425]

- Fixed the string representations of ``TextPixelRegion`` and
  ``TextSkyRegion`` to include quotes around the text parameter value.
  [#429]

- Fixed many issues with the DS9 parser and serializer in not
  consistently handling or preserving the region coordinate frame
  or region parameter units. [#436]

- Fixed handling of FITS shapes that are preceded by an exclamation
  mark. [#444]

- Fixed a bug where written FITS region files could not be read back in.
  [#444]

API Changes
^^^^^^^^^^^

- Removed the following deprecated I/O classes and functions:
  ``crtf_objects_to_string``, ``ds9_objects_to_string``,
  ``fits_region_object_to_table``, ``read_crtf``, ``read_ds9``,
  ``read_fits``, ``read_fits_region``, ``write_crtf``, ``write_ds9``,
  ``write_fits``, ``write_fits_region`` ``CRTFParser``, ``DS9Parser``,
  ``FITSRegionParser``, ``ShapeList``, and ``Shape``. The ``Regions``
  and ``Region`` objects now support this functionality via a unified
  I/O interface. [#386]

- Removed the deprecated ``BoundingBox`` ``slices`` attribute. [#386]

- The default matplotlib keywords that are used when plotting now depend
  on the value of ``self.visual['default_style']``. This keyword is
  currently set (to a value of 'ds9') only when reading DS9 region
  files. If set to 'ds9', DS9 plotting defaults are used. If not set or
  set to 'mpl' or None, then the matplotlib defaults will be used, with
  the exception that fill is turned off for Patch and Line2D artists.

- Renamed the ``BoundingBox`` class to ``RegionBoundingBox``. The old
  name is deprecated. [#427]

- A ``ValueError`` is raised if the radius, width, or height region
  parameters are not strictly positive (> 0). [#430]

- Added a ``precision`` keyword to the DS9 serializer and writer to
  specify the number of decimal places in output numbers. [#436]

- The ``errors`` keyword was removed from the DS9 parser and reader and
  the ``coordsys``, ``radunit``, and ``fmt`` keywords were removed from
  the DS9 serializer and writer.  The new ``precision`` keyword can be
  used when serializing and writing DS9 regions. [#436]

- The ``PixelRegion.plot()`` method now returns a
  ``matplotlib.artist.Artist`` object, which can be used in plot legends.
  [#441]

- FITS region files are now always parsed and serialized as
  ``PixelRegion`` objects. They can be converted to ``SkyRegion``
  objects using a WCS object. [#444]


0.5 (2021-07-20)
----------------

General
^^^^^^^

- The infrastructure of the package has been updated in line with the
  APE 17 guidelines. The main changes are that the ``python setup.py
  test`` and ``python setup.py build_docs`` commands will no longer
  work. The easiest way to replicate these commands is to install the
  tox package and run ``tox -e test`` and ``tox -e build_docs``. It is
  also possible to run pytest and sphinx directly. Other significant
  changes include switching to setuptools_scm to manage the version
  number, and adding a ``pyproject.toml`` to opt in to isolated builds
  as described in PEP 517/518. [#315]

- Bump the minimum required version of Astropy to 3.2.

New Features
^^^^^^^^^^^^

- Added a ``as_mpl_selector`` method to the rectangular and ellipse
  pixel-based regions. This method returns an interactive Matplotlib
  selector widget. [#317]

- Added a ``get_overlap_slices`` method to ``BoundingBox``. [#348]

- Added a ``center`` attribute to ``BoundingBox``. [#348]

- Added ``get_overlap_slices`` method to ``RegionMask``. [#350]

- Added ``get_values`` method to ``RegionMask``. [#351, #353]

- Added a ``Regions`` class with a unified I/O interface for reading,
  writing, parsing, and serializing regions. [#378]

- Added ``serialize`` and ``write`` methods to all ``Region``
  subclasses. [#378]

Bug Fixes
^^^^^^^^^

- Fixed an issue where ``RegionMask.multiply`` ``fill_value`` was not
  applied to pixels outside of the mask, but within the region bounding
  box. [#346]

- Fixed an issue where ``RegionMask.cutout`` would raise an error if
  ``fill_value`` was non-finite and the input array was integer type.
  [#346]

- A ``ValueError`` is now raised when calling ``BoundingBox.slices``
  when ``ixmin`` or ``iymin`` is negative. [#347]

- Fixed an issue in the DS9 parser where uppercase coordinate frames
  would fail. [#237]

- Fixed an issue where the CRTF file parser would fail if the CRTF
  version number was included on the first line. [#240]

- Fixed an issue where the CRTF file parser would fail if there was a
  space after the region name. [#271]

- Fixed an issue where the CRTF file parser was too restrictive about
  requiring the last and first polynomial coordinates to be the same.
  [#359, #362]

- Fixed a bug where an ``EllipsePixelRegion`` with zero height and/or
  width would raise a ``ValueError`` when creating a ``RegionMask``.
  [#363]

- Fixed parsing CRTF regions files that do not have a comma after the
  region. [#364]

- Fixed parsing CRTF regions files that contain a ``symthick`` value.
  [#365]

- Fixed an issue where ``PointPixelRegion`` objects would not plot.
  [#366]

- Fixed an issue where DS9 annulus regions with more than one annulus
  would not be parsed correctly. Such regions are skipped for now. [#371]

- Fixed an issue where ``Angle`` values for ``SkyRegion`` shape
  parameters could be incorrectly serialized. [#380]

- Fixed an issue where a semicolon in the DS9 text field would raise an
  error. [#381,#383]

- Fixed an issue where DS9 regions without metadata would not be parsed
  correctly. [#382]

- Fixed an issue parsing spaces in DS9 region metadata. [#384]

API Changes
^^^^^^^^^^^

- Deprecated the ``BoundingBox`` ``slices`` attribute. [#348]

- The ``RegionMeta`` and ``RegionVisual`` classes have been moved to the
  ``regions.core.metadata`` module. [#371]

- Deprecated the ``read_fits_region`` and ``write_fits_region``
  functions. Instead, use the ``read_fits`` and ``write_fits``
  functions. Note that the ``write_fits`` function is called as
  ``write_fits(regions, filename)`` for consistency with the other
  functions that write files. [#376]

- The following helper functions were removed from the public API:
  ``to_shape_list``, ``to_crtf_meta``, ``to_ds9_meta``,
  ``CRTFRegionParser``, ``DS9RegionParser``, ``CoordinateParser``,
  and ``FITSRegionRowParser``. [#375]

- Deprecated the following I/O classes and functions:
  ``crtf_objects_to_string``, ``ds9_objects_to_string``,
  ``fits_region_object_to_table``, ``read_crtf``, ``read_ds9``,
  ``read_fits``, ``write_crtf``, ``write_ds9``, ``write_fits``,
  ``CRTFParser``, ``DS9Parser``, ``FITSRegionParser``, ``ShapeList``,
  and ``Shape``. The ``Regions`` and ``Region`` objects now support this
  functionality via a unified I/O interface. [#378]

- Existing ``ds9`` and ``crtf`` region files will not be overwritten
  by default with the ``write`` functions. Set ``overwrite=True`` to
  overwrite existing files. [#378]


0.4 (2019-06-17)
----------------

New Features
^^^^^^^^^^^^

- Add region copy methods [#269]
- Add pixel region rotate method [#265]
- Added ``union`` and ``intersection`` methods to the ``BoundingBox``
  class. [#277]
- Add support for BOX in FITS regions [#255]
- Add PixCoord.xy [#247]

Bug Fixes
^^^^^^^^^

- Fixed a corner-case issue where ``RegionMask.multiply()`` would not set
  non-finite data values outside of the mask but within the bounding box
  to zero. [#278]
- Fix 'text' renamed to 'label' [#234]

Other Changes and Additions
^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Remove astropy-healpix dependency [#258]
- Use standalone six to avoid deprecation warnings [#235]
- Change CRTF writer to match CASA implementation [#226]
- Simplify annulus regions [#279]


0.3 (2018-09-09)
----------------

New Features
^^^^^^^^^^^^

- Changed ``as_patch`` to ``as_artist`` to accommodate nonpatch artists [#218]

- Implemented ``to_pixel`` for ``regions.CompoundSkyRegions``,
  ``to_mask`` for ``regions.CompoundPixelRegion`` and ``to_pixel`` for
  ``regions.CircleSkyRegion``. [#137]

- Handling dimension and broadcast of ``x`` and ``y`` in
  ``regions.PixCoord``. [#172]

- Deserialization of ``CRTF`` file format is possible. [#173]

- Added ``regions.TextPixelRegion`` and ``regions.TextSkyRegion``. [#177]

- Added ``Shape`` layer in the serialization of ``DS9`` format. Also,
  implemented ``RegionMeta`` and ``RegionVisual`` to validate
  the meta parameters. [#179]

- Serialization of ``regions.Region`` object to ``CRTF`` format
  is possible. [#186]

- Fix mask bug for regions with negative indices. [#190]

- Improved the ``plot`` methods for several regions. Added ``as_patch`` for
  annulus regions. Now, uses the parameters in the ``visual`` attributes of
  regions in the matplotlib plotting. Also, added ``mpl_properties_default``
  method in ``regions.PixelRegion`` to set the visual parameters to that of
  ``DS9`` by default. [#194]

- Now, ``to_mask`` in ``regions.CompoundPixelRegion`` handles negative
  bounding box. [#195]

- Added ``regions.RectangleAnnulusPixelRegion``,
  ``regions.RectangleAnnulusSkyRegion``, ``regions.EllipseAnnulusPixelRegion``
  and ``regions.RectangleAnnulusSkyRegion``. Also, implemented custom descriptor
  classes for attribute validation. [#196]

- Implemented FITS Region Binary Table reader and writer. [#198]

- Renamed ``Mask`` class to ``RegionMask`` and added ``origin`` arg to
  ``as_patch`` and ``plot`` methods in ``regions.Region`` class. [#203]

- Support for explicit formatting directives in ``DS9``. [#204]


0.2 (2017-02-16)
----------------

The changelog was not populated.

`Regions v0.2 merged pull requests <https://github.com/astropy/regions/pulls?q=is%3Apr+milestone%3A0.2+>`__.


0.1 (2016-07-26)
----------------

The changelog was not populated.

`Regions v0.1 merged pull requests <https://github.com/astropy/regions/pulls?q=is%3Apr+milestone%3A0.1+>`__.
