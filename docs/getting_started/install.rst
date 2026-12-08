************
Installation
************

Requirements
============

Regions has the following strict requirements:

* `Python <https://www.python.org/>`_ 3.12 or later

* `NumPy <https://numpy.org/>`_ 2.0 or later

* `Astropy`_ 7.0 or later

Region also optionally depends on other packages for some features:

* `Matplotlib <https://matplotlib.org/>`_ 3.10 or later

* `asdf <https://asdf.readthedocs.io/>`_ 4.4 or later: Required to
  serialize `~regions.PixCoord` objects to the `Advanced Scientific Data
  Format (ASDF) <https://www.asdf-format.org/projects/asdf/en/latest/>`_
  format.


Installing the latest released version
======================================

Using pip
---------

To install Regions with `pip`_, run::

    python -m pip install regions

If you want to install Regions along with all of its optional
dependencies, you can instead do::

    python -m pip install "regions[all]"

In most cases, this will install a precompiled version (called a
wheel) of Regions, but if you are using a very recent version of Python
or if you are installing Regions on a platform that is not common,
Regions will be installed from a source file. In this case you will
need a C compiler (e.g., ``gcc`` or ``clang``) to be installed for the
installation to succeed (see :ref:`building_source` prerequisites).

Using conda
-----------

Regions can also be installed using the ``conda`` package manager.
There are several methods for installing ``conda`` and many different
ways to set up your Python environment, but that is beyond the
scope of this documentation. We recommend installing `miniforge
<https://github.com/conda-forge/miniforge>`__.

Once you have installed ``conda``, you can install Regions using the
``conda-forge`` channel::

    conda install -c conda-forge regions


.. _building_source:

Building from Source
====================

Prerequisites
-------------

You will need a compiler suite and the development headers for Python
and Numpy in order to build Regions from the source distribution. You
do not need to install any other specific build dependencies (such as
Cython) since these will be automatically installed into a temporary
build environment by `pip`_.

On Linux, using the package manager for your distribution will usually be
the easiest route.

On MacOS X you will need the `XCode`_ command-line tools, which can be
installed using::

    xcode-select --install

Note that you do not need to install the full `XCode`_ distribution.


Installing the development version
----------------------------------

Regions is being developed on `GitHub`_. The latest development version
of the Regions source code can be retrieved using git::

    git clone https://github.com/astropy/regions.git

Then to build and install Regions (with all of its optional
dependencies), run::

    cd regions
    python -m pip install ".[all]"

Alternatively, `pip`_ can be used to retrieve, build, and install the
latest development version from `GitHub`_::

    python -m pip install "git+https://github.com/astropy/regions.git#egg=regions[all]"


Testing an installed Regions
============================

To test your installed version of Regions, you can run the test suite
using the `pytest`_ command. Running the test suite requires installing
the test dependencies::

    python -m pip install "regions[test]"

To run the test suite, use the following command::

    pytest --pyargs regions

Any test failures can be reported to the `Regions issue tracker
<https://github.com/astropy/regions/issues>`_.


.. _pip: https://pip.pypa.io/en/latest/
.. _GitHub: https://github.com/astropy/regions
.. _Xcode: https://developer.apple.com/xcode/
.. _pytest: https://docs.pytest.org/en/latest/
