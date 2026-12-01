Installation
=============

This code requires the following packages:

  - matplotlib
  - **numpy v1.6 or greater**
  - scipy v0.13 or greater
  - astropy v0.2 or greater
  - lockfile
  - synphot
  - fortranformat
  - **cython**
  - **requests**

Install the bolded Python dependencies and setuptools before building. The
source build also needs Git, curl, make, a Fortran compiler, and the NetCDF C
and Fortran development libraries. On macOS with Homebrew, install GNU Fortran
and NetCDF with ``brew install gcc netcdf-fortran``. On Ubuntu or Debian, use
``sudo apt install git curl gfortran make libnetcdf-dev libnetcdff-dev``.

In the TelFit source directory, run:

.. code:: bash

    python setup.py build && python -m pip install --no-build-isolation .

Setup downloads LBLRTM 12.17, LNFL 3.2, and AER 3.9 and builds a profile
under ``~/.TelFit/profiles/``. The initial download and build can take a while.
On a first install, setup selects the profile with ``~/.TelFit/current``.
TelFit uses that profile by default.

Build a custom profile
----------------------

To build with other releases, create a separate profile under
``~/.TelFit/profiles/``. Download the LBLRTM and LNFL sources, including their
submodules, into the profile's ``lblrtm`` and ``lnfl`` directories. Keep the
extracted AER database in the same profile. Set ``TELLURICMODELING`` to that
profile and ``TELFIT_LINE_FILE`` to the extracted ASCII line file when running
the build commands above.

LBLRTM 12.14 and later require NetCDF C and Fortran libraries. Setup uses
``nc-config`` and ``nf-config`` to find them and puts the water-continuum
NetCDF file in each run directory.

When changing the line database or LNFL, build a new profile so the build
generates a matching ``TAPE3``. After checking a custom profile, point
``~/.TelFit/current`` to it between runs. An explicit ``TELLURICMODELING``
setting takes precedence at runtime. Record the source revisions, database
checksum, and compiler version with the profile.
