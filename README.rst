.. image:: https://github.com/lightkurve/lkio/actions/workflows/python-app.yml/badge.svg
    :target: https://github.com/lightkurve/lkio/actions/workflows/python-app.yml
    :alt: Test status

.. image:: https://badge.fury.io/py/lkio.svg
    :target: https://badge.fury.io/py/lkio
    :alt: PyPI version

.. image:: https://img.shields.io/badge/documentation-live-blue.svg
    :target: https://lightkurve.github.io/lkio/
    :alt: Documentation

########
lkio
########

.. <!-- intro content start -->

**Helpful package to get TESS/Kepler/K2 data into the lkdata format**

``lkio`` is an open source Python package that offers a user-friendly approach to reading in data from the TESS/Kepler/K2 missions.  
This package takes data from mission-created and High Level Science Products (HLSPs) and reads in into the lkdata format used in the lightkurve v3 ecosystem. 
``lkio`` provides a generic reader, as well as specific reader for supported data products.
.. <!-- intro content end -->

.. <!-- quickstart content start -->

Quickstart
==========

The easiest way to install ``lkio`` and all of its dependencies is to use the ``pip`` command,
which is a standard part of all Python distributions. (upon release)

To install ``lkio``, run the following command in a terminal window:

.. code-block:: console

  $ python -m pip install lkio --upgrade

The ``--upgrade`` flag is optional, but recommended if you already
have ``lkio`` installed and want to upgrade to the latest version.

Depending on the specific Python environment, you may need to replace ``python``
with the correct Python interpreter, e.g., ``python3``.


Search package for accessing TESS/Kepler/K2 mission data
---------------------------------------------------------------------

This package is a stand-alone implementation of the lightkurve file reading functionalty. 
The input is either a file path or a fits.HDUList object.
The output is a list of lk.DataSet objects, with a length of [number of file extensions]. 
``lkio`` will attempt to parse the input to determine the provenance, and if found will use the reader specific to that pipeline (e.g. spoc.py or qlp.py for the SPOC pipeline or TESS Quicklook Pipeline respectively).

Usage
-----

.. code-block:: python

  import lkio
  ### Read in data from a fits file 
  lk_data = lkio.read("path/to/tessfile.fits")

.. <!-- quickstart content end -->

.. <!-- Contributing content start -->

Contributing
============

``lkio``  is an open-source, community driven package. 
We welcome users to contribute and develop new readers for lkio.  

For further information, please see the `Lightkurve Community guidelines <https://docs.lightkurve.org/development/contributing.html>`_.

.. <!-- Contributing content end -->

.. <!-- Citing content start -->

Citing
======

If you find ``lkio`` useful in your research, please cite it and give us a GitHub star!

If you use Lightkurve for work or research presented in a publication, we request the following acknowledgment or citation:

`This research made use of Lightkurve, a Python package for Kepler and TESS data analysis (Lightkurve Collaboration, 2018).`

See full citation instuctions, including dependencies, in the `Lightkurve documentation <https://docs.lightkurve.org/about/citing.html>`_. 

.. <!-- Citing content end -->

.. <!-- Contact content start -->

Contact
=======
``lkio`` is an open source community project created by the `TESS Science Support Center`_. 
The best way to contact us is to `open an issue`_ or to e-mail tesshelp@bigbang.gsfc.nasa.gov.
  
  .. _`TESS Science Support Center`: https://heasarc.gsfc.nasa.gov/docs/tess/
  
  .. _`open an issue`: https://github.com/lightkurve/lkio/issues/new

Please include a self-contained example that fully demonstrates your problem or question.

.. <!-- Contact content end -->

.. <!-- Changelog content start -->