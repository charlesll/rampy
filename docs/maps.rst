Maps
====

Rampy offers tools to analyse maps from Raman spectrometers using the ``rampy.maps`` module.

Horiba line and 2D maps and Renishaw 2D maps can be loaded from tab-separated text files. Renishaw files contain X, Y, Raman shift and intensity columns, with an optional header identifying X and Y. Horiba files have a header containing the spectral axis, followed by one row per position.

The readers return positions in file order, the shared spectral axis in file order, and intensities with shape ``(spectral points, positions)``. All spectra in a Renishaw file must have exactly the same numeric axis. Malformed files, non-finite data and non-monotonic or inconsistent axes raise ``ValueError``. A single position is supported.

The ``maps`` class reverses a descending axis and its intensities so that ``w`` is increasing. Processing methods accept signals with the same shape as ``I`` and store results in the documented attributes. Regions are arrays of ``[lower, upper]`` pairs; bounds are exclusive. Area calculations require at least two points per region. Invalid regions, incompatible shapes and zero denominators in normalization, centroids or ratios raise ``ValueError``.

The experimental ``peak`` function fits Gaussian or Lorentzian peaks with a linear background. It returns fitted parameters in input position order and a grid indexed by ascending Y and X coordinates. Its corrected output shapes, ``(positions, 5)`` and ``(n_y, n_x, 5)``, replace the former uninitialized placeholder row and plane. Peak fitting requires a complete rectangular grid; a failed fit raises an exception identifying the spectrum.

Below you will find the documentation of the ``rampy.maps`` module, and have a look at the example notebooks too for further examples of use: :ref:`RST Notebooks`

.. autoclass:: rampy.maps
   :members:
   :undoc-members:
   :show-inheritance:

The following functions are also available and used in the ``rampy.maps`` class to load spectra from different spectrometers.

.. autofunction:: rampy.read_renishaw

.. autofunction:: rampy.read_horiba

.. autofunction:: rampy.peak
