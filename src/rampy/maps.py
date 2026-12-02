# -*- coding: utf-8 -*-
#############################################################################
#Copyright (c) 2018-2025 Charles Le Losq
#
# Licence GNU-GPL
#
#
#############################################################################

import re as _re

import numpy as np
import pandas as pd
from scipy.integrate import simpson as _simpson, trapezoid as _trapezoid
from scipy.optimize import curve_fit

import rampy as rp
from rampy import peak_shapes


def _validate_axis(axis):
    if axis.ndim != 1 or axis.size == 0 or not np.all(np.isfinite(axis)):
        raise ValueError("The spectral axis must contain finite numeric values.")
    differences = np.diff(axis)
    if differences.size and not (np.all(differences > 0) or np.all(differences < 0)):
        raise ValueError("The spectral axis must be strictly monotonic.")


def _numeric_array(values, description):
    try:
        result = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{description} must contain numeric values.") from exc
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{description} must contain finite values.")
    return result


def _read_table(file):
    try:
        return pd.read_csv(file, sep="\t", header=None, dtype=str, keep_default_na=False)
    except (pd.errors.EmptyDataError, pd.errors.ParserError) as exc:
        raise ValueError(f"Invalid or empty map file: {exc}") from exc


class maps():
    """Class for handling and analyzing Raman spectral maps.

    This class provides methods for reading, processing, and analyzing
    1D or 2D Raman spectral maps from Horiba or Renishaw spectrometers.

    Args:
        file (str): Path to the map file.
        spectrometer_type (str, optional): Type of spectrometer. 
            Must be either 'horiba' or 'renishaw'. Defaults to 'horiba'.
        map_type (str, optional): Type of map. Must be either '2D' or '1D'. Defaults to '2D'.
        despiking (bool, optional): Whether to perform despiking on the spectra. Defaults to False.
        neigh (int, optional): Number of neighboring points for despiking. Defaults to 4.
        threshold (float, optional): Threshold for spike detection. Defaults to 3.

    Raises:
        ValueError: If the map type or spectrometer is unsupported, or the
            input map is malformed or has inconsistent spectral axes.

    Notes:
        The spectral axis ``w`` is increasing and ``I`` has shape
        ``(number of spectral points, number of positions)``. Region bounds
        are exclusive. Processing methods raise ``ValueError`` for invalid
        regions, incompatible inputs, or undefined zero denominators.
    """

    def __init__(self, file, 
                 spectrometer_type = "horiba", 
                 map_type = "2D", 
                 despiking=False, 
                 neigh=4, 
                 threshold = 3):
        self.spectrometer_type = spectrometer_type
        self.filename = file

        if map_type == "2D":
            if spectrometer_type == "horiba":
                self.X, self.Y, self.w, self.I = read_horiba(file, map_type = "2D")
            elif spectrometer_type == "renishaw":
                self.X, self.Y, self.w, self.I = read_renishaw(file)
            else:
                raise ValueError("Unsupported spectrometer for a 2D map; use 'renishaw' or 'horiba'.")
        elif map_type == "1D":
            if spectrometer_type == "horiba":
                self.X, self.w, self.I = read_horiba(file, map_type = "1D")
            else:
                raise ValueError("Unsupported spectrometer for a 1D map; use 'horiba'.")
        else:
            raise ValueError("map_type should be set to either '1D' or '2D'")

        # here we check that the frequency axis w is increasing only:
        if self.w[0]>self.w[-1]:
            self.w = np.flip(self.w)
            self.I = np.flip(self.I,axis=0)

        # here we remove spikes if the user wants it
        if despiking:
            intensities = np.asarray(self.I, dtype=float).copy()
            for i in range(self.I.shape[1]):
                intensities[:, i] = rp.despiking(self.w, intensities[:, i],
                                                 neigh=neigh, threshold=threshold)
            self.I = _numeric_array(intensities, "Despiked spectra")

    def _validate_signal(self, y):
        y = _numeric_array(y, "Signal")
        if y.shape != self.I.shape:
            raise ValueError(f"Signal shape must be {self.I.shape}, got {y.shape}.")
        return y

    def _validate_regions(self, regions, count=None, min_points=1):
        regions = _numeric_array(regions, "Regions")
        if regions.ndim != 2 or regions.shape[1] != 2 or not regions.shape[0]:
            raise ValueError("Regions must be a nonempty array of [lower, upper] pairs.")
        if count is not None and len(regions) != count:
            raise ValueError(f"Expected {count} regions.")
        for lower, upper in regions:
            if lower >= upper or np.count_nonzero((self.w > lower) & (self.w < upper)) < min_points:
                raise ValueError(f"Region [{lower}, {upper}] must contain at least {min_points} spectral points.")
        return regions

    def background(self, bir, method = "poly", **kwargs):
        """Corrects background from the signal using rampy.baseline.

        Applies baseline correction to each spectrum in the map using the specified method.

        Args:
            bir (ndarray): Regions of interest for baseline fitting.
            method (str, optional): Baseline correction method passed to
                `rampy.baseline`. Defaults to 'poly'.
            **kwargs: Additional method-specific parameters passed to
                `rampy.baseline`, such as `polynomial_order` for 'poly'.

        Returns:
            None. Sets `self.I_background` and `self.I_corrected` with the background and background-corrected spectra.
        """
        bir = self._validate_regions(bir)
        corrected = np.empty(self.I.shape, dtype=float)
        background = np.empty(self.I.shape, dtype=float)
        for i in range(len(self.X)):
            y_, bkg_ = rp.baseline(self.w, self.I[:, i], roi=bir, method=method, **kwargs)
            corrected[:, i] = y_.ravel()
            background[:, i] = bkg_.ravel()
        _numeric_array(corrected, "Corrected spectra")
        _numeric_array(background, "Background spectra")
        self.I_corrected = corrected
        self.I_background = background

    def normalise(self, y, method="intensity"):
        """Normalises the spectra using rampy.normalise.

        Args:
            y (ndarray): Intensities to normalise (e.g., `self.I_corrected`).
            method (str, optional): Normalisation method. One of 'area', 'intensity', or 'minmax'. Defaults to 'intensity'.

        Returns:
            None. Sets `self.I_normalised` with the normalised spectra.
        """
        y = self._validate_signal(y)
        if method == "intensity":
            denominators = np.max(y, axis=0)
        elif method == "minmax":
            denominators = np.max(y, axis=0) - np.min(y, axis=0)
        elif method == "area":
            denominators = _simpson(y, x=self.w, axis=0)
        else:
            raise NotImplementedError("Wrong method name, choose between area, intensity and minmax.")
        if not np.all(np.isfinite(denominators)):
            raise ValueError("Cannot normalise a spectrum with a non-finite denominator.")
        if np.any(denominators == 0):
            raise ValueError("Cannot normalise a spectrum with a zero denominator.")
        normalised = np.empty(self.I.shape, dtype=float)
        for i in range(len(self.X)):
            y_ = rp.normalise(y[:, i], x=self.w, method=method)
            normalised[:, i] = y_.ravel()
        self.I_normalised = _numeric_array(normalised, "Normalised spectra")

    def smooth(self, y, method="whittaker",**kwargs):
        """Smooths spectra using rampy.smooth.

        Args:
            y (ndarray): Intensities to smooth (e.g., `self.I_corrected`).
            method (str, optional): Smoothing method. Supported methods include:
                'savgol', 'GCVSmoothedNSpline', 'MSESmoothedNSpline', 'DOFSmoothedNSpline',
                'whittaker', 'flat', 'hanning', 'hamming', 'bartlett', 'blackman'.
                Defaults to 'whittaker'.
            **kwargs: Additional method-specific parameters, such as:
                window_length (int): Length of the filter window (for Savitzky-Golay).
                polyorder (int): Polynomial order (for Savitzky-Golay).
                Lambda (float): Smoothing parameter for Whittaker filter.
                d (int): Parameter for Whittaker filter.
                ese_y (ndarray): Errors for spline algorithms.

        Returns:
            None. Sets `self.y_smoothed` with the smoothed spectra.
        """
        y = self._validate_signal(y)
        smoothed = np.empty(self.I.shape, dtype=float)
        for i in range(len(self.X)):
            y_ = rp.smooth(self.w, y[:, i], method=method, **kwargs)
            smoothed[:, i] = y_.ravel()
        self.y_smoothed = _numeric_array(smoothed, "Smoothed spectra")

    def centroid(self, y, region_to_investigate):
        """Calculates the centroid in a given region of interest.

        Args:
            y (ndarray): Intensities to analyze (e.g., `self.I_normalised`).
            region_to_investigate (array-like): One or more [min, max] pairs.

        Returns:
            None. Sets `self.centroid_position` with the centroid positions for the map.
        """
        y = self._validate_signal(y)
        region_to_investigate = self._validate_regions(region_to_investigate)
        centroid_position = np.empty(len(self.X), dtype=float)
        for i in range(len(self.X)):
            sp_ = rp.extract_signal(self.w, y[:,i], region_to_investigate)
            if np.sum(sp_[:, 1]) == 0:
                raise ValueError(f"Cannot calculate centroid for spectrum {i}: zero denominator.")
            centroid_position[i] = rp.centroid(sp_[:,0], sp_[:,1])
        self.centroid_position = _numeric_array(centroid_position, "Centroid positions")

    def intensity(self, y, region_to_investigate):
        """Finds the maximum intensity in a specified region.

        The maximum is estimated using `np.max` within the region.

        Args:
            y (ndarray): Intensities to analyze (e.g., `self.I_normalised`).
            region_to_investigate (array-like): One or more [min, max] pairs.

        Returns:
            None. Sets `self.I_max` with the intensity maxima for the map.
        """
        y = self._validate_signal(y)
        region_to_investigate = self._validate_regions(region_to_investigate)
        maxima = np.empty(len(self.X), dtype=float)
        for i in range(len(self.X)):
            sp_ = rp.extract_signal(self.w, y[:,i], region_to_investigate)
            maxima[i] = np.max(sp_[:,1])
        self.I_max = maxima

    def area(self, y, region_to_investigate):
        """Calculates the area under the curve in a specified region.

        The area is computed via trapezoidal integration.

        Args:
            y (ndarray): Intensities to analyze (e.g., `self.I_normalised`).
            region_to_investigate (array-like): One or more [min, max] pairs.

        Returns:
            None. Sets `self.A` with the integrated areas for the map.
        """
        y = self._validate_signal(y)
        region_to_investigate = self._validate_regions(region_to_investigate, min_points=2)
        areas = np.empty(len(self.X), dtype=float)
        for i in range(len(self.X)):
            sp_ = rp.extract_signal(self.w, y[:,i], region_to_investigate)
            areas[i] = _trapezoid(sp_[:,1], sp_[:,0])
        self.A = _numeric_array(areas, "Areas")

    def intensity_ratio(self, y, region_to_investigate):
        """Calculates the intensity ratio between two regions of interest.

        The ratio is computed as the maximum intensity in region 1 divided by the maximum in region 2.

        Args:
            y (ndarray): Intensities to analyze (e.g., `self.I_normalised`).
            region_to_investigate (ndarray): 2x2 array, each row [min, max] for the two regions.

        Returns:
            None. Sets `self.I_ratio` with the intensity ratios for the map.
        """
        y = self._validate_signal(y)
        region_to_investigate = self._validate_regions(region_to_investigate, count=2)
        ratios = np.empty(len(self.X), dtype=float)
        for i in range(len(self.X)):
            sp_1 = rp.extract_signal(self.w, y[:,i], region_to_investigate[0,:].reshape(1,2))
            sp_2 = rp.extract_signal(self.w, y[:,i], region_to_investigate[1,:].reshape(1,2))
            I_max1 = np.max(sp_1[:,1])
            I_max2 = np.max(sp_2[:,1])
            if I_max2 == 0:
                raise ValueError(f"Cannot calculate intensity ratio for spectrum {i}: zero denominator.")
            ratios[i] = I_max1/I_max2
        self.I_ratio = _numeric_array(ratios, "Intensity ratios")


    def area_ratio(self, y, region_to_investigate):
        """Calculates the area ratio between two regions of interest.

        The ratio is computed as the integrated area in region 1 divided by the area in region 2.

        Args:
            y (ndarray): Intensities to analyze (e.g., `self.I_normalised`).
            region_to_investigate (ndarray): 2x2 array, each row [min, max] for the two regions.

        Returns:
            None. Sets `self.A_ratio` with the area ratios for the map.
        """
        y = self._validate_signal(y)
        region_to_investigate = self._validate_regions(region_to_investigate, count=2, min_points=2)
        ratios = np.empty(len(self.X), dtype=float)
        for i in range(len(self.X)):
            sp_1 = rp.extract_signal(self.w, y[:,i], region_to_investigate[0,:].reshape(1,2))
            sp_2 = rp.extract_signal(self.w, y[:,i], region_to_investigate[1,:].reshape(1,2))
            A_max1 = _trapezoid(sp_1[:,1],sp_1[:,0])
            A_max2 = _trapezoid(sp_2[:,1],sp_2[:,0])
            if A_max2 == 0:
                raise ValueError(f"Cannot calculate area ratio for spectrum {i}: zero denominator.")
            ratios[i] = A_max1/A_max2
        self.A_ratio = _numeric_array(ratios, "Area ratios")

def read_renishaw(file):
    """Read a tab-separated Renishaw map, with or without a header.

    An optional header identifies the first two columns as X and Y.

    Parameters
    ==========
    file : str
        filename, including path

    Returns
    -------
    X, Y : arrays of shape (n_spectra,)
        Positions in file order.
    lambdas : array of shape (n_points,)
        Shared Raman shift axis, in file order.
    intensities : array of shape (n_points, n_spectra)
        Spectra in columns.

    Raises
    ------
    ValueError
        If the input is malformed, the axis is not strictly monotonic,
        or the spectra do not have exactly the same axis.
    """
    df = _read_table(file)
    if df.shape[1] != 4:
        raise ValueError("Renishaw maps must have four tab-separated columns.")
    first = df.iloc[0].tolist()
    x_label = first[0].strip().lstrip("#").strip().lower().replace("_", " ")
    y_label = first[1].strip().lstrip("#").strip().lower().replace("_", " ")
    if _re.search(r"\bx\b", x_label) and _re.search(r"\by\b", y_label):
        df = df.iloc[1:]
    if df.empty:
        raise ValueError("Renishaw map contains no spectra.")
    values = _numeric_array(df.to_numpy(), "Renishaw map")
    positions = values[:, :2]
    starts = np.r_[0, np.flatnonzero(np.any(positions[1:] != positions[:-1], axis=1)) + 1]
    lengths = np.diff(np.r_[starts, len(values)])
    if np.any(lengths != lengths[0]):
        raise ValueError("Renishaw spectra must have the same number of points.")
    n_points = int(lengths[0])
    axes = values[:, 2].reshape(-1, n_points)
    axis = axes[0]
    _validate_axis(axis)
    if not np.all(axes == axis):
        raise ValueError("Renishaw spectra must have exactly the same spectral axis.")
    intensities = values[:, 3].reshape(-1, n_points).T
    return positions[starts, 0], positions[starts, 1], axis, intensities

def read_horiba(file, map_type="2D"):
    """Read a tab-separated Horiba line or 2D map.
    
    Parameters
    ==========
    file : str
        filename, including path
    map_type : str
        1D map (line) or 2D map, default: 2D
        
    Returns
    -------
    X : array of shape (n_spectra,)
        X positions in file order.
    Y : array of shape (n_spectra,)
        Y positions, returned only for 2D maps.
    lambdas : array of shape (n_points,)
        Raman shift axis, in file order.
    intensities : array of shape (n_points, n_spectra)
        Spectra in columns.
    """
    if map_type not in ("1D", "2D"):
        raise ValueError("Not implemented, set map_type to '1D' or '2D'")
    n_coordinates = 2 if map_type == "2D" else 1
    df = _read_table(file)
    if len(df) < 2 or df.shape[1] <= n_coordinates:
        raise ValueError("Horiba map must contain an axis and at least one spectrum.")
    lambdas = _numeric_array(df.iloc[0, n_coordinates:].to_numpy(), "Horiba spectral axis")
    _validate_axis(lambdas)
    values = _numeric_array(df.iloc[1:].to_numpy(), "Horiba map")
    if map_type == "2D":
        return values[:, 0], values[:, 1], lambdas, values[:, 2:].T
    return values[:, 0], lambdas, values[:, 1:].T

def peak(X, Y, lambdas, intensities, function, Xrange, amp, Xmean, sigma, y0, A):
    """Fit Gaussian or Lorentzian peaks with a linear background.

    ``Xrange`` contains the start and exclusive stop indices into ``lambdas``.
    ``sigma`` is the peak half-width at half-maximum, and ``y0`` and ``A``
    are the background intercept and slope. The fitted parameter order is
    amplitude, position, half-width, intercept, slope.

    Returns the parameters for each input spectrum, shape (n_spectra, 5),
    and a grid with shape (n_y, n_x, 5), indexed by ascending Y and X.
    Spatial positions must form a complete rectangular grid.
    """
    if function == "gauss":
        shape = peak_shapes.gaussian
    elif function == "lorenz":
        shape = peak_shapes.lorentzian
    else:
        raise ValueError("function must be 'gauss' or 'lorenz'.")
    X = _numeric_array(X, "X positions")
    Y = _numeric_array(Y, "Y positions")
    lambdas = _numeric_array(lambdas, "Spectral axis")
    intensities = _numeric_array(intensities, "Intensities")
    _validate_axis(lambdas)
    if X.ndim != 1 or Y.ndim != 1 or X.size == 0 or X.shape != Y.shape:
        raise ValueError("X and Y must be nonempty position arrays of the same shape.")
    if intensities.shape != (lambdas.size, X.size):
        raise ValueError("Intensities must have shape (number of spectral points, number of positions).")
    indices = np.asarray(Xrange)
    if (indices.shape != (2,) or not np.issubdtype(indices.dtype, np.integer)
            or not 0 <= indices[0] < indices[1] <= lambdas.size
            or indices[1] - indices[0] < 5):
        raise ValueError("Xrange must select at least five spectral points using valid indices.")
    initial = _numeric_array([amp, Xmean, sigma, y0, A], "Initial peak parameters")
    if initial[2] <= 0:
        raise ValueError("The initial peak half-width must be positive.")
    x_positions = np.unique(X)
    y_positions = np.unique(Y)
    if x_positions.size * y_positions.size != X.size or np.unique(np.column_stack((X, Y)), axis=0).shape[0] != X.size:
        raise ValueError("Peak fitting requires a complete rectangular grid without repeated positions.")

    def model(x, amplitude, position, width, intercept, slope):
        return shape(x, amplitude, position, width) + intercept + slope * x

    results = np.empty((X.size, 5), dtype=float)
    grid = np.empty((y_positions.size, x_positions.size, 5), dtype=float)
    selection = slice(indices[0], indices[1])
    for i in range(X.size):
        try:
            parameters, _ = curve_fit(model, lambdas[selection], intensities[selection, i],
                                      p0=initial, bounds=([-np.inf, -np.inf, 0, -np.inf, -np.inf],
                                                          [np.inf] * 5))
        except RuntimeError as exc:
            raise RuntimeError(f"Peak fit failed for spectrum {i} at ({X[i]}, {Y[i]}).") from exc
        if not np.all(np.isfinite(parameters)):
            raise ValueError(f"Peak fit returned non-finite parameters for spectrum {i}.")
        results[i] = parameters
        grid[np.searchsorted(y_positions, Y[i]), np.searchsorted(x_positions, X[i])] = parameters
    return results, grid
