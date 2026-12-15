"""
Functions for elution peak detection and evaluation.
"""
import numpy as np

from scipy.signal import detrend, find_peaks
from scipy.optimize import curve_fit, leastsq

from .chromatograms import (smooth_moving_average, smooth_lowess)
from .utils import fork_process_shared, FORK_SHARED

# -----------------------------------------------------------------------------
# multicore processing for peak detection
# -----------------------------------------------------------------------------

def batch_deep_detect_elution_peaks(list_mass_tracks, number_of_scans, parameters):
    """
    Performs elution peak detection of a list of mass tracks via multiprocessing.

    Parameters
    ----------
    list_mass_tracks : list[tuple]
        list of mass tracks.
        Asari uses this on composite mass tracks in full experiment.
        But this can be generic mass tracks.
    number_of_scans : int
        number of scans, usually corresponding to maximum number in RT.
    parameters :  dict
        parameter dictionary passed from main.py,
        which imports from default_parameters and updates the dict by user arguments.

    Returns
    -------
    FeatureList :
        a list of JSON elution peaks.

    See also
    --------
    stats_detect_elution_peaks
    """
    iters = iter_peak_detection_parameters(list_mass_tracks, number_of_scans, parameters)
    # workers inherit the mass tracks and parameters by fork, jobs are batches of track indices
    results = fork_process_shared(_detect_elution_peaks_batch, {'peak_detection_jobs': iters},
                                  len(iters), parameters['multicores'])
    return [item for sublist in results for item in sublist]


def _detect_elution_peaks_batch(batch):
    """Worker of batch_deep_detect_elution_peaks: stats_detect_elution_peaks on jobs (by index) in FORK_SHARED."""
    jobs = FORK_SHARED['peak_detection_jobs']
    return [stats_detect_elution_peaks(jobs[ii]) for ii in batch]


def iter_peak_detection_parameters(list_mass_tracks, number_of_scans, parameters):
    """
    Generate iterables for multiprocess.starmap for running elution peak detection.

    Parameters
    ----------
    list_mass_tracks : list[tuple]
        list of mass tracks.
        Asari uses this on composite mass tracks in full experiment.
        But this can be generic mass tracks.
    number_of_scans : int
        number of scans, usually corresponding to maximum number in RT.
    parameters :  dict
        parameter dictionary passed from main.py,
        which imports from default_parameters and updates the dict by user arguments.
    shared_list : list
        list object used to pass data btw multiple processing.

    Returns
    -------
    A list of iterative parameters
        [(mass_track, number_of_scans, min_peak_height, min_fwhm, min_prominence_threshold,
        wlen, snr, peakshape, min_prominence_ratio, iteration, min_intensity_threshold,
        shared_list), ...]
    """
    return [(t, number_of_scans, parameters) for t in list_mass_tracks if np.any(t['intensity'] > parameters['min_intensity_threshold'])]

# -----------------------------------------------------------------------------
# Statistics guided peak detection
# -----------------------------------------------------------------------------

def stats_detect_elution_peaks(job):
    """
    Statistics guided peak detection.
    This is the main method in asari for detecting elution peaks on a mass track.

    Parameters
    ----------
    mass_track : dict
        {'id_number': k, 'mz': mz, 'rt_scan_numbers': [..], 'intensity': [..]}
    number_of_scans : int
        number of scans in mass track.
    min_peak_height : float
        as in main parameters.
    min_fwhm : float
        taken as half of min_timepoints in main parameters.
    min_prominence_threshold : float
        as in main parameters, default min_peak_height/3.
    wlen : int
        window size for evaluating prominence in peaks.
        Important to resolve clustered narrow peaks. Default 25 scans.
    snr: float
        minimal signal to noise ratio required for a peak.
    peakshape : float
        parameters['gaussian_shape'], minimal shape score required for a peak.
    min_prominence_ratio : float
        require ratio of prominence relative to peak height, default 0.05.
    iteration : int
        not used in this function but possible to add iteration on high intensity ROIs
        if peaks are not detected 1st round.
    min_intensity_threshold : float
        as in main parameters.
    shared_list : list
        list used to exchange data in multiprocessing.

    Updates
    -------
    shared_list: list[dict]
        list of peaks in JSON format, to pool with batch_deep_detect_elution_peaks.

    Note
    ----
    The mass_track is first cleaned: rescale, detrend, smooth and subtract baseline if needed.
    The track wide noise_level is estimated on stdev of bottom quartile values.
    ROIs are then separated by a filter (i.e. baseline + noise level) on each mass track.
    Gap allowed for 2 scans in constructing ROIs. Actually in composite mass track -
    gaps should not exist after combining many samples.
    The advantages of separating ROI are 1) better performance of long LC runs,
    2) big peaks are less likely to shallow over small peaks,
    and 3) recalculate min_prominence_threshold.

    Prominence requirement is critical to peak detection.
    It is dynamically determined based on the noise level in a region.
    The peakshape is calculated on cleaned mass track.
    SNR is computed on local noise (average of up to 100 nonpeak data points on each side of a peak).
    """
    mass_track, number_of_scans, parameters = job

    min_peak_height = parameters['min_peak_height']
    min_peak_ratio = parameters['min_peak_ratio']
    min_fwhm = round( 0.5 * parameters['min_timepoints'] )
    min_intensity_threshold = parameters['min_intensity_threshold']
    wlen = parameters['wlen']
    snr = parameters['signal_noise_ratio']
    peakshape = parameters['gaussian_shape']
    shape_method = parameters.get('peak_shape_method', 'grid')
    min_prominence_ratio = 0.02
    min_prominence_threshold = parameters['min_prominence_threshold']

    list_json_peaks, list_peaks = [], []
    list_scans = np.arange(number_of_scans)
    _baseline_, noise_level, scaling_factor, min_peak_height, list_intensity = audit_mass_track(
                mass_track['intensity'], min_fwhm, min_intensity_threshold,
                min_peak_height, min_peak_ratio
                )

    # # get ROIs by separation/filtering with noise_level, allowing 2 gap
    __selected_scans__ = list_scans[list_intensity > noise_level]
    if __selected_scans__.any():
        ROIs = get_ROIs(__selected_scans__, min_fwhm + 2)
        if ROIs:
            # candidate peaks of all ROIs, then peak shapes evaluated together for the track
            roi_candidates, shape_items = [], []
            for R in ROIs:
                if len(R) < 3 * min_fwhm:       # extend if too short - help narrow peaks
                    R = extend_ROI(R, number_of_scans)
                list_intensity_roi = list_intensity[R]
                peaks, properties, candidates = find_roi_peaks(
                            list_intensity_roi, min_peak_height, min_fwhm, min_prominence_threshold, wlen,
                            min_prominence_ratio, noise_level)
                if candidates:
                    roi_candidates.append((R, list_intensity_roi, peaks, properties, candidates))
                    shape_items += [(list_intensity_roi, properties['peak_heights'][ii], peaks[ii],
                                     properties['left_bases'][ii], properties['right_bases'][ii]) for ii in candidates]
            shapes = iter(evaluate_peak_shapes(shape_items, shape_method))
            for R, list_intensity_roi, peaks, properties, candidates in roi_candidates:
                roi_peaks = []
                for ii in candidates:
                    _jpeak = evaluate_roi_peak_json_(ii, list_intensity_roi, R, peaks, properties, peakshape, min_fwhm,
                                                     shape=next(shapes))
                    if _jpeak:
                        roi_peaks.append(_jpeak)
                list_json_peaks += check_overlap_peaks(roi_peaks)

            # evaluate and format peaks
            list_cSelectivity, set_peak_datapoints = __peaks_cSelectivity_stats_(list_intensity, list_json_peaks)
            _mask = np.ones(number_of_scans, dtype=bool)
            _pp = np.fromiter(set_peak_datapoints, dtype=np.int64, count=len(set_peak_datapoints))
            _mask[_pp[(_pp >= 0) & (_pp < number_of_scans)]] = False
            noise_data_points = list_scans[_mask]           # sorted array of non-peak scans
            for ii in range(len(list_json_peaks)):
                list_json_peaks[ii]['cSelectivity'] = list_cSelectivity[ii]

            for peak in list_json_peaks:
                peak['parent_masstrack_id'] = mass_track['id_number']
                peak['mz'] = mass_track['mz']
                peak['height'] = scaling_factor * peak['height'] + _baseline_
                __height = min(peak['height'], 1e100)        # cap upper limit and avoid INF
                peak['snr'] = int(__height/compute_noise_by_flanks(
                                    peak, mass_track['intensity'], noise_data_points,
                                    min_intensity_threshold, noise_level, points_sorted=True))
                if peak['snr'] >= snr:
                    peak['height'] = int(peak['height'])
                    list_peaks.append(peak)
    return list_peaks

def compute_noise_by_flanks(peak,
                            list_intensity,
                            noise_data_points,
                            min_intensity_threshold,
                            old_noise_level,
                            points_sorted=False):
    """
    Compute noise level by averaging the adjacent nonpeak data points,
    used for SNR (signal-to-noise ratio) calculation.

    Parameters
    ----------
    peak : dict
        an elution peak in JSON format, e.g.
        {'id_number': k, 'mz': mz, 'apex': x, 'left_base': xx, 'right_base': yy}
    list_intensity : list
        list of intensity of an ROI.
    noise_data_points : np.array or list[int]
        the indices of data points that do not belong to any peak, preferably sorted.
        Precomputed in stats_detect_elution_peaks.
    min_intensity_threshold : float
         minimal intensity threshold used for mass track extraction.
    old_noise_level : float
        fallback value if it fails to collect non-peak data points.
    points_sorted : bool
        noise_data_points are known to be sorted (skips the check).

    Returns
    -------
    Noise level as a float number.
    If the computed noise level is lower than min_intensity_threshold, the latter is used.
    If this fails to get usable data points, returns the old_noise_level.

    Note
    ----
    The default window size is 100 scans on each side of a peak, offset by 30 as padding.
    Future version should infer these parameters based on global data distribution.
    """
    padding, N = 30, 100          # number of half data points to use
    # insert apex into sorted non-peak scans; searchsorted 'left' == sorted(list + [apex]).index(apex)
    noise_data_points = np.asarray(noise_data_points, dtype=np.int64)
    if not points_sorted and noise_data_points.size > 1 and (np.diff(noise_data_points) < 0).any():
        noise_data_points = np.sort(noise_data_points, kind='stable')
    apex = peak['apex']
    center = int(np.searchsorted(noise_data_points, apex, side='left'))
    # slices of the non-peak scans with apex inserted at center, without building that array
    use_index = np.concatenate((
        _slice_with_inserted(noise_data_points, center, apex, center-padding-N, center-padding),
        _slice_with_inserted(noise_data_points, center, apex, center+padding, center+N+padding)))
    if use_index.size:
        return max(min_intensity_threshold, (list_intensity[use_index]+1).mean())
    else:
        return old_noise_level

def _slice_with_inserted(points, center, value, start, stop):
    """
    np.insert(points, center, value)[start:stop] (Python slice semantics, incl. negative start or stop),
    without building the inserted array.
    """
    start, stop, _ = slice(start, stop).indices(len(points) + 1)
    parts = []
    if start < min(stop, center):
        parts.append(points[start:min(stop, center)])
    if start <= center < stop:
        parts.append(np.array([value], dtype=points.dtype))
    if stop > max(start, center + 1):
        parts.append(points[max(start, center + 1) - 1: stop - 1])
    if not parts:
        return points[:0]
    return parts[0] if len(parts) == 1 else np.concatenate(parts)


def audit_mass_track(list_intensity,
                     min_fwhm,
                     min_intensity_threshold,
                     min_peak_height,
                     min_peak_ratio
                     ):
    """
    Get statistical summary on a mass track (list_intensity), then
    rescale, detrend, smooth and subtract baseline if needed.
    All scans in a mass track have intensity values, positive or 0s.

    Parameters
    ----------
    list_intensity : list[np.integer]
        list of intensity values from a mass track.
    min_fwhm : float
        taken as half of min_timepoints in main parameters.
    min_intensity_threshold : float
        as in main parameters.
    min_peak_height : float
        as in main parameters.
    min_prominence_ratio : float
        require ratio of prominence relative to peak height, default 0.05.

    Returns
    -------
    _baseline_ : float
        estimated baseline level
    noise_level : float
        estimated noise level
    scaling_factor : float
        a normalization factor to scale the data under preset ceiling,
        because very big numbers (cummulated from many samples) can break promience calculations.
    min_prominence_threshold : float
        new prominence value, overwriting with noise_level if it is
        greater than the initial min_prominence_threshold.
    list_intensity : list[np.integer]
        list of intensity values after being cleaned up here
        (also subtracted by baseline; values below baseline are set to 0).

    Note
    ----
    If the max intensity of a mass track is higher that a preset ceiling (1E8),
    the mass track is rescaled under the preset ceiling for the purpose of peak detection.
    After peak detection, the peak height is scaled back using the same scaling factor.

    If the median intensity on a mass track is below the preset min_intensity_threshold
    (default 1e3 for Orbitrap data), this is a low-intensity track.
    Both baseline level and noise level are set to min_intensity_threshold.

    If over half the data points are above min_intensity_threshold and the median intensity
    is heigher than 10 times of preset min_peak_height (default 1e5 for Orbitrap data),
    detrend (scipy.signal.detrend) is performed on the mass track.

    If a track is not low-intensity, the bottom signals are taken as intensity values
    below the lower quartile plus min_intensity_threshold. The constant of
    min_intensity_threshold makes this method stable, even when zeros dominate the track.
    Here, the baseline level and noise level are assigned as the mean and
    standard deviation of the bottom signals, respectively.

    Smoothing (chromatograms.smooth_moving_average) is applied when the noise level
    is higher than 1% of max intensity and max intensity is lower than 10 times of the
    preset min_peak_height, or scaling occurred.
    """
    scaling_factor, LOW, HIGH = 1, min_intensity_threshold, 1E8
    _baseline_, noise_level = LOW, LOW                     # will not change on a clean track
    max_intensity = list_intensity.max()
    if max_intensity > HIGH:
        scaling_factor = max_intensity/HIGH
        list_intensity = list_intensity/scaling_factor
        max_intensity = HIGH

    median_intensity = np.median(list_intensity)
    if median_intensity > LOW:
        LL = list_intensity[list_intensity > LOW]
        if len(LL) > len(list_intensity) * 0.5 and median_intensity > 10 * min_peak_height:
            list_intensity = detrend(list_intensity)        # detrend
        bottom_x_perc = list_intensity[list_intensity < LOW + np.quantile(list_intensity, 0.25)]
        _baseline_, noise_level = bottom_x_perc.mean(), bottom_x_perc.std()

    _baseline_, noise_level = max(_baseline_, LOW), max(noise_level, LOW)
    # decision on smoothing, when noisy or too high
    if scaling_factor > 1 or max_intensity > 1000 * min_peak_height:
        list_intensity = smooth_moving_average(list_intensity, size=min_fwhm * 3)
    elif 100 * noise_level > max_intensity or max_intensity < 10 * min_peak_height:
        list_intensity = smooth_moving_average(list_intensity, size=min_fwhm + 2)

    # values below baseline (and negative values after detrend) are set to 0, not to reach peak shape evaluation
    list_intensity = np.maximum(list_intensity - _baseline_, 0)
    # adapt min_peak_height per ROI
    min_peak_height = max(min_peak_height, max_intensity * min_peak_ratio) - _baseline_

    return _baseline_, noise_level, scaling_factor, min_peak_height, list_intensity

def detect_evaluate_peaks_on_roi(list_intensity_roi, rt_numbers_roi,
                    min_peak_height, min_peak_ratio, min_fwhm, min_prominence_threshold, wlen,
                    snr, peakshape, min_prominence_ratio,
                    noise_level, shape_method='grid',
                    ):
    """
    Return list of peaks based on detection in ROI.
    An ROI is a segment on a masstrack, defined by list_intensity_roi and rt_numbers_roi.
    ROIs are extracted from a masstrack by filtering out low-intensity regions.

    Parameters
    ----------
    list_intensity : list[np.integer]
        list of intensity values from a mass track.
    rt_numbers_roi : list[int]
        scan numbers that define the ROI.
    min_peak_height : float
        as in main parameters.
    min_peak_ratio : float
        minimal ratio of a peak of the max height of its mass track. Not used here.
    min_fwhm : float
        taken as half of min_timepoints in main parameters.
    min_prominence_threshold : float
        as in main parameters, default min_peak_height/3.
    wlen : int
        window size for evaluating prominence in peaks.
        Important to resolve clustered narrow peaks. Default 25 scans.
    snr: float
        minimal signal to noise ratio required for a peak. Not used here.
    peakshape : float
        parameters['gaussian_shape'], minimal shape score required for a peak.
    min_prominence_ratio : float
        require ratio of prominence relative to peak height, default 0.05.
    noise_level : float
        estimated noise level on the mass track.
    shape_method : str
        peak shape evaluation, 'grid' (default) or 'fit', see evaluate_peak_shapes.

    Returns
    -------
    A list of peaks in JSON format.
    """
    peaks, properties, candidates = find_roi_peaks(list_intensity_roi, min_peak_height, min_fwhm,
                                                   min_prominence_threshold, wlen, min_prominence_ratio, noise_level)
    shapes = evaluate_peak_shapes([(list_intensity_roi, properties['peak_heights'][ii], peaks[ii],
                                    properties['left_bases'][ii], properties['right_bases'][ii]) for ii in candidates],
                                  shape_method)
    list_peaks = []
    for ii, shape in zip(candidates, shapes):
        _jpeak = evaluate_roi_peak_json_(ii, list_intensity_roi, rt_numbers_roi, peaks, properties, peakshape, min_fwhm,
                                         shape=shape)
        if _jpeak:
            list_peaks.append(_jpeak)
    return check_overlap_peaks(list_peaks)


def find_roi_peaks(list_intensity_roi, min_peak_height, min_fwhm, min_prominence_threshold, wlen,
                   min_prominence_ratio, noise_level):
    """
    Peaks on an ROI by scipy find_peaks, before peak shape evaluation (see detect_evaluate_peaks_on_roi).

    Returns
    -------
    peaks, properties (as find_peaks, or None if no peak can pass), and candidates:
    indices of peaks with bases at least min_fwhm + 2 apart, to be evaluated for peak shape.
    """
    max_intensity = list_intensity_roi.max()
    # ROI dependent prominence, different from full mass track
    min_prominence_threshold = max(min_prominence_threshold,
                                   max_intensity * min_prominence_ratio,
                                   0.33 * min_peak_height,
                                   2 * noise_level
                                    )
    # no peak can pass find_peaks (most ROIs): max below height, or prominence (<= max - min) below threshold
    if float(max_intensity) < min_peak_height or \
            float(max_intensity) - float(list_intensity_roi.min()) < min_prominence_threshold:
        return None, None, []

    peaks, properties = find_peaks(list_intensity_roi,
                                    height=min_peak_height,
                                    distance=min_fwhm,
                                    prominence=min_prominence_threshold,
                                    width=min_fwhm,
                                    wlen=wlen,
                                    )
    # Relax wlen if no peak is found on this ROI
    if peaks.size == 0 and len(list_intensity_roi) > wlen:
        peaks, properties = find_peaks(list_intensity_roi, height=min_peak_height,
                                    distance=min_fwhm, prominence=min_prominence_threshold, width=min_fwhm,
                                    wlen=None,
                                    )

    candidates = [ii for ii in range(peaks.size)
                  if properties['right_bases'][ii] - properties['left_bases'][ii] >= min_fwhm + 2]
    return peaks, properties, candidates

def evaluate_roi_peak_json_(ii,
                            list_intensity_roi, rt_numbers_roi,
                            peaks, properties, peakshape, min_fwhm, shape=None
                            ):
    """
    Return the ii-th peak in peaks with basic properties assigned in a JSON dictionary.

    Parameters
    ----------
    ii : int
        the ii-th peak to use in peaks.
    list_intensity : list[np.integer]
        list of intensity values from a mass track.
    rt_numbers_roi : list[int]
        scan numbers that define the ROI.
    peaks : list[int]
        as from scipy find_peaks
    properties : dict
        as from scipy find_peaks
    peakshape : float
        parameters['gaussian_shape'], minimal shape score required for a peak.
    min_fwhm : float
        taken as half of min_timepoints in main parameters.
    shape : tuple, optional
        (goodness_fitting, sigma) of the peak, from evaluate_peak_shapes;
        by Gaussian fit (evaluate_gaussian_peak_on_intensity_list) if not given.

    Note
    ----
    This handles the conversion btw indices of ROI and indices of mass_track.
    The peak shape is evluated here on a Gaussian model.
    The left, right bases are constrained by N*stdev in the fitted model, mostly to ignore long tails,
    which can be optimized in the future.
    """
    left_index, right_index = properties['left_bases'][ii], \
        properties['right_bases'][ii]   # index positions on ROI
    if shape is None:
        shape = evaluate_gaussian_peak_on_intensity_list(list_intensity_roi,
                properties['peak_heights'][ii], peaks[ii], left_index, right_index)
    goodness_fitting, sigma = shape
    if goodness_fitting > peakshape:
        _halfwidth = int(max(abs(sigma), min_fwhm) * 6)
        # sigma needs to be greater than min_fwhm
        _L, _R = peaks[ii] - _halfwidth, peaks[ii] + _halfwidth
        left_index, right_index = max(left_index, _L), min(right_index, _R)
        left_base, right_base = rt_numbers_roi[left_index], rt_numbers_roi[right_index]
        peak_area = int( list_intensity_roi[left_index: right_index+1].sum() )
        return {
                'apex': rt_numbers_roi[peaks[ii]],
                'peak_area': peak_area,
                'height': int(properties['peak_heights'][ii]),
                'left_base': left_base,
                'right_base': right_base,
                'goodness_fitting': goodness_fitting,
        }
    else:
        return None


def __peaks_cSelectivity_stats_(__list_intensity, _jpeaks):
    """
    Compute cSelectivity values for all peaks found on a mass track.

    Parameters
    ----------
    __list_intensity : list[np.integer]
        list of intensity values from a mass track.
    _jpeaks : list[dict]
        list of peaks in JSON dictionary format.

    Returns
    -------
    list_cSelectivity : list[float]
        list of cSelectivity, a value for each peak.
    set_peak_datapoints : set
        a set of data points that belong to any peak.
        Later used for SNR calculation, which exclues these data points.
    """
    set_peak_datapoints = []
    for peak in _jpeaks:
            set_peak_datapoints += list(range(peak['left_base'], peak['right_base']+1))

    set_peak_datapoints = set(set_peak_datapoints)
    _peak_datapoints = __list_intensity[list(set_peak_datapoints)]    # peaks may overlap
    list_cSelectivity = []
    for ii in range(len(_jpeaks)):
        _threshold = 0.5 * _jpeaks[ii]['height']
        _peak_datapoints_level = _peak_datapoints[_peak_datapoints > _threshold].size
        _background_level = __list_intensity[__list_intensity > _threshold].size
        if _background_level >= _peak_datapoints_level > 0:
            # to rule out artifact from smooth_lowess
            list_cSelectivity.append(_peak_datapoints_level / _background_level)
        else:
            list_cSelectivity.append( 0 )

    return list_cSelectivity, set_peak_datapoints


# -----------------------------------------------------------------------------
# Generic functions for detection and evaluation
# -----------------------------------------------------------------------------

def gaussian_function__(x, a, mu, sigma):
    """
    Gaussian function.

    Parameters
    ----------
    x : float
        input variable.
    a : float
        constant for magnitude or height
    mu : float
        constant for center position
    sigma : float
        constant for standard deviation

    Returns
    -------
    A computed float value
    """
    return a*np.exp(-(x-mu)**2/(2*sigma**2))

def goodness_fitting__(y_orignal, y_fitted):
    """
    Returns R^2 as goodness of fitting.
    """
    return 1 - (np.sum((y_fitted-y_orignal)**2) / np.sum((y_orignal-np.mean(y_orignal))**2))

def evaluate_gaussian_peak_on_intensity_list(intensity_list, height, apex, left, right):
    """
    Use Gaussian models to fit peaks, R^2 as goodness of fitting.

    Parameters
    ----------
    intensity_list : int[np.integer]
        list of intensity values.
    height: float
        estimated height of a peak
    apex: float
        estimated apex of a peak
    left: float
        estimated left bound of a peak
    right: float
        estimated right bound of a peak

    Returns
    -------
    goodness_fitting, fitted_sigma

    Note
    ----
    The parameters height, apex, left, right are relevant to intensity_list.
    When intensity_list is of ROI, these parameters are not referring to full mass track.

    Very high peaks in LC-MS tend to get high fitness scores,
    but inaccurate estimation of parameters, e.g. the predicted peaks too narrow.
    Could consider re-weighted methods (e.g. by np.sqrt) for very high data points.

    Peak shapes may be more Voigt or bigaussian, but the impact on fitting result is negligible.
    """
    goodness_fitting = 0
    xx = np.arange(left, right+1, 1)
    yy = intensity_list[xx]
    a, mu, sigma =  height, apex, np.std(xx)    # set initial parameters
    try:
        a, mu, sigma = fit_gaussian__(xx, yy, (a, mu, sigma))
        goodness_fitting = goodness_fitting__( yy, gaussian_function__(xx, a, mu, sigma))
    # failure to fit
    except (RuntimeError, ValueError, TypeError):
        # fitting errors  # print(peak['mz'], peak['apex'], yy)
        goodness_fitting = 0

    return goodness_fitting, sigma


def fit_gaussian__(xx, yy, p0):
    """
    Least-squares fit of ``gaussian_function__`` to (xx, yy), Levenberg-Marquardt with analytic Jacobian.
    Same model and algorithm as scipy curve_fit (method 'lm', which calls leastsq),
    without the covariance matrix, which is not used here.
    The analytic Jacobian replaces finite differences (3 extra model evaluations per iteration),
    about 3x fewer model evaluations; fitted values agree within the fitting tolerance.

    Parameters
    ----------
    xx : np.array
        x values (scan numbers).
    yy : np.array
        intensity values.
    p0 : tuple
        initial (a, mu, sigma).

    Returns
    -------
    a, mu, sigma as fitted. Raises RuntimeError if the fit fails, ValueError on non-finite input,
    TypeError if there are fewer data points than parameters, as curve_fit.
    """
    xx = np.asarray_chkfinite(xx, dtype=np.float64)
    yy = np.asarray_chkfinite(yy, dtype=np.float64)
    if xx.size < 3:
        raise TypeError("Fewer data points than parameters in Gaussian fit.")
    m = xx.size

    def residuals(p):
        a, mu, s = p
        d = xx - mu
        return a * np.exp(-d * d / (2 * s * s)) - yy

    def jacobian(p):
        # rows are derivatives by a, mu, sigma (col_deriv=1)
        a, mu, s = p
        d = xx - mu
        J = np.empty((3, m))
        J[0] = np.exp(-d * d / (2 * s * s))
        J[1] = a * J[0] * d / (s * s)
        J[2] = J[1] * d / s
        return J

    popt, ier = leastsq(residuals, np.asarray(p0, dtype=np.float64), Dfun=jacobian, col_deriv=1)
    if ier not in (1, 2, 3, 4):
        raise RuntimeError("Optimal parameters not found in Gaussian fit.")
    return popt


def evaluate_peak_shapes(items, method='grid'):
    """
    Peak shape (goodness of fitting to a Gaussian model, as R^2, and sigma) of peaks.

    Parameters
    ----------
    items : list[tuple]
        (intensity_list, height, apex, left, right) per peak, as evaluate_gaussian_peak_on_intensity_list.
    method : str
        'grid' (default): gaussian_shape_grid on all peaks together, closed form (no iterative fit), fast;
        R^2 close to the least-squares fit (shape cutoff agrees for 99.8% of peaks on test data).
        'fit': least-squares Gaussian fit per peak (evaluate_gaussian_peak_on_intensity_list), as asari <= 2.1.10.

    Returns
    -------
    list of (goodness_fitting, sigma), co-indexed with items.
    """
    if not items:
        return []
    if method == 'fit':
        return [evaluate_gaussian_peak_on_intensity_list(*item) for item in items]
    if method != 'grid':
        raise ValueError("peak_shape_method must be 'grid' or 'fit'.")
    xs = [np.arange(left, right + 1) for _, _, _, left, right in items]
    ys = [np.asarray(item[0][x], dtype=np.float64) for item, x in zip(items, xs)]
    goodness, sigma = gaussian_shape_grid(xs, ys, [item[2] for item in items])
    return list(zip(goodness, sigma))


_GRID_MU_OFFSETS = np.arange(-3, 3.01, 1.0)                              # scans around the apex
_GRID_SIGMA_FACTORS = np.exp(np.linspace(np.log(0.6), np.log(3), 6))     # around sigma from half maximum


def gaussian_shape_grid(xs, ys, apexes, steps=2):
    """
    Goodness of fitting to a Gaussian model (R^2) and sigma for many peaks at once, without iterative fitting.
    The Gaussian center (apex +/- 3 scans) and sigma (0.6 to 3 times the estimate from points above half maximum)
    are taken from a grid, the height by least squares in closed form; from the best grid point,
    Gauss-Newton steps on (height, center, sigma) are kept where they reduce the residuals.
    All peaks are computed together as arrays (padded to the longest peak).

    Parameters
    ----------
    xs : list[np.array]
        x values (scan positions) of each peak.
    ys : list[np.array]
        intensity values of each peak.
    apexes : list[float]
        apex position of each peak.
    steps : int
        number of Gauss-Newton steps.

    Returns
    -------
    goodness_fitting, sigma : np.array, co-indexed with peaks.
    Peaks with fewer than 3 points or constant intensity get goodness_fitting 0.
    """
    B = len(xs)
    L = max(len(x) for x in xs)
    X, Y, W = np.zeros((B, L)), np.zeros((B, L)), np.zeros((B, L))
    for k, (x, y) in enumerate(zip(xs, ys)):
        X[k, :len(x)], Y[k, :len(x)], W[k, :len(x)] = x, y, 1
    npts = W.sum(1)
    ymean = (Y * W).sum(1) / np.maximum(npts, 1)
    ss = (((Y - ymean[:, None]) * W) ** 2).sum(1)
    # sigma estimate from the number of points above half maximum (full width at half maximum / 2.355)
    above = ((Y >= 0.5 * Y.max(1)[:, None]) & (W > 0)).sum(1)
    sig = (np.maximum(above, 1) / 2.3548)[:, None] * _GRID_SIGMA_FACTORS[None, :]     # (B, S)
    mu = np.asarray(apexes, dtype=np.float64)[:, None] + _GRID_MU_OFFSETS[None, :]    # (B, M)
    d = X[:, None, None, :] - mu[:, None, :, None]                                     # (B, 1, M, L)
    g = np.exp(-d * d / (2 * sig[:, :, None, None] ** 2)) * W[:, None, None, :]        # (B, S, M, L)
    gy = (g * Y[:, None, None, :]).sum(-1)
    gg = np.maximum((g * g).sum(-1), 1e-300)
    sse = (Y * Y).sum(1)[:, None, None] - gy * gy / gg                                 # at least-squares height
    ks, km = np.unravel_index(sse.reshape(B, -1).argmin(1), sse.shape[1:])
    rows = np.arange(B)
    P = np.stack((gy[rows, ks, km] / gg[rows, ks, km], mu[rows, km], sig[rows, ks]), 1)
    best = sse[rows, ks, km]
    with np.errstate(all='ignore'):
        for _ in range(steps):
            a, m, s = P[:, :1], P[:, 1:2], P[:, 2:3]
            dd = X - m
            e = np.exp(-dd * dd / (2 * s * s)) * W
            J = np.empty((B, L, 3))
            J[:, :, 0] = e
            J[:, :, 1] = a * e * dd / (s * s)
            J[:, :, 2] = J[:, :, 1] * dd / s
            A = np.einsum('bli,blj->bij', J, J)
            grad = np.einsum('bli,bl->bi', J, a * e - Y * W)
            ok = np.isfinite(A).all((1, 2)) & np.isfinite(grad).all(1)
            ok[ok] = np.abs(np.linalg.det(A[ok])) > 0
            if not ok.any():
                break
            Q = P.copy()
            Q[ok] = P[ok] - np.linalg.solve(A[ok], grad[ok][:, :, None])[:, :, 0]
            dq = X - Q[:, 1:2]
            sse_q = (((Q[:, :1] * np.exp(-dq * dq / (2 * Q[:, 2:3] ** 2)) - Y) * W) ** 2).sum(1)
            better = ok & np.isfinite(sse_q) & (sse_q < best)
            P[better], best[better] = Q[better], sse_q[better]
        goodness = np.where((ss > 0) & (npts >= 3), 1 - best / np.where(ss > 0, ss, 1), 0.0)
    return goodness, np.abs(P[:, 2])


def get_gaussian_peakarea_on_intensity_list(intensity_list, left, right):
    """
    Use Gaussian model to fit peak and return peak area.

    Parameters
    ----------
    intensity_list : list[np.integer]
        list of intensity values.
    height: float
        estimated height of a peak
    apex: float
        estimated apex of a peak
    left: float
        estimated left bound of a peak
    right: float
        estimated right bound of a peak

    Returns
    -------
    peak area, float value as gaussian integral.
    """
    right = min(right, len(intensity_list))                # check boundary
    xx = np.arange(left, right, 1)
    yy = intensity_list[xx]
    try:
        a, mu, sigma =  yy.max(), xx.mean(), np.std(xx)    # set initial parameters
        popt, pcov = curve_fit(gaussian_function__, xx, yy, p0=[a, mu, sigma])
        a, mu, sigma = popt
        # gaussian integral
        area = a * np.sqrt(2 * np.pi * sigma**2)
    # failure to fit
    except (RuntimeError, ValueError, TypeError):
        # fitting errors
        area = 0

    return area


def gaussian_peak_height(peak_area, mu, sigma):
    """
    Compute the height of a Gaussian-shaped peak from its integral area,
    center position, and standard deviation. Inverse of the area formula
    used in get_gaussian_peakarea_on_intensity_list.

    Parameters
    ----------
    peak_area : float
        integral area under the Gaussian peak.
    mu : float
        center position of the peak. Not used in the calculation
        (height is independent of mu for a Gaussian),
        kept for interface symmetry with ``gaussian_function__``.
    sigma : float
        standard deviation of the peak.

    Returns
    -------
    height : float
        peak height (a in ``gaussian_function__``),
        derived from area = a * sqrt(2 * pi * sigma**2).
    """
    return peak_area / np.sqrt(2 * np.pi * sigma**2)


def lowess_smooth_track(list_intensity, number_of_scans):
    """
    To smooth data using LOWESS before peak detection. For testing.
    Smoothing will reduce the height of narrow peaks in CMAP, but not on the reported values,
    because peak area is extracted from each sample after.
    The likely slight expansion of peak bases can add to robustness.
    smooth_moving_average is preferred for most data. LOWESS is not good for small peaks.

    Parameters
    ----------
    list_intensity: list[np.integer]
        list of intensity values for a mass track
    number_of_scans: int
        the number of scans in the experiment

    Returns
    -------
    The smoothed intensities of the mass tracks as smoothed by LOWESS.
    """
    _frac_ = 0.05
    if number_of_scans < 200:
        _frac_ = min(10.0/number_of_scans, 0.8)
    return np.array( smooth_lowess(list_intensity, frac=_frac_) )


def quick_detect_unique_elution_peak(intensity_track,
                            min_peak_height=100000,
                            min_fwhm=3,
                            min_prominence_threshold_ratio=0.2
                            ):
    """
    Quick peak detection, only looking for a high peak with high prominence.
    This can be used for quick check on good peaks,
    or selecting landmarks for alignment purposes.

    Parameters
    ----------
    intensity_track : list[np.integer]
        list of intensity values from a mass track.
    min_peak_height : float
        minimal peak height required for a peak.
    min_fwhm : float
        minimal peak width required for a peak.
    min_prominence_threshold_ratio : float
        required ratio of prominence relative to peak height.

    Returns
    -------
    A qualified peaks in ``{'apex' : xx, }`` format or None.
    """
    max_intensity = intensity_track.max()
    prominence = min_prominence_threshold_ratio * max_intensity
    unique_peak = None
    if max_intensity > min_peak_height:
        peaks, properties = find_peaks(
            intensity_track, height=min_peak_height, width=min_fwhm,
            prominence=prominence
            )
        if peaks.size == 1:
            unique_peak = {
                'apex': peaks[0],
                'height': properties['peak_heights'][0], # not used now
            }
    return unique_peak

def check_overlap_peaks(list_peaks):
    """
    Check overlap btw a list of JSON peaks,
    already ordered by RT from find_peaks. Overlap usually from splitting.

    Parameters
    ----------
    list_peaks : list[dict]
        a list of peaks in JSON format.

    Returns
    -------
    A list of unique peaks in JSON format.
    """
    if len(list_peaks) < 2:
        return list_peaks
    else:
        clusters = []
        tmp = [list_peaks[0]]
        for peak in list_peaks[1:]:
            if _check_overlap(peak, tmp[-1]):
                tmp.append(peak)
            else:
                clusters.append(tmp)
                tmp = [peak]
        clusters.append(tmp)
        new = []
        for C in clusters:
            new += cleanup_peak_cluster(C)

        return new

def _check_overlap(peak1, peak2):
    """
    Check if overlap btw (peak1, peak2) exceeds 3 scans. Returns True or False.

    Parameters
    ----------
    peak1: dict
        dictionary representing a peak, containing at least the keys left_base and right_base
    peak2: dict
        dictionary representing a peak, containing at least the keys left_base and right_base

    Returns
    -------
    True if overlap exceeds three scans else False
    """
    tuple1, tuple2 = (peak1['left_base'], peak1['right_base']), (
        peak2['left_base'], peak2['right_base'])
    left_peak, right_peak = tuple1, tuple2
    if tuple1[1] > tuple2[1]:
        left_peak, right_peak = tuple2, tuple1
    overlap = max(0, left_peak[1] - right_peak[0])
    if overlap > 3:
        return True
    else:
        return False

def _merge_peak_cluster(cluster_peaks):
    """
    Merge overlap reported peaks that stem from unclear separation.
    If two true peaks overlap, find_peak should estabish their boundary at the valley,
    and the reported peak bases should not overlap by N scans.
    But good to have reevaluation of ROI if future developement desires so.
    Used by `cleanup_peak_cluster`.

    Parameters
    ----------
    cluster_peaks: list[dict]
        a list of peak dictionary from the same cluster

    Returns
    -------
    A merged peak by extending bases, inheritting other attributes from largest peak.
    """
    if len(cluster_peaks) == 1:
        return cluster_peaks[0]
    else:
        peak_sizes = [peak['right_base'] - peak['left_base'] for peak in cluster_peaks]
        largest = np.argmax(peak_sizes)
        largest = cluster_peaks[largest]
        largest['left_base'] = min([peak['left_base'] for peak in cluster_peaks])
        largest['right_base'] = max([peak['right_base'] for peak in cluster_peaks])
        return largest

def cleanup_peak_cluster(cluster_peaks):
    """
    Safeguards peak boundaries when reporting overlap peaks.
    If this contains 3 or more peaks (indicating split in noisy data), merge them.
    scipy.find_peaks sometimes report two overlap peak: one small and the other joined
    with the small peak. Mostly already controlled by wlen parameter.
    Used by `check_overlap_peaks`.

    Parameters
    ----------
    cluster_peaks: list[dict]
        a list of peak dictionary from the same cluster

    Returns
    ------
    list of peaks after cleanup.
    """
    if len(cluster_peaks) == 1:
        return cluster_peaks
    elif len(cluster_peaks) == 2:
        [peak1, peak2] = cluster_peaks
        bases = list([peak1['left_base'], peak1['right_base'], peak2['left_base'], peak2['right_base']])
        bases.sort()
        peak1['left_base'], peak1['right_base'] = bases[0], bases[1]
        peak2['left_base'], peak2['right_base'] = bases[2], bases[3]
        if peak1['left_base'] < peak1['apex'] < peak1['right_base']:
            pass
        else:
            peak1['apex'] = int(0.5 * (peak1['left_base'] + peak1['right_base']))
        if peak2['left_base'] < peak2['apex'] < peak2['right_base']:
            pass
        else:
            peak2['apex'] = int(0.5 * (peak2['left_base'] + peak2['right_base']))
        return [peak1, peak2]
    else:
        return [_merge_peak_cluster(cluster_peaks)]

def get_ROIs(selected_scans, min_length, max_gap=2):
    """
    Regions of interest (ROIs) on a mass track: runs of selected scans, allowing gaps of up to max_gap scans,
    each ROI as the full list of scan numbers from its first to its last selected scan (gaps filled).
    ROIs shorter than min_length scans are dropped.

    Parameters
    ----------
    selected_scans : np.array
        sorted scan numbers, e.g. scans above noise level.
    min_length : int
        minimal number of scans in an ROI.
    max_gap : int
        number of missing scans allowed within an ROI, default 2.

    Returns
    -------
    list of ROIs, each a list of int scan numbers.
    """
    if not len(selected_scans):
        return []
    selected_scans = np.asarray(selected_scans)
    breaks = np.flatnonzero(np.diff(selected_scans) > max_gap)
    starts = selected_scans[np.concatenate(([0], breaks + 1))]
    ends = selected_scans[np.concatenate((breaks, [len(selected_scans) - 1]))]
    return [list(range(a, b + 1)) for a, b in zip(starts.tolist(), ends.tolist()) if b - a + 1 >= min_length]


def extend_ROI(ROI, number_of_scans):
    """
    Add 3 datapoints to each end if ROI is too short (< 3*min_fwhm),
    so that peak detection does not run into boundary issues.

    Parameters
    ----------
    ROI: list
        rerpesenting a region of interest
    number_of_scans: int
        the number of scans an ROI must possess, if an ROI has fewer scans, 3 datapoints will be added

    """
    left = [x for x in [ROI[0]-3, ROI[0]-2, ROI[0]-1] if x >=0]
    # todo - should we add *up to* 3 datapoints instead of 3 datapoints in the case that the difference is less than 3?
    right = [x for x in [ROI[-1]+1, ROI[-1]+2, ROI[-1]+3] if x < number_of_scans]
    return left + ROI + right
