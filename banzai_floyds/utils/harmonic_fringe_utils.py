"""Harmonic model of the CCD fringes for wide-slit FLOYDS spectra (red order).

A slit-filling lamp washes out the fringe contrast and the higher harmonics but keeps the phase. The phase map
phi(x, y) is therefore taken from a lamp flat (argument of the analytic signal of its fringe component), and the
fringe transmission of each extracted spectrum is fitted as

    ln T(lambda) = sum_k sum_j h_j(lambda) [a_jk C_k(lambda) + b_jk S_k(lambda)],   k = 1..K,

with C_k, S_k the profile-weighted projections of cos(k phi), sin(k phi) onto the extraction bins and h_j hat functions
in wavelength (amplitude and phase offset may drift slowly along the order). The fit is linear least squares on the
high-passed ln flux with sigma clipping. Used by the pipeline stage banzai_floyds.fringe.HarmonicFringeCorrector and
by the archive re-extraction tool banzai_floyds.diagnostics.reextract.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import hilbert


TELLURIC_1D_MASK = [(6860, 6960), (7150, 7350), (7560, 7720), (8100, 8380), (8900, 9300)]

HARMONIC_NODES = (6800.0, 7300.0, 7800.0, 8300.0, 8800.0, 9300.0, 9800.0)

TELLURIC_CORRECTED_MASK = [(7560, 7720)]

# Bands fitted jointly with the fringes (one ln-depth coefficient each, on a smooth telluric template), and the
# ranges still masked in the joint fit (the saturated O2 A band, and the 8900-9300 A water band, which is handled
# by the telluric-corrected fit blended in redward of 8850 A)
JOINT_TELLURIC_BANDS = [(6255, 6335), (6850, 7090), (7135, 7400), (7870, 8050), (8085, 8400)]
JOINT_TELLURIC_MASK = [(7560, 7720), (8900, 9300)]


# Emission lines of AGN in and near the fringe-fit range (rest wavelength in air, A; half-width of the masked window
# in A, observed: the narrow lines at the FLOYDS resolution of a wide slit, the broad Balmer lines over their core)
AGN_LINES = {'He I 5876': (5875.6, 25.0), '[Fe VII] 6087': (6087.0, 20.0), '[O I] 6300': (6300.3, 20.0),
             '[S III] 6312': (6312.1, 15.0), '[O I] 6364': (6363.8, 20.0), '[Fe X] 6375': (6374.5, 15.0),
             'H-alpha + [N II]': (6562.8, 70.0), 'He I 6678': (6678.2, 20.0), '[S II] 6716': (6716.4, 20.0),
             '[S II] 6731': (6730.8, 20.0), 'He I 7065': (7065.2, 20.0), '[Ar III] 7136': (7135.8, 20.0),
             '[O II] 7320': (7319.9, 20.0), '[O II] 7330': (7330.2, 20.0), '[Ar III] 7751': (7751.1, 20.0),
             'O I 8446': (8446.4, 25.0), 'Ca II 8498': (8498.0, 20.0), 'Ca II 8542': (8542.1, 20.0),
             'Ca II 8662': (8662.1, 20.0), '[S III] 9069': (9068.6, 20.0), 'Pa-epsilon': (9545.9, 30.0)}


def catalogue_line_ranges(redshift, lines=AGN_LINES, max_wavelength=7500.0):
    """Observed ranges (A) of the catalogue's emission lines at `redshift`, overlapping ranges merged, for the lines
    observed blueward of `max_wavelength`. Redward of ~7500 A the fringes are 5-30 per cent and well constrained by
    the data: masking the lines there (O I 8446, the Ca II triplet, [S III] 9069) leaves the fringes under them badly
    interpolated (the residual in the clean windows rose from 3.3 to 8.6 per cent on 25 AGN spectra)."""
    if redshift is None or not np.isfinite(redshift):
        return []
    ranges = sorted((rest * (1 + redshift) - half, rest * (1 + redshift) + half) for rest, half in lines.values()
                    if rest * (1 + redshift) < max_wavelength)
    merged = []
    for lo, hi in ranges:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    return [(float(lo), float(hi)) for lo, hi in merged]


def merge_ranges(*lists):
    """One sorted list of (min, max) ranges with overlaps merged."""
    merged = []
    for lo, hi in sorted(r for ranges in lists for r in ranges):
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    return merged


def emission_line_ranges(wavelength, flux, contrast=0.3, long=300.0, pad=30.0, min_wavelength=6100.0,
                         max_wavelength=7000.0, error=None, nsigma=5.0):
    """Wavelength ranges of the target's strong emission lines in the red order, to leave out of the fringe fit.

    The fit works on the 150 A high-pass of ln flux, through which a broad emission line passes: with nothing to stop
    it, the fringe model absorbs the line (NGC 4051 H-alpha, 4 x its continuum: corrections of 0.75-1.7 under the
    line, where the real fringes are 2-3 per cent). A line is where the flux exceeds a `long` A running median by
    more than `contrast` (the fringes reach about 16 per cent) and, with `error`, by `nsigma` errors, in at least two
    adjacent bins; each range is padded by `pad` A for the wings. The
    fringe amplitude across a masked line is interpolated by the model's hat functions, as across the telluric
    bands. Returns a list of (min, max) in A."""
    wavelength = np.asarray(wavelength, float)
    flux = np.asarray(flux, float)
    order = np.argsort(wavelength)
    wavelength, flux = wavelength[order], flux[order]
    error = None if error is None else np.asarray(error, float)[order]
    good = np.isfinite(flux)
    if good.sum() < 20:
        return []
    filled = np.interp(wavelength, wavelength[good], flux[good])
    step = np.median(np.diff(wavelength))
    continuum = median_filter(filled, max(int(long / step), 3) | 1, mode='nearest')
    # redward of `max_wavelength` the fringes (5-30 per cent) and the telluric bands would pass for lines: there the
    # known lines come from the catalogue at the target's redshift (catalogue_line_ranges) instead
    line = (filled > (1.0 + contrast) * continuum) & (continuum > 0) & (wavelength > min_wavelength) & \
        (wavelength < max_wavelength)
    if error is not None:
        # a line, not noise (a spectrum of S/N 4 crosses the contrast on its own): significant in each bin, and in
        # at least two adjacent bins
        line &= np.nan_to_num(filled - continuum) > nsigma * np.where(np.isfinite(error) & (error > 0), error, np.inf)
    line &= np.convolve(line.astype(int), [1, 1, 1], mode='same') >= 2
    ranges = []
    for i in np.flatnonzero(line):
        lo, hi = wavelength[i] - pad, wavelength[i] + pad
        if ranges and lo <= ranges[-1][1]:
            ranges[-1] = (ranges[-1][0], hi)
        else:
            ranges.append((lo, hi))
    return [(float(lo), float(hi)) for lo, hi in ranges]


def telluric_template_columns(wavelength, order, sigma=9.0, bands=JOINT_TELLURIC_BANDS, template=None, pad=30.0):
    """ln of a smooth telluric transmission template (Matheson et al. 2000, convolved to `sigma` Angstroms), one
    column per band (zero outside band +- `pad`), for the joint fringe + telluric fit. Inside the bands the fringes
    are then fitted against the template's shape instead of interpolated from the band edges."""
    if template is None:
        import importlib.resources, os
        from astropy.io import ascii
        template = ascii.read(os.path.join(importlib.resources.files('banzai_floyds'), 'data', 'telluric.dat'))
    tw = np.asarray(template['wavelength'], float)
    step = np.median(np.diff(tw))
    t = gaussian_filter1d(np.asarray(template['telluric'], float), sigma / step, mode='constant', cval=1.0)
    wavelength = np.asarray(wavelength, float)
    log_t = np.log(np.clip(np.interp(wavelength, tw, t, left=1.0, right=1.0), 1e-3, 1.0))
    in_order = np.asarray(order) == 1
    return [np.where(in_order & (wavelength > lo - pad) & (wavelength < hi + pad), log_t, 0.0) for lo, hi in bands]

def project_fringe(binned, delta_shifted, order_id=1):
    """Profile-weighted mean of the fringe pattern over the pixels of each 1-px bin: sum(P d) / sum(P)."""
    order = np.asarray(binned['order'])
    sel = order == order_id
    wbin = np.asarray(binned['order_wavelength_bin'], float)[sel]
    P = np.asarray(binned['weights'], float)[sel]
    d = delta_shifted[np.asarray(binned['y'], int)[sel], np.asarray(binned['x'], int)[sel]]
    keys, inverse = np.unique(wbin, return_inverse=True)
    num = np.bincount(inverse, weights=P * d)
    den = np.bincount(inverse, weights=P)
    with np.errstate(invalid='ignore', divide='ignore'):
        return keys, num / den


def fringe_phase(delta, orders, order_id=1, sigma=1.0, min_length=64, highpass=None):
    """Fringe phase map: argument of the analytic signal (Hilbert transform along the dispersion, row by row) of
    the lightly smoothed fringe component. Zero outside the fringe region of the order.

    With `highpass` (pixels), structure on scales longer than that (slit illumination, the lamp's own shape) is
    removed first with a running median; otherwise it dominates the phase wherever the fringe contrast is low,
    e.g. at 6500-7500 A through a wide slit."""
    phase = np.zeros_like(delta, dtype=float)
    for y in range(delta.shape[0]):
        index = np.flatnonzero((orders[y] == order_id) & (delta[y] != 0) & np.isfinite(delta[y]))
        if len(index) < min_length:
            continue
        lo, hi = index[0], index[-1] + 1
        segment = gaussian_filter1d(np.nan_to_num(delta[y, lo:hi]), sigma)
        if highpass:
            segment = segment - median_filter(segment, int(highpass) | 1, mode='nearest')
        phase[y, lo:hi] = np.angle(hilbert(segment - segment.mean()))
    return phase


def blended_fringe_phase(delta, orders, wavelengths, order_id=1, sigma=1.0, highpass=31, blend=(7600.0, 7900.0)):
    """Phase with the long-scale structure removed (`highpass` pixels) blueward of blend[0] and without it redward
    of blend[1], interpolated on the unit circle in between. The fringe period grows from ~8 px at 7000 A to
    15-20 px beyond 8500 A, so a fixed high-pass that cleans the low-contrast blue part would eat the red fringes."""
    plain = fringe_phase(delta, orders, order_id=order_id, sigma=sigma)
    if not highpass:
        return plain
    blue = fringe_phase(delta, orders, order_id=order_id, sigma=sigma, highpass=highpass)
    weight = np.clip((wavelengths - blend[0]) / (blend[1] - blend[0]), 0.0, 1.0)
    mixed = np.angle((1.0 - weight) * np.exp(1j * blue) + weight * np.exp(1j * plain))
    return np.where(plain != 0, mixed, 0.0)


def harmonic_maps(phase, orders, wavelengths, n_harmonics=2, order_id=1, fringe_onset=6500.0, taper=300.0):
    """[cos(phi), sin(phi), cos(2 phi), sin(2 phi), ...] maps, tapered in from `fringe_onset`."""
    weight = np.clip((wavelengths - fringe_onset) / taper, 0.0, 1.0) * (orders == order_id) * (phase != 0)
    maps = []
    for k in range(1, n_harmonics + 1):
        maps += [weight * np.cos(k * phase), weight * np.sin(k * phase)]
    return maps


def _hat_functions(wavelength, nodes):
    hats = []
    for j in range(len(nodes)):
        unit = np.zeros(len(nodes))
        unit[j] = 1.0
        hats.append(np.interp(wavelength, nodes, unit))
    return np.array(hats)


def _highpass_long(wavelength, values, long=150.0):
    k = max(int(long / np.median(np.diff(wavelength))), 3) | 1
    return values - median_filter(values, k, mode='nearest')


def fit_fringe_harmonic(binned, extracted, maps, flux_key='fluxraw_optimal', order_id=1, nodes=HARMONIC_NODES,
                        mask=TELLURIC_1D_MASK, clip_sigma=5.0, n_iter=3, coefficients=None, long=150.0,
                        extra_columns=None, extra_nonnegative=True, bridge=(), amplitude_prior=None):
    """Fit (or, with `coefficients`, only evaluate) the harmonic fringe model on an extraction made without fringe
    correction. Returns dict with 'coefficients', 'fringe1d' (T - 1 on the rows of `extracted`, so that
    `apply_fringe_1d` divides by T), 'residual_ratio' (rms of the high-passed ln flux after/before, fitted pixels).

    `extra_columns` (arrays on the rows of `extracted`, in ln flux) are fitted jointly with the fringes but left out
    of 'fringe1d', e.g. ln of a telluric template per absorption band, so the fringes inside the bands are fitted
    instead of interpolated; their coefficients are returned as 'extra_coefficients'. With `extra_nonnegative`, a
    column whose coefficient comes out negative (a telluric band fitted as emission, e.g. a broad emission line of
    the target falling in the band) is dropped and the fit repeated.

    `bridge` lists ranges (A) where ln flux is replaced by a straight line between their edges before the high-pass
    (the target's emission lines, see emission_line_ranges): left in, a strong line lifts the running median of the
    high-pass over the pixels beside it, which the fringe model would then fit. Pass them in `mask` too.

    `amplitude_prior` = (wavelength, sigma): the fringe coefficients of the nodes at or blueward of `wavelength` get
    a Gaussian prior centred on zero with width `sigma` (in ln T, i.e. a fractional fringe amplitude). Blueward of
    ~7000 A the real fringes are 1-3 per cent and the lamp phase is noisy, so the fit is otherwise free to absorb an
    emission line nobody listed; the prior is added as rows of the least-squares problem, scaled by the noise of the
    data, so it only matters where the data do not constrain the amplitude."""
    rows = np.flatnonzero(np.asarray(extracted['order']) == order_id)
    wavelength = np.asarray(extracted['wavelength'], float)[rows]
    flux = np.asarray(extracted[flux_key], float)[rows]
    sort = np.argsort(wavelength)
    rows, wavelength, flux = rows[sort], wavelength[sort], flux[sort]
    good = np.isfinite(flux) & (flux > 0)
    fringe1d = np.zeros(len(extracted))
    if good.sum() < 100:
        return {'coefficients': None, 'fringe1d': fringe1d, 'residual_ratio': np.nan}
    log_flux = np.interp(wavelength, wavelength[good], np.log(flux[good]))
    for lo, hi in bridge:
        inside = (wavelength > lo) & (wavelength < hi)
        outside = ~inside
        if inside.any() and outside.sum() > 2:
            log_flux[inside] = np.interp(wavelength[inside], wavelength[outside], log_flux[outside])
    basis = []
    for image in maps:
        keys, projected = project_fringe(binned, image, order_id)
        basis.append(np.interp(wavelength, keys, np.nan_to_num(projected), left=0.0, right=0.0))
    hats = _hat_functions(wavelength, nodes)
    raw_columns = np.array([h * b for b in basis for h in hats])
    n_fringe = len(raw_columns)
    columns = list(raw_columns)
    for column in (extra_columns or []):
        columns.append(np.nan_to_num(np.asarray(column, float)[rows]))
    design = np.array([_highpass_long(wavelength, c, long) for c in columns]).T
    data = _highpass_long(wavelength, log_flux, long)
    use = good & (wavelength > nodes[0] - 100.0) & (wavelength < nodes[-1])
    for lo, hi in mask:
        use &= ~((wavelength > lo) & (wavelength < hi))
    before = np.std(data[use])
    if coefficients is None:
        active = np.abs(design[use]).sum(axis=0) > 0
        prior_columns = np.zeros(design.shape[1], bool)
        prior_weight = np.zeros(design.shape[1])
        if amplitude_prior is not None:
            limit, prior_sigma = amplitude_prior
            node_of_column = np.array([nodes[j] for _ in basis for j in range(len(nodes))])
            prior_columns[:n_fringe] = node_of_column <= limit
            # the prior is on the fringe amplitude a coefficient produces, not on the coefficient: a column's
            # amplitude is sqrt(2) times its rms where its hat function is non-zero (the projected lamp phase
            # averages to well below 1 across a wide profile)
            for i in np.flatnonzero(prior_columns):
                support = use & (np.abs(raw_columns[i]) > 0)
                amplitude = np.sqrt(2 * np.mean(raw_columns[i][support] ** 2)) if support.any() else 0.0
                prior_weight[i] = amplitude / prior_sigma
            prior_columns &= prior_weight > 0
        for _ in range(len(columns) - n_fringe + 1):
            coefficients = np.zeros(design.shape[1])
            fit_use = use.copy()
            scale = 1.4826 * np.median(np.abs(data[use] - np.median(data[use])))
            for _ in range(n_iter):
                a_matrix, b_vector = design[fit_use][:, active], data[fit_use]
                if prior_columns.any() and scale > 0:
                    prior_rows = np.flatnonzero(prior_columns[active])
                    penalty = np.zeros((prior_rows.size, a_matrix.shape[1]))
                    penalty[np.arange(prior_rows.size), prior_rows] = scale * prior_weight[active][prior_rows]
                    a_matrix = np.vstack([a_matrix, penalty])
                    b_vector = np.concatenate([b_vector, np.zeros(prior_rows.size)])
                solution, *_ = np.linalg.lstsq(a_matrix, b_vector, rcond=None)
                coefficients[active] = solution
                residual = data - design @ coefficients
                scale = 1.4826 * np.median(np.abs(residual[fit_use]))
                fit_use = use & (np.abs(residual) < clip_sigma * scale)
            negative = np.flatnonzero(coefficients[n_fringe:] < 0) + n_fringe
            if not extra_nonnegative or len(negative) == 0:
                break
            active[negative] = False
    coefficients = np.asarray(coefficients, float)
    residual = data - design @ coefficients
    fringe1d[rows] = np.exp(raw_columns.T @ coefficients[:n_fringe]) - 1.0
    return {'coefficients': coefficients, 'fringe1d': fringe1d, 'extra_coefficients': coefficients[n_fringe:],
            'residual_ratio': float(np.std(residual[use]) / before) if before > 0 else np.nan}


def apply_fringe_1d(extracted, fringe1d, keys=('fluxraw_optimal', 'fluxrawerr_optimal', 'fluxraw_boxcar',
                                               'fluxrawerr_boxcar', 'fluxraw', 'fluxrawerr')):
    factor = 1.0 + np.asarray(fringe1d)
    for key in keys:
        if key in extracted.colnames:
            extracted[key] = np.asarray(extracted[key], float) / factor
    extracted['fringe_correction'] = factor
    return extracted




# Stellar features of the standards (their line cores are not matched by the references at the FLOYDS resolution)
# and telluric bands, left out of the residual fringe template
RESIDUAL_TEMPLATE_MASK = [(0, 6200), (6255, 6335), (6520, 6620), (6655, 6700), (6850, 7090), (7135, 7400),
                          (7560, 7720), (7870, 8050), (8085, 8400), (8900, 9900)]


def fine_highpass(wavelength, values, short=12.0, long=150.0):
    """Ratio of running medians (`short` / `long` Angstroms) minus one: the fringe-scale structure of a spectrum."""
    values = np.asarray(values, float)
    step = np.median(np.diff(wavelength))
    return median_filter(values, max(int(short / step), 3) | 1, mode='nearest') / \
        median_filter(values, max(int(long / step), 3) | 1, mode='nearest') - 1.0


def residual_template(frames, x_grid, mask=RESIDUAL_TEMPLATE_MASK):
    """Median fringe-scale residual of several standards as a function of detector column.

    `frames` is a list of (wavelength, x, ratio): the fringe-corrected red-order counts of a standard divided by its
    reference spectrum, with the detector column x of each bin along the trace. The harmonic model leaves a static
    residual of ~0.7 per cent locked to the detector (common to all frames of one slit width); this is its median,
    zero inside the masked ranges."""
    rows = []
    for wavelength, x, ratio in frames:
        order = np.argsort(wavelength)
        wavelength, x, ratio = (np.asarray(a, float)[order] for a in (wavelength, x, ratio))
        good = np.isfinite(ratio) & (ratio > 0)
        if good.sum() < 100:
            continue
        r = fine_highpass(wavelength[good], ratio[good])
        keep = np.ones(good.sum(), bool)
        for lo, hi in mask:
            keep &= ~((wavelength[good] > lo) & (wavelength[good] < hi))
        r = np.where(keep, r, np.nan)
        xs = np.argsort(x[good])
        rows.append(np.interp(x_grid, x[good][xs], r[xs], left=np.nan, right=np.nan))
    if len(rows) < 3:
        return None
    with np.errstate(all='ignore'):
        return np.nan_to_num(np.nanmedian(np.array(rows), axis=0))


def apply_residual_template(wavelength, x, order, x_grid, template, mask=RESIDUAL_TEMPLATE_MASK):
    """Multiplicative residual (1 + template(x)) on the rows of an extraction; 1 in the masked ranges and order 2."""
    wavelength = np.asarray(wavelength, float)
    factor = 1.0 + np.interp(np.asarray(x, float), x_grid, template, left=0.0, right=0.0)
    keep = np.asarray(order) == 1
    for lo, hi in mask:
        keep &= ~((wavelength > lo) & (wavelength < hi))
    return np.where(keep, factor, 1.0)


def bin_columns(binned, order_id=1):
    """Profile-weighted mean detector column of each extraction bin: (wavelength bins, x)."""
    sel = np.asarray(binned['order']) == order_id
    wbin = np.asarray(binned['order_wavelength_bin'], float)[sel]
    weights = np.asarray(binned['weights'], float)[sel]
    x = np.asarray(binned['x'], float)[sel]
    keys, inverse = np.unique(wbin, return_inverse=True)
    with np.errstate(invalid='ignore', divide='ignore'):
        return keys, np.bincount(inverse, weights=weights * x) / np.bincount(inverse, weights=weights)
