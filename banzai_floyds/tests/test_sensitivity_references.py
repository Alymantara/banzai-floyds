"""The sensitivity must not absorb the standard's own lines when its reference does not reproduce them (AVA, Dec 2026:
the ESO reference of Feige 110 put +8 per cent at observed H-beta into every COJ spectrum calibrated with it)."""
import numpy as np
from astropy.table import Table

from banzai_floyds.quality import quality_flags
from banzai_floyds.utils.flux_utils import (evaluate_sensitivity, fit_sensitivity, line_imprint, parse_line_mask,
                                            red_runaway, reference_line_mask, reference_smoothing_sigma,
                                            standard_at_resolution)

LINES = {4861.3: (0.30, 4.0), 4340.5: (0.30, 4.0), 4101.7: (0.30, 4.0), 4685.7: (0.15, 2.0), 3970.1: (0.25, 3.5),
         3889.0: (0.25, 3.5)}
# Masks of about three times the blurred reference's line width (its wings still differ from FLOYDS beyond that):
# the synthetic lines here are blurred by 6 A, the real references' masks are set from the FLOYDS data
MASKLINE = '3889.0/22 3970.1/22 4101.7/25 4340.5/25 4861.3/25 4685.7/15'
FLOYDS_SIGMA = 3.0


def true_response(w):
    """A smooth response with a 4 per cent instrumental notch 50 A wide (FWHM), which the fit must keep."""
    smooth = 1 + 0.3 * ((w - 4500) / 1000) - 0.2 * ((w - 4500) / 1000) ** 2
    return smooth * (1 - 0.04 * np.exp(-0.5 * ((w - 4430) / 21) ** 2))


def star(w):
    flux = (w / 4500.0) ** -4
    for centre, (depth, sigma) in LINES.items():
        flux = flux * (1 - depth * np.exp(-0.5 * ((w - centre) / sigma) ** 2))
    return flux


def observe(offset=0.0):
    """A FLOYDS blue-order observation: the star at the instrument resolution times the response, as counts; the
    star's wavelength scale can be off by `offset` A (a wide slit, an arc zero point)."""
    fine = np.arange(3200.0, 5800.0, 0.2)
    observed_star = standard_at_resolution(fine, fine, star(fine), FLOYDS_SIGMA)
    w = np.arange(3400.0, 5600.0, 1.74)
    counts = np.interp(w - offset, fine, observed_star) * true_response(w) * 1e4
    return w, counts, np.sqrt(counts) * 0 + counts * 2e-3


def reference(blur):
    """A reference spectrum of the star whose own resolution is `blur` A (sigma), sampled every 2 A."""
    fine = np.arange(3200.0, 5800.0, 0.2)
    w = np.arange(3200.0, 5800.0, 2.0)
    return Table({'wavelength': w, 'flux': np.interp(w, fine, standard_at_resolution(fine, fine, star(fine), blur))})


def fitted_error(ref, offset=0.0, mask=None):
    w, counts, errors = observe(offset)
    expected = standard_at_resolution(w, np.asarray(ref['wavelength']), np.asarray(ref['flux']),
                                      reference_smoothing_sigma(ref, FLOYDS_SIGMA, w.min(), w.max()))
    use = np.ones(w.size, bool) if mask is None else reference_line_mask(w, ref)
    spline = fit_sensitivity(w[use], counts[use], errors[use], expected[use], 20.0, 600.0, 6500.0)
    log_s = np.log(evaluate_sensitivity(spline, w))
    # S = flux / counts, so the true S is 1e-4 / response; compare shapes (the level is arbitrary)
    error = 100 * (log_s - np.log(1e-4 / true_response(w)))
    return w, error - np.median(error)


def at(w, values, centre, half=6.0):
    return float(np.mean(values[np.abs(w - centre) < half]))


def test_a_blurred_reference_leaves_its_lines_in_the_sensitivity():
    w, error = fitted_error(reference(6.0))
    assert max(abs(at(w, error, c)) for c in (4861.3, 4340.5, 4101.7)) > 2.0


def test_masked_lines_give_a_clean_sensitivity_and_keep_the_instrument():
    ref = reference(6.0)
    ref.meta['MASKLINE'] = MASKLINE
    w, error = fitted_error(ref, mask=True)
    for centre in LINES:
        assert abs(at(w, error, centre)) < 0.5, centre
    # the 50 A instrumental notch at 4430 A is still followed
    assert abs(at(w, error, 4430.0, half=10)) < 0.5


def test_masked_lines_survive_a_three_angstrom_offset():
    ref = reference(6.0)
    ref.meta['MASKLINE'] = MASKLINE
    w, error = fitted_error(ref, offset=3.0, mask=True)
    for centre in LINES:
        assert abs(at(w, error, centre)) < 0.5, centre


def test_a_sharp_reference_with_its_resolution_is_smoothed_in_quadrature():
    ref = reference(5.5 / 2.355)
    ref['fwhm'] = 5.5
    assert np.isclose(reference_smoothing_sigma(ref, FLOYDS_SIGMA, 3400, 5600), np.sqrt(9 - (5.5 / 2.355) ** 2))
    assert reference_smoothing_sigma(Table({'wavelength': [1.0], 'flux': [1.0]}), 3.0, 0, 2) == 3.0
    w, error = fitted_error(ref)
    for centre in (4861.3, 4340.5, 4101.7):
        assert abs(at(w, error, centre)) < 0.5, centre


def test_parse_line_mask():
    assert parse_line_mask('4861.3/20 4340.5/12') == [(4861.3, 20.0), (4340.5, 12.0)]
    assert parse_line_mask(None) == [] and parse_line_mask('') == []


def test_line_imprint_and_red_runaway_measures_and_flags():
    w = np.arange(3500.0, 5600.0, 1.7)
    clean = np.exp(0.1 * np.sin(w / 300.0))
    bumped = clean * (1 + 0.08 * np.exp(-0.5 * ((w - 4861.3) / 4.0) ** 2))
    assert abs(line_imprint(w, clean)) < 1.0
    assert line_imprint(w, bumped) > 4.0   # an 8 per cent peak, averaged over +-6 A
    red = np.arange(5000.0, 9800.0, 3.5)
    smooth = np.exp(-((red - 6500) / 3000) ** 2)
    runaway = smooth * np.exp(1.0 * np.sin((red - 6500) / 300.0) * (red > 6500))
    assert red_runaway(red, smooth) < 0.1
    assert red_runaway(red, runaway) > 0.5
    assert 'SENSLINE' in quality_flags({'L1QSNLN': 8.0})[1]
    assert 'SENSRED' in quality_flags({'L1QSNRD': 0.9})[1]
    assert not {'SENSLINE', 'SENSRED'} & set(quality_flags({'L1QSNLN': 2.0, 'L1QSNRD': 0.2})[1])


def test_calibrate_counts_matches_the_pipeline_stages():
    from astropy.table import Table
    from banzai_floyds.recalibrate import calibrate_counts
    from banzai_floyds.utils.flux_utils import flux_calibrate
    w = np.concatenate([np.linspace(3300, 5700, 50), np.linspace(5000, 10000, 60)])
    order = np.array([2] * 50 + [1] * 60)
    counts = 1000 + 100 * np.sin(w / 300)
    data = Table({'wavelength': w, 'order': order, 'fluxraw_optimal': counts, 'fluxrawerr_optimal': np.sqrt(counts),
                  'fluxraw_unweighted': counts, 'fluxrawerr_unweighted': np.sqrt(counts)})
    sensitivity = Table({'wavelength': w, 'order': order, 'sensitivity': 1e-15 * (1 + w / 1e4)})
    header = {'HEIGHT': 3055.0, 'AIRMASS': 1.3, 'EXPTIME': 600.0}
    telluric = Table({'wavelength': w[order == 1], 'telluric': np.where(w[order == 1] > 7600, 0.7, 1.0)})
    expected = flux_calibrate(data.copy(), sensitivity, 3055.0, 1.3, 600.0, raw_key='fluxraw_optimal',
                              error_key='fluxrawerr_optimal', flux_key='flux_optimal',
                              flux_error_key='fluxerror_optimal')
    expected['flux_optimal'][order == 1] /= telluric['telluric']
    result = calibrate_counts(data.copy(), sensitivity, header, telluric)
    np.testing.assert_allclose(result['flux_optimal'], expected['flux_optimal'], rtol=1e-12)
