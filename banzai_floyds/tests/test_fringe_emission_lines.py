"""The harmonic fringe fit must not take the target's emission lines for fringes (AVA, Dec 2026: the corrections
under NGC 4051's H-alpha reached 0.75-1.7 and turned the line into three peaks)."""
import numpy as np
from astropy.table import Table

from banzai_floyds.utils.harmonic_fringe_utils import emission_line_ranges, fit_fringe_harmonic

NODES = tuple(float(w) for w in range(6200, 9801, 200))


def fringe_amplitude(wavelength):
    """Fringes growing from ~1 per cent at 6500 A to 15 per cent at 8800 A."""
    return np.clip(0.01 + 0.14 * (wavelength - 6500) / 2300, 0.005, 0.15)


def synthetic(line_peak=3.0, line_sigma=12.0, centre=6578.0, phase_noise=2.0):
    """A red order with fringes and a broad emission line. The lamp phase that the model is built from is noisy
    blueward of 6900 A, where the lamp's own fringes are weak: that freedom is what lets the fit absorb a line."""
    wavelength = np.arange(5300.0, 9900.0, 3.5)
    x = np.arange(wavelength.size)
    rng = np.random.default_rng(3)
    true_phase = 2 * np.pi * x / 12.0
    phase = true_phase + phase_noise * rng.standard_normal(x.size) * (wavelength < 6900)
    taper = np.clip((wavelength - 6200) / 200, 0, 1)
    true_fringe = fringe_amplitude(wavelength) * taper * np.cos(true_phase)
    continuum = 1e4 * (wavelength / 7000) ** -1
    line = 1 + line_peak * np.exp(-0.5 * ((wavelength - centre) / line_sigma) ** 2)
    flux = continuum * line * (1 + true_fringe)
    binned = Table({'order': np.ones(x.size, int), 'order_wavelength_bin': wavelength, 'weights': np.ones(x.size),
                    'x': x, 'y': np.zeros(x.size, int)})
    maps = [(taper * f(k * phase))[np.newaxis, :] for k in (1, 2) for f in (np.cos, np.sin)]
    extracted = Table({'order': np.ones(x.size, int), 'wavelength': wavelength, 'fluxraw_optimal': flux})
    return wavelength, flux, binned, maps, extracted, true_fringe


def test_emission_line_ranges_finds_a_strong_line_but_not_fringes():
    wavelength, flux, *_ = synthetic()
    ranges = emission_line_ranges(wavelength, flux)
    assert len(ranges) == 1
    lo, hi = ranges[0]
    assert lo < 6578 - 18 and hi > 6578 + 18
    # fringes alone (no line) and anything redward of 8700 A are never taken for lines
    wavelength, flux, *_ = synthetic(line_peak=0.0)
    assert emission_line_ranges(wavelength, flux) == []
    wavelength, flux, *_ = synthetic(centre=9200.0)
    assert emission_line_ranges(wavelength, flux) == []


def test_masked_fringe_fit_leaves_the_line_alone():
    wavelength, flux, binned, maps, extracted, true_fringe = synthetic()
    near_line = (wavelength > 6540) & (wavelength < 6620)
    plain = fit_fringe_harmonic(binned, extracted, maps, nodes=NODES, mask=[])
    lines = emission_line_ranges(wavelength, flux)
    masked = fit_fringe_harmonic(binned, extracted, maps, nodes=NODES, mask=lines, bridge=lines)
    error_plain = np.max(np.abs(plain['fringe1d'][near_line] - true_fringe[near_line]))
    error_masked = np.max(np.abs(masked['fringe1d'][near_line] - true_fringe[near_line]))
    assert error_plain > 0.04
    assert error_masked < 0.5 * error_plain and error_masked < 0.03
    # away from the line the fringes are fitted exactly as well as without the mask
    red = (wavelength > 7700) & (wavelength < 8800)
    assert np.max(np.abs(masked['fringe1d'][red] - true_fringe[red])) <= \
        np.max(np.abs(plain['fringe1d'][red] - true_fringe[red])) + 0.002


def test_catalogue_ranges_follow_the_redshift():
    from banzai_floyds.utils.harmonic_fringe_utils import catalogue_line_ranges
    ranges = catalogue_line_ranges(0.0461)
    halpha = 6562.8 * 1.0461
    assert any(lo < halpha - 60 and hi > halpha + 60 for lo, hi in ranges)
    oi = 6300.3 * 1.0461
    assert any(lo < oi < hi for lo, hi in ranges)
    assert catalogue_line_ranges(None) == []


def test_target_redshift_matches_by_position(tmp_path):
    from types import SimpleNamespace
    from banzai_floyds.fringe import target_redshift
    path = tmp_path / 'redshifts.csv'
    path.write_text('name,ra_deg,dec_deg,redshift\n'
                    'Fairall 9,20.9408,-58.8058,0.046145\nNGC 4051,180.7901,44.5313,0.002336\n')
    assert target_redshift(SimpleNamespace(ra=20.9410, dec=-58.8060), str(path)) == 0.046145
    assert target_redshift(SimpleNamespace(ra=21.5, dec=-58.8), str(path)) is None
    assert target_redshift(SimpleNamespace(ra=20.94, dec=-58.8), None) is None


def test_weak_narrow_line_needs_the_catalogue_or_the_prior():
    # an [O I]-like line, 25 per cent above the continuum: below the strong-line threshold, so only the catalogue mask
    # (at the target's redshift) or the amplitude prior keep the fit from absorbing it
    from banzai_floyds.utils.harmonic_fringe_utils import catalogue_line_ranges
    wavelength, flux, binned, maps, extracted, true_fringe = synthetic(line_peak=0.25, line_sigma=7.0,
                                                                       centre=6300.3 * 1.0033)
    near = np.abs(wavelength - 6300.3 * 1.0033) < 15
    assert emission_line_ranges(wavelength, flux) == []
    plain = fit_fringe_harmonic(binned, extracted, maps, nodes=NODES, mask=[])
    lines = catalogue_line_ranges(0.0033)
    masked = fit_fringe_harmonic(binned, extracted, maps, nodes=NODES, mask=lines, bridge=lines)
    prior = fit_fringe_harmonic(binned, extracted, maps, nodes=NODES, mask=[], amplitude_prior=(7000.0, 0.03))
    err = {k: np.max(np.abs(f['fringe1d'][near] - true_fringe[near])) for k, f in
           (('plain', plain), ('masked', masked), ('prior', prior))}
    assert err['masked'] < err['plain'] and err['prior'] < err['plain']
    assert err['masked'] < 0.02 and err['prior'] < 0.03


def test_unreadable_redshift_table_loses_only_the_mask(tmp_path):
    from types import SimpleNamespace
    from banzai_floyds.fringe import target_redshift
    path = tmp_path / 'redshifts.csv'
    path.write_text('name,ra,dec\nFairall 9,20.94,-58.81\n')
    assert target_redshift(SimpleNamespace(ra=20.94, dec=-58.81), str(path)) is None
