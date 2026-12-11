"""Recalibrate FLOYDS products already reduced, after a change of the flux-standard references (AVA, Dec 2026).

The flux calibration of a product is its counts times an ensemble sensitivity: the median of the grey-normalised
sensitivities of the FLUX_ENSEMBLE_N = 9 standards of the same camera nearest in time within +-90 d (FluxCalibrator).
When a standard's reference changes, only its sensitivity changes, so a product can be recalibrated exactly without
reducing it again:

1. each standard's sensitivity is refitted from its own extracted counts twice, with the reference it was reduced
   with and with the current one (data/standards, including the MASKLINE line masks), and its stored sensitivity is
   multiplied by the ratio of the two refits (approximations shared by both refits, such as the telluric model and
   the line spread, cancel);
2. each science product's ensemble is rebuilt from the same 9 standards with the old and with the new
   sensitivities, and its fluxes and errors are multiplied by new / old. If the rebuilt old ensemble does not
   reproduce the stored one to 0.5 per cent (standards missing from the folders given), the product is reported.

Standards are recalibrated with their own new sensitivity, and their sensitivity quality keywords (L1QSNLN, L1QSNRD)
and flags are recomputed. New products are written to a separate folder with the same names; the header records the
change (L1SNSFIX, L1SNSFAC). The telluric transmission of the products is kept as it was: it is measured inside the
absorption bands relative to the standard's own continuum there, which a change of reference moves by well under a
per cent.

With --fringe, the harmonic fringe correction of each science product is also redone with the current fit
(banzai_floyds.fringe.harmonic_fringe_1d: the target's emission lines masked at its redshift from --redshifts, and
the amplitude prior blueward of 7000 A), from the product's -2d (BINNED2D, ORDERS, WAVELENGTH, next to the -1d), the
lamp pattern named in its header (L1IDFRNG, found under --fringe-roots; with its FRINGE_RESIDUAL template when the
product used one) and its own telluric transmission. Counts, fluxes and errors of the red order are multiplied by
old / new correction and the new correction is stored. Standards keep their fringe correction (no emission lines;
the prior changes it by ~0.2 per cent).

usage:
    banzai_floyds_recalibrate --standards <processed root> [...] --products <glob> [...] --out <dir> [--dry-run]
                              [--fringe --fringe-roots <dir> [...] --redshifts <csv>]
"""
import argparse
import datetime
import glob
import importlib.resources
import os

import numpy as np
from astropy.io import fits
from astropy.table import Table

from banzai_floyds import settings
from banzai_floyds.fringe import harmonic_fringe_1d, target_redshift
from banzai_floyds.frames import header_coordinate, RA_KEYWORDS, DEC_KEYWORDS
from banzai_floyds.quality import update_meta
from banzai_floyds.utils.flux_utils import (airmass_extinction, ensemble_sensitivity, evaluate_sensitivity,
                                            fit_sensitivity, line_imprint, red_runaway, reference_line_mask,
                                            reference_smoothing_sigma, standard_at_resolution)

STANDARDS_DIR = os.path.join(importlib.resources.files('banzai_floyds'), 'data', 'standards')
SITES = {'coj': 1116.0, 'ogg': 3055.0}
# FLOYDS line-spread sigma (A) used by both refits: blue order ~2 px x 1.7 A, red ~2 px x 3.5 A
SIGMA = {2: 3.0, 1: 7.0}
RECALIBRATION_VERSION = 'refs-2026-12'


def _star_key(name):
    name = str(name).replace(' ', '').replace('-', '').replace('+', '').lower()
    return {'eggr274': 'eg274', 'bd284211': 'bdp284211'}.get(name, name)


def references():
    """{star: (old reference table, new reference table)} for every star whose reference or mask changed."""
    pairs = {}
    for path in glob.glob(os.path.join(STANDARDS_DIR, '*.fits')):
        star = os.path.splitext(os.path.basename(path))[0]
        new = Table(fits.getdata(path, 1))
        header = fits.getheader(path, 0)
        new.meta.update({k: header[k] for k in ('MASKLINE', 'SOURCE') if k in header})
        old_path = os.path.join(STANDARDS_DIR, 'superseded', f'{star}.fits')
        old = Table(fits.getdata(old_path, 1)) if os.path.exists(old_path) else Table(fits.getdata(path, 1))
        if os.path.exists(old_path) or new.meta.get('MASKLINE'):
            pairs[star] = (old, new)
    return pairs


def _refit_log_s(product, order, reference):
    """ln S of a standard refitted from its extracted counts with `reference`, at its extracted wavelengths."""
    header = fits.getheader(product)
    t = Table(fits.getdata(product, 'EXTRACTED'))
    t = t[t['order'] == order]
    t.sort('wavelength')
    w = np.asarray(t['wavelength'], float)
    counts = np.asarray(t['fluxraw_optimal'], float) / header['EXPTIME']
    errors = np.asarray(t['fluxrawerr_optimal'], float) / header['EXPTIME']
    sigma = reference_smoothing_sigma(reference, SIGMA[order], w.min(), w.max())
    expected = standard_at_resolution(w, np.asarray(reference['wavelength'], float),
                                      np.asarray(reference['flux'], float), sigma)
    expected *= airmass_extinction(w, SITES.get(str(header.get('SITEID', '')).strip(), 2000.0), header['AIRMASS'])
    use = (t['mask'] == 0) & np.isfinite(counts) & (counts > 0) & np.isfinite(expected) & (expected > 0)
    use &= reference_line_mask(w, reference)
    spline = fit_sensitivity(w[use], counts[use], errors[use], expected[use], 20.0, 600.0, 6500.0)
    return w, np.log(evaluate_sensitivity(spline, w))


def new_standard_sensitivity(product, old_reference, new_reference):
    """The stored SENSITIVITY table of a standard, times exp(refit with the new reference - refit with the old)."""
    table = Table(fits.getdata(product, 'SENSITIVITY'))
    out = table.copy()
    for order in (1, 2):
        sel = np.asarray(table['order']) == order
        w0, old = _refit_log_s(product, order, old_reference)
        w1, new = _refit_log_s(product, order, new_reference)
        ratio = np.exp(np.interp(np.asarray(table['wavelength'], float)[sel], w0, new - old))
        out['sensitivity'][sel] = np.asarray(table['sensitivity'], float)[sel] * ratio
    return out


def _on(table, order, wavelength):
    t = table[np.asarray(table['order']) == order]
    idx = np.argsort(t['wavelength'])
    return np.interp(wavelength, np.asarray(t['wavelength'], float)[idx], np.asarray(t['sensitivity'], float)[idx])


def _camera_and_date(header):
    return (str(header.get('SITEID', '')).strip(), str(header.get('INSTRUME', '')).strip(),
            datetime.datetime.fromisoformat(str(header['DATE-OBS'])))


def index_fringe_patterns(roots):
    """{file name: path} of every lamp pattern (phase masters and processed lamp flats) under `roots`."""
    found = {}
    for root in roots:
        for pattern in ('*fringe-phase-master*.fits*', '*-w91.fits*'):
            for path in glob.glob(os.path.join(root, '**', pattern), recursive=True):
                found.setdefault(os.path.basename(path), path)
    return found


def redo_fringe(product, patterns, redshift_table):
    """The new fringe correction of a science product (array on the EXTRACTED rows) and what it masked, or
    (None, reason)."""
    from types import SimpleNamespace
    header = fits.getheader(product)
    path_2d = product.replace('-1d', '-2d')
    pattern = patterns.get(str(header.get('L1IDFRNG', '')))
    if str(header.get('L1FRGMET', '')) != 'harmonic':
        return None, 'not a harmonic fringe correction'
    if not os.path.exists(path_2d):
        return None, 'no -2d next to the product'
    if pattern is None:
        return None, f'lamp pattern {header.get("L1IDFRNG")} not found'
    with fits.open(path_2d) as two_d:
        if 'BINNED2D' not in two_d:
            return None, 'the -2d has no BINNED2D'
        binned = Table(two_d['BINNED2D'].data)
        orders, wavelengths = two_d['ORDERS'].data, two_d['WAVELENGTH'].data
    with fits.open(pattern) as lamp:
        fringe = lamp['FRINGE'].data
        template = None
        if header.get('L1FRGTPL') and 'FRINGE_RESIDUAL' in lamp:
            table = lamp['FRINGE_RESIDUAL'].data
            template = np.asarray(table['x'], float), np.asarray(table['residual'], float)
    with fits.open(product) as hdul:
        extracted = Table(hdul['EXTRACTED'].data)
        telluric = Table(hdul['TELLURIC'].data) if 'TELLURIC' in hdul else None
    stored = np.asarray(extracted['fringe_correction'], float)
    for key in ('fluxraw_optimal', 'fluxrawerr_optimal', 'fluxraw_unweighted', 'fluxrawerr_unweighted'):
        if key in extracted.colnames:
            extracted[key] = np.asarray(extracted[key], float) * stored
    position = SimpleNamespace(ra=header_coordinate(header, RA_KEYWORDS), dec=header_coordinate(header, DEC_KEYWORDS))
    redshift = target_redshift(position, redshift_table)
    result = harmonic_fringe_1d(binned, extracted, fringe, orders, wavelengths, settings, telluric=telluric,
                                redshift=redshift, residual_template=template)
    if result is None:
        return None, 'fringe fit failed'
    new = 1.0 + result['fringe1d']
    new[np.asarray(extracted['order']) != 1] = 1.0
    return new, {'lines': result['lines'], 'redshift': redshift, 'prior': result['prior']}


def collect_standards(roots):
    """Every standard -1d product under `roots` (a product is a standard if its star has a reference)."""
    known = {os.path.splitext(os.path.basename(p))[0] for p in glob.glob(os.path.join(STANDARDS_DIR, '*.fits'))}
    standards = {}
    for root in roots:
        for path in glob.glob(os.path.join(root, '**', '*-1d.fits*'), recursive=True):
            if _star_key(fits.getheader(path).get('OBJECT')) in known:
                standards[os.path.basename(path)] = path
    return standards


def recalibrate(standard_roots, product_patterns, out_dir, dry_run=False, days=90.0, n_nearest=9, log=print,
                fringe=False, fringe_roots=(), redshift_table=None):
    pairs = references()
    patterns = index_fringe_patterns(fringe_roots) if fringe else {}
    standards = collect_standards(standard_roots)
    info, old_tables, new_tables = {}, {}, {}
    for name, path in standards.items():
        header = fits.getheader(path)
        info[name] = _camera_and_date(header)
        old_tables[name] = Table(fits.getdata(path, 'SENSITIVITY'))
        star = _star_key(header.get('OBJECT'))
        new_tables[name] = new_standard_sensitivity(path, *pairs[star]) if star in pairs else old_tables[name]
    log(f'{len(standards)} standards; references changed for: {", ".join(sorted(pairs))}')
    products = sorted({p for pattern in product_patterns for p in glob.glob(pattern, recursive=True)})
    report = []
    for path in products:
        name = os.path.basename(path)
        header = fits.getheader(path)
        stored = Table(fits.getdata(path, 'SENSITIVITY'))
        if name in standards:
            new = new_tables[name]
            old = stored
            note = 'standard'
        else:
            site, camera, date = _camera_and_date(header)
            nearby = [k for k, (s, c, d) in info.items() if s == site and c == camera
                      and abs((d - date).total_seconds()) <= days * 86400]
            nearby = sorted(nearby, key=lambda k: abs((info[k][2] - date).total_seconds()))[:n_nearest]
            rebuilt, _ = ensemble_sensitivity([old_tables[k] for k in nearby])
            new, _ = ensemble_sensitivity([new_tables[k] for k in nearby])
            if rebuilt is None or new is None:
                report.append((name, np.nan, np.nan, 'too few standards: unchanged'))
                continue
            # the factor is always new / old rebuilt from the same standards on the same grids; the check that the
            # rebuilt old ensemble reproduces the stored one avoids the water band (9200-9800 A), where ln S falls
            # by ~13 and interpolating between the standards' grids alone differs by tens of per cent
            w = np.asarray(stored['wavelength'], float)
            order_of = np.asarray(stored['order'])
            check = (w > 3500) & (w < 9000)
            mismatch = {o: float(np.nanmax(np.abs(_on(rebuilt, o, w[(order_of == o) & check])
                                                   / np.asarray(stored['sensitivity'], float)[(order_of == o) & check]
                                                   - 1))) for o in (1, 2)}
            old = rebuilt
            # the red order of a product reduced before its standards were last re-reduced (residual fringe
            # templates) differs from the rebuilt one; the factor, new / old rebuilt, is unaffected
            note = ', '.join(f'{label} {"reproduced" if mismatch[o] < 0.005 else f"differs {100 * mismatch[o]:.1f} %"}'
                             for o, label in ((2, 'blue'), (1, 'red')))
        t = Table(fits.getdata(path, 'EXTRACTED'))
        factor = np.ones(len(t))
        for order in (1, 2):
            sel = np.asarray(t['order']) == order
            w = np.asarray(t['wavelength'], float)[sel]
            factor[sel] = _on(new, order, w) / _on(old, order, w)
        blue = (np.asarray(t['order']) == 2) & (np.abs(np.asarray(t['wavelength'], float) - 4861.3) < 6)
        at_hbeta = 100 * (float(np.median(factor[blue])) / float(np.median(factor)) - 1) if blue.any() else np.nan
        new_fringe, fringe_info = None, None
        if fringe and name not in standards:
            new_fringe, fringe_info = redo_fringe(path, patterns, redshift_table)
            if new_fringe is None:
                note += f'; fringe kept ({fringe_info})'
            else:
                change = np.asarray(t['fringe_correction'], float) / new_fringe
                wave = np.asarray(t['wavelength'], float)
                red = (np.asarray(t['order']) == 1) & (wave > 6000) & (wave < 9000)
                stored_bad = (np.asarray(t['order']) == 1) & ~(np.asarray(t['fringe_correction'], float) > 1e-3)
                note += f'; fringe redone, largest change 6000-9000 A {100 * np.nanmax(np.abs(change[red] - 1)):.0f} %'
                if stored_bad.any():
                    note += f' ({stored_bad.sum()} red bins had a zero stored correction: left NaN)'
        report.append((name, float(np.median(factor)), at_hbeta, note))
        if dry_run:
            continue
        with fits.open(path) as hdul:
            extracted = Table(hdul['EXTRACTED'].data)
            for column in ('flux_optimal', 'fluxerror_optimal', 'flux_unweighted', 'fluxerror_unweighted', 'flux',
                           'fluxerror'):
                if column in extracted.colnames:
                    extracted[column] = np.asarray(extracted[column], float) * factor
            if new_fringe is not None:
                # counts, fluxes and errors: old / new fringe correction (1 in the blue order)
                old_fringe = np.asarray(extracted['fringe_correction'], float)
                # where the stored correction was zero (the 9300-9700 A water band of some products) the counts
                # cannot be recovered: NaN, not inf or 0
                change = np.where(old_fringe > 1e-3, old_fringe / new_fringe, np.nan)
                for column in ('fluxraw_optimal', 'fluxrawerr_optimal', 'fluxraw_unweighted', 'fluxrawerr_unweighted',
                               'flux_optimal', 'fluxerror_optimal', 'flux_unweighted', 'fluxerror_unweighted'):
                    if column in extracted.colnames:
                        extracted[column] = np.asarray(extracted[column], float) * change
                extracted['fringe_correction'] = new_fringe
            hdul['EXTRACTED'] = fits.BinTableHDU(extracted, header=hdul['EXTRACTED'].header, name='EXTRACTED')
            sens = Table(new)
            if name not in standards:
                # keep the stored sensitivity's level and grid: stored x (new / old)
                sens = stored.copy()
                for order in (1, 2):
                    sel = np.asarray(sens['order']) == order
                    w = np.asarray(sens['wavelength'], float)[sel]
                    sens['sensitivity'][sel] = (np.asarray(stored['sensitivity'], float)[sel] * _on(new, order, w)
                                                / _on(old, order, w))
            hdul['SENSITIVITY'] = fits.BinTableHDU(sens, header=hdul['SENSITIVITY'].header, name='SENSITIVITY')
            primary = hdul[0].header
            if name in standards:
                blue, red = np.asarray(sens['order']) == 2, np.asarray(sens['order']) == 1
                wave, values = np.asarray(sens['wavelength'], float), np.asarray(sens['sensitivity'], float)
                runaway = red_runaway(wave[red], values[red])
                update_meta(primary, {'L1QSNLN': (round(line_imprint(wave[blue], values[blue]), 2),
                                                  'Sensitivity feature at stellar lines (per cent)'),
                                      'L1QSNRD': (round(runaway, 3) if np.isfinite(runaway) else -1.0,
                                                  'Red-order sensitivity departure from smooth (ln)')})
            if new_fringe is not None:
                lines, redshift, prior = fringe_info['lines'], fringe_info['redshift'], fringe_info['prior']
                primary['L1FRGEML'] = (' '.join(f'{lo:.0f}-{hi:.0f}' for lo, hi in lines)[:60] or 'none',
                                       'Emission lines left out of the fringe fit (A)')
                primary['L1FRGZ'] = (round(redshift, 5) if redshift is not None else -1.0,
                                     'Redshift of the lines masked in the fringe fit (-1: none)')
                primary['L1FRGPRI'] = (f'{prior[1]:.3f} <= {prior[0]:.0f} A' if prior else 'none',
                                       'Fringe amplitude prior (ln T sigma, nodes)')
                primary['L1FRGFIX'] = (RECALIBRATION_VERSION, 'Fringe correction redone (emission lines, prior)')
            primary['L1SNSFIX'] = (RECALIBRATION_VERSION, 'Recalibrated for new standard references')
            primary['L1SNSFAC'] = (round(float(np.median(factor)), 5), 'Median flux factor of the recalibration')
            os.makedirs(out_dir, exist_ok=True)
            hdul.writeto(os.path.join(out_dir, name), overwrite=True)
    for name, median, hbeta, note in report:
        log(f'{name}: median factor {median:.4f}, at observed Hbeta {hbeta:+.1f} % relative ({note})')
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--standards', nargs='+', required=True, help='processed roots holding the standard -1d')
    parser.add_argument('--products', nargs='+', required=True, help='glob(s) of the -1d products to recalibrate')
    parser.add_argument('--out', required=True, help='folder for the recalibrated products')
    parser.add_argument('--dry-run', action='store_true', help='report the changes only')
    parser.add_argument('--fringe', action='store_true', help='also redo the harmonic fringe correction')
    parser.add_argument('--fringe-roots', nargs='*', default=[], help='folders holding the lamp patterns')
    parser.add_argument('--redshifts', help='csv of target redshifts (scripts/make_redshift_table.py)')
    args = parser.parse_args(argv)
    recalibrate(args.standards, args.products, args.out, dry_run=args.dry_run, fringe=args.fringe,
                fringe_roots=args.fringe_roots, redshift_table=args.redshifts)


if __name__ == '__main__':
    main()
