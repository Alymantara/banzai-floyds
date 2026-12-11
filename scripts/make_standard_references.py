"""Rebuild the flux-standard references whose stellar lines FLOYDS does not reproduce (AVA B-number in CHANGES.md).

1. Feige 110, HZ 44, Feige 34 and G 191-B2B: replace the ESO 'hststan' spectra (whose Balmer and He II lines are too
   shallow at the FLOYDS resolution, so the sensitivity absorbed them as 3-11 per cent bumps) with the HST CALSPEC STIS
   spectra, keeping their resolution in a 'fwhm' column (A). The pipeline then smooths a reference only by the
   difference in quadrature between FLOYDS and the reference.
2. Every star: the lines its best reference still does not reproduce (validated against the FLOYDS standards of the
   AVA VM, 2016-2026: the line strength FLOYDS sees over the reference's is 1.05 or more; for the ESO/Oke spectra,
   whose resolution is unknown, also H8 and H-epsilon) are listed in the header keyword MASKLINE as
   'wavelength/half-width' pairs (A). FluxSensitivity leaves them out of the fit and the spline bridges them.

usage: python scripts/make_standard_references.py <dir with the CALSPEC fits files>
(feige110_stisnic_008, hz44_stis_006, feige34_stis_006, g191b2b_stiswfcnic_004 from
https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec/)
"""
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
STANDARDS = os.path.join(HERE, '..', 'banzai_floyds', 'data', 'standards')
CALSPEC = {'feige110': 'feige110_stisnic_008', 'hz44': 'hz44_stis_006', 'feige34': 'feige34_stis_006',
           'g191b2b': 'g191b2b_stiswfcnic_004'}
H8, HEPS, HDELTA, HGAMMA, HBETA, HEII = (3889.0, 12), (3970.1, 12), (4101.7, 20), (4340.5, 20), (4861.3, 20), \
    (4685.7, 12)
MASKS = {'feige110': [H8, HEPS, HDELTA, HGAMMA, HBETA],    # CALSPEC: 1.06 / 1.08 / 1.05 (Hd / Hg / Hb)
         'hz44': [HDELTA, HGAMMA, HEII],                  # CALSPEC: 1.10 / 1.07 / He II 1.11
         'feige34': [HGAMMA, HBETA, HEII],                # CALSPEC: 1.09 / 1.06 / He II 1.22
         'g191b2b': [],                                   # CALSPEC: 1.04 at Hd, Hg, Hb
         'bdp284211': [H8, HEPS, HDELTA, HBETA],          # ESO and CALSPEC (13 A at Hb) both: Hd 1.34, Hb 1.7
         'feige66': [H8, HEPS, HDELTA, HGAMMA, HBETA],    # Oke 1990: 1.16 / 1.09 / 1.71
         'feige67': [H8, HEPS, HDELTA, HGAMMA, HBETA],    # Oke 1990: 1.41 / 1.36 / 2.35
         'gd108': [H8, HEPS, HDELTA, HGAMMA, HBETA]}      # ESO hststan: 1.12 / 1.11 / 1.37


def mask_keyword(lines):
    return ' '.join(f'{w:.1f}/{h:.0f}' for w, h in lines)


def main(calspec_dir):
    for name, lines in MASKS.items():
        path = os.path.join(STANDARDS, f'{name}.fits')
        primary = fits.getheader(path, 0)
        if name in CALSPEC:
            source = CALSPEC[name]
            t = Table(fits.getdata(os.path.join(calspec_dir, source + '.fits'), 1))
            w = np.asarray(t['WAVELENGTH'], float)
            keep = (w > 3000) & (w < 11000)
            fwhm = np.asarray(t['FWHM'], float)[keep]
            # STIS low-dispersion spectra: G430L 5.5 A FWHM, G750L 9.8 A (some files leave the column at 0)
            fwhm = np.where(fwhm > 0, fwhm, np.where(w[keep] < 5700, 5.5, 9.8))
            data = Table({'wavelength': w[keep], 'flux': np.asarray(t['FLUX'], float)[keep], 'fwhm': fwhm})
            primary['SOURCE'] = (f'HST CALSPEC {source} (Bohlin et al. 2020)', 'reference spectrum')
            for key in ('EXTRAP', 'EXTRAPSL'):
                primary.remove(key, ignore_missing=True)
        else:
            data = Table(fits.getdata(path, 1))
        primary['MASKLINE'] = (mask_keyword(lines), 'lines left out of the sensitivity fit: A/half-width')
        primary['MASKNOTE'] = ('FLOYDS line strength >= 1.05 x reference', 'AVA 2026-12-03')
        fits.HDUList([fits.PrimaryHDU(header=primary), fits.BinTableHDU(data)]).writeto(path, overwrite=True)
        print(f'{name:10s} {"CALSPEC " + CALSPEC[name] if name in CALSPEC else "unchanged data":32s} '
              f'MASKLINE {primary["MASKLINE"] or "-"}')


if __name__ == '__main__':
    main(sys.argv[1])
