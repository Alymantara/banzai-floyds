Relevant links:
https://www.eso.org/sci/observing/tools/standards/spectra/stanlis.html
https://ftp.eso.org/pub/usg/standards/ctiostan/
https://ftp.eso.org/pub/stecf/standards/okestan/

We prioritize the HST standards, followed by the X-Shooter standards, followed by the traditional CTIO observations.

To generate the standard files in the pipeline format, download them from the ESO ftp servers and run the following:

```
from astropy.io import fits, ascii
from astropy.table import Table


standards = [{'name': 'gd108', 'input_file': 'fgd108.dat', 'ra': 150.196859, 'dec': -7.558548},
             {'name': 'eg274', 'input_file': 'fEG274.dat', 'ra': 245.890989, 'dec': -39.229487},
             {'name': 'feige110', 'input_file': 'ffeige110.dat', 'ra': 349.99332558, 'dec': -5.16560011},
             {'name': 'feige34', 'input_file': 'ffeige34.dat', 'ra': 159.903066, 'dec': 43.102559},
             {'name': 'bdp284211', 'input_file': 'fbd28d4211.dat', 'ra': 327.795923, 'dec': 28.863988}]

for standard in standards:
    eso_data = ascii.read(standard['input_file'])
    # Xshooter adopted a different convention than the other HST standards so we have to 
    # scale that one differently
    if standard['name'] != 'eg274':
        scale = 1e-16
    else:
        scale = 1
    data = Table({'wavelength': eso_data['col1'], 'flux': eso_data['col2'] * scale})
    hdu_list = fits.HDUList([fits.PrimaryHDU(header=fits.Header({'RA': standard['ra'], 'DEC': standard['dec'], 
                                                                 'OBSTYPE': 'fluxstandard'})), 
                             fits.BinTableHDU(data)])
    hdu_list.writeto(f'{standard["name"]}.fits', overwrite=True)
```
Note that we use the same units as ESO: $\frac{ergs}{s \cdot cm^2 \cdot \unicode{x212B}}$.

I have currently omitted L745-46A as a standard because it was not available through ESO and appears to not have been calibrated
since 1984 (Baldwin & Stone). We should bootstrap this fluxed file based on standards observed on the same night with FLOYDS. LTT 3218 is a decent candidate to cross calibrate with. EG21 was reproduced in Hamuy 1994 but at very low resolution. The fluxes from Hamuy also do not look telluric corrected to me. We should probably use GD50 to bootstrap the EG21. Feige 67 will need to be bootstrapped from the HST CALSPEC spectrum of GD153. HZ44 will also need to be derived from its observations in CALSPEC + a model for minor extrapolation. Similarly for G191-B2B.

Calibration Source:
| Object | Source                                                    |
| ------ | --------------------------------------------------------- |
| GD108  | ftp://ftp.eso.org/pub/stecf/standards/hststan/fgd108.dat  |
| EG274  | ftp://ftp.eso.org/pub/stecf/standards/Xshooter/fEG274.dat |
| FEIGE110 | ftp://ftp.eso.org/pub/stecf/standards/hststan/ffeige110.dat |
| FEIGE34 | ftp://ftp.eso.org/pub/stecf/standards/hststan/ffeige110.dat |
| BD+28-4211 | ftp://ftp.eso.org/pub/stecf/standards/hststan/fbd28d4211.dat |
| FEIGE67 | ftp://ftp.eso.org/pub/stecf/standards/okestan/ffeige67.dat (Oke 1990, 3200-9200 A; flux x 1e-16; extended to 11000 A with a power law fitted to 7500-9200 A, header EXTRAP/EXTRAPSL) |
| GD153 | ftp://ftp.eso.org/pub/stecf/standards/Xshooter/fGD153.dat (X-shooter convention, flux x 1) |

FEIGE67 and GD153 positions are the LCO catalogue positions (CAT-RA/CAT-DEC of the FLOYDS frames); GD153 is ~5" from
its J2000 position because of its proper motion.

Added 19 Nov 2026 (AVA, so that the standards most often paired with AGN spectra can be used: GD 71, HZ 44,
Feige 66, CD-32 9927 and G191-B2B pair with about 40 % of the AVA FLOYDS science spectra). Positions are the LCO
catalogue positions (CAT-RA/CAT-DEC of a FLOYDS frame of each star); the source is in the header keyword SOURCE.

| Object | Source |
| ------ | ------ |
| GD71 | ftp://ftp.eso.org/pub/stecf/standards/Xshooter/fGD71.dat (X-shooter convention, flux x 1) |
| HZ44 | ftp://ftp.eso.org/pub/stecf/standards/hststan/fhz44.dat (flux x 1e-16) |
| G191-B2B | ftp://ftp.eso.org/pub/stecf/standards/hststan/fg191b2b.dat (flux x 1e-16) |
| FEIGE66 | ftp://ftp.eso.org/pub/stecf/standards/okestan/ffeige66.dat (Oke 1990, 3200-9200 A; flux x 1e-16; extended to 11000 A with a power law fitted to 7500-9200 A, header EXTRAP/EXTRAPSL) |
| CD-32 9927 | ftp://ftp.eso.org/pub/stecf/standards/ctiostan/fcd32d9927.dat (Hamuy 1994, 50 A bins, 3300-10200 A; flux x 1e-16; extended to 11000 A the same way) |

Not added: L745-46A (no fluxed spectrum at ESO), EG21 (only the low-resolution Hamuy spectrum; see above),
LTT 3218 / LTT 7987 (the FLOYDS frames have no catalogue position and LTT 3218 moves about 1"/yr).


Replaced 3 Dec 2026 (AVA): the ESO 'hststan' spectra of Feige 110, HZ 44, Feige 34 and G 191-B2B are blurrier than
FLOYDS at the stars' own lines, which the sensitivity then absorbed (up to 11 per cent at H-beta). They are now the
HST CALSPEC STIS spectra (Bohlin et al. 2020; https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec/)
with a `fwhm` column (their resolution, A): feige110_stisnic_008, hz44_stis_006, feige34_stis_006,
g191b2b_stiswfcnic_004. The previous files are in `superseded/` (used by `banzai_floyds_recalibrate`).

Each file may carry the header keyword MASKLINE: stellar lines that its reference does not reproduce at the FLOYDS
resolution, as 'wavelength/half-width' (A), left out of the sensitivity fit. Set from the line strength FLOYDS sees
relative to the reference (>= 1.05; validation on the AVA VM standards 2016-2026): Feige 110, HZ 44, Feige 34,
BD+28 4211 (its CALSPEC spectrum is 13 A FWHM at H-beta), Feige 66, Feige 67 and GD 108. `scripts/make_standard_references.py`
rebuilds the files. EG 274, GD 71, GD 153 (X-shooter) reproduce FLOYDS to within 3 per cent and are unchanged.
