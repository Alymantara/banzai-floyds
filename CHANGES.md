Versions
========

rm-improvements (unreleased; fork Alymantara/banzai-floyds)
------------------------------------------------------------

Improved reduction for reverberation mapping (see docs/INSTALL_RM.md; all on by default):

- Flux-standard references (AVA, Dec 2026). Most references were blurrier than FLOYDS at the stars' own lines, so
  the sensitivity absorbed the missing line depth: every spectrum calibrated with Feige 110 had +7.5 per cent at
  observed H-beta and +4 at He II 4686, H-gamma and H-delta (HZ 44 +6.7, Feige 66 +8.2, GD 108 +10.9, BD+28 4211
  +4.5). Validated against the FLOYDS standards of the AVA VM (2016-2026, docs in work/standards_reference_table.md):
  Feige 110, HZ 44, Feige 34 and G 191-B2B now use the HST CALSPEC STIS spectra (Bohlin et al. 2020) with their
  resolution in a `fwhm` column, and are smoothed only by the difference in quadrature (`reference_smoothing_sigma`);
  the lines no reference reproduces (FLOYDS line strength >= 1.05 x reference) are listed per star in the header
  keyword MASKLINE and left out of the fit, bridged by the 20 A spline, which still follows the instrument's 50-150 A
  features (`reference_line_mask`). `scripts/make_standard_references.py` rebuilds the files; the superseded ones are
  kept in `data/standards/superseded/`. On the 2026 Fairall 9 spectra the step at observed H-beta between the EG 274
  and the Feige 110 periods falls from -7.6 to -1.4 per cent (He II, H-gamma, H-delta within 1 per cent).
- New quality keywords for standards: `L1QSNLN` (feature of the sensitivity at the stellar lines; flag SENSLINE
  above 4 per cent) and `L1QSNRD` (red-order sensitivity departing from a smooth curve; flag SENSRED above 0.5),
  plus `L1SNSREF` and `L1SNSMSK`.
- Harmonic fringe fit and emission lines (AVA, Dec 2026). Through its 150 A high-pass the fit took AGN emission
  lines for fringes, chiefly blueward of 7000 A where the real fringes are 1-3 per cent and the lamp phase is noisy:
  NGC 4051 H-alpha was split into two peaks in 39 of 121 spectra, and on 25 AGN spectra of 2017-2026 (both 2 m) the
  narrow lines lost a median 19 per cent of their equivalent width ([O I], [S II], [Fe VII] of Fairall 9 25 per cent).
  The fit now leaves out, and bridges in the high-pass, (a) strong lines found in the spectrum (6100-7000 A, 30 per
  cent above a 300 A median, 5 sigma, two adjacent unmasked bins; `emission_line_ranges`) and (b) the AGN line
  catalogue at the target's redshift blueward of 7500 A (`catalogue_line_ranges`; redshifts from the csv named by
  the environment variable `BANZAI_FLOYDS_REDSHIFTS`, matched within 30 arcsec, `scripts/make_redshift_table.py`
  writes it from ava.db), and puts a 2 per cent Gaussian prior on the fringe amplitude of the nodes at or blueward
  of 7000 A (`FRINGE_AMPLITUDE_PRIOR`). On the 25 AGN: narrow lines -1.5 per cent, H-alpha profile changes 1.4 per
  cent (84th percentile, from 22); fringe residual 7750-8900 A unchanged (AGN 3.3, standards 1.6 per cent), and
  between the lines at 6300-7000 A 1.96 per cent (2.2 before). Keywords `L1FRGEML`, `L1FRGZ`, `L1FRGPRI`. The fit
  itself is `fringe.harmonic_fringe_1d`, shared by the stage and the recalibration tool.
- `banzai_floyds_recalibrate --fringe` redoes the harmonic fringe correction of science products already reduced,
  from their `-2d` (BINNED2D, ORDERS, WAVELENGTH) and their lamp pattern; red bins whose stored correction was zero
  (the 9300-9700 A water band of some products, where the flux was off by up to 10^30) become NaN.
- `banzai_floyds_recalibrate` (`banzai_floyds/recalibrate.py`): recalibrates products already reduced after a change
  of references, without reducing again: each standard's stored sensitivity is scaled by the ratio of its refits
  with the new and the old reference, and each product's stored counts are calibrated again with the ensemble the
  pipeline would build today (9 nearest good standards from `--db`, new sensitivities) and its stored telluric
  model, which reproduces the stored fluxes to machine precision with the old ensemble. Products reduced before all
  their standards existed (L1FLXNST below 9) change level as well as shape (`--dry-run` reports the changes).

- A science frame or standard with no master lamp flat of its own slit width takes the nearest master of another
  slit for the fringe phase (warning, header L1FRSLIT); lamp flats still use their own slit only. COJ en05 has no
  clean 6" lamp flat (they reach the ADC ceiling and SaturatedOrdersTest rejects them), so the 6" en05 standard
  of 20171208 got no flat, no standard was made, and en05 science of Dec 2017 - Jan 2018 failed with "Master
  STANDARD does not exist".
- Arcs with an unphysical wavelength solution (wavelength not increasing along an order, or a dispersion more than
  a factor 2 from nominal) are marked bad when made and refused when loaded (the frame is skipped, an arc fits
  without the warm start). The sky fit skips an order with a non-positive dispersion, and `adaptive_knots` raises
  on one: before, a red order of 2618-2662 A with a negative dispersion sent the knot loop backwards forever,
  hours and gigabytes per frame on the VM (AVA B100).

- Harmonic fringe model fitted to each extracted spectrum (`HarmonicFringeCorrector`, `FRINGE_METHOD='harmonic'`),
  with the phase from a lamp-flat master per slit and window, fitted jointly with a telluric template (non-negative
  depths), nodes every 200 A from 6200 A, and a static residual fringe template per slit measured on the standards.
  No 2-d division by the lamp flat.
- Physical object-trace model: offset + atmospheric differential refraction along the slit + instrumental template
  + penalised correction (`PROFILE_TRACE_MODEL='adr'`; templates and priors for COJ and OGG).
- Hg 4916 and Ar 6416, 6677, 6753, 6767 added to the used arc lines (strengths measured on 158 arcs).
- Feige 67 (Oke 1990, extended beyond 9200 A with a fitted power law) and GD 153 (ESO X-shooter) added to the flux
  standards.
- `banzai_floyds_offline skyflats` accepts archive-processed sky flats (`-f91` with `ORDER_COEFFS`).
- The order solutions of all 31 sky flats in `data/orders/skyflats.dat` ship with the package
  (`data/orders/skyflats/`, images zeroed, 5 MB) and `setup-db` registers them, so an installation needs no sky-flat
  download. `banzai_floyds_offline fetch-skyflats` downloads the listed raw frames from the LCO archive, and
  `scripts/pack_skyflats.py` rebuilds the shipped copies.
- Telluric transmission applied only inside the absorption bands (1 % depth limits), from the median of the nine
  nearest standards scaled to the airmass; the O2 A band is flagged in science spectra (mask bit 2).
- Ensemble flux calibration: median of the grey-normalised sensitivities of the nine nearest standards, grey level
  from the clearest of them.
- Object wavelength zero point from the telluric bands (`ObjectWavelengthCorrector`).
- Sky spline: a sky line must also exceed the continuum by 5 robust standard deviations of the first pass
  (`adaptive_knots`, `line_sigma`). With little sky beside a wide object (bright moon, poor seeing) noise passed
  the 15 % contrast test, every pixel got a knot and the extracted flux scattered 3-4 times its errors.
- Cosmic rays: LA Cosmic is given a smooth object model (sky-subtracted frame median-filtered over 7 px along the
  dispersion, within the orders) besides the sky, so the core of a bright star in good seeing is no longer flagged
  (up to 46 % of it was, for BD+28 4211 at OGG) and the Halpha of NGC 4151 is flagged far less (67 -> 15 pixels in
  the worst frame). A model from the fitted continuum profile was tried and rejected: it flagged the resolved
  [O III] of NGC 4151.
- Cosmic rays, same visit (`visit_cosmics.SameVisitCosmicRays`, after LA Cosmic): the other exposure of the visit
  (same MOLUID and type, within 1 h) is reduced up to LA Cosmic, aligned along the slit, scaled, shifted along the
  dispersion and matched by a kernel along the slit, and compared pixel by pixel. LA groups the partner shows to be
  real structure are unflagged, confirmed groups are trimmed to their significant pixels, compact strong hits LA
  Cosmic missed are added, and where the two cannot be matched (extended differences, order edges, pixels masked in
  the partner) LA Cosmic stands. On the trace a pixel flagged in both exposures is judged against the partner's own
  value (the same line peak flagged twice); off the trace it stays flagged (warm pixels). Frames without a partner
  (standards) keep LA Cosmic with the object model. Header: L1CRMETH, L1CRPART, L1CRNLA, L1CRKEEP, L1CRDROP,
  L1CRUNCH, L1CRADD, L1CRNPX, L1CRMISM, L1CRSHAR, L1CRDX1/2. The dispersion offset is accepted only where the
  normalised cross correlation peaks above 0.5 (the faint blue order of Fairall 9 has no features and gave spurious
  offsets of up to 3.4 px), and no group is added within 6 px of the ends of an order along the dispersion.
- Gaia lookup (isolated-star test for the profile wings) tries the VizieR mirrors in turn (CDS, then Harvard) before
  the ESA archive; with CDS down the standards were treated as non-stars.
- Arc reduction 21-35 % faster (median 29 % on 12 random arcs at both sites): the line fits along the slit get
  the derivatives of the Gauss-Hermite line model in closed form instead of finite differences, and the Hermite
  polynomials are written out with their normalisation computed once (a factorial was recomputed 1.5 million times
  per arc). Same lines used, same fit scatter; the wavelength solutions agree to 0.04 A (0.19 A at the extrapolated
  end of one order).
- Extraction: bins where cosmic-ray flags removed more than half of the profile weight are masked (EXTRACTED mask
  bit 4, column `cr_masked_weight`) instead of being scaled up from the rest of the bin, which made a clipped
  Halpha 2.6 times too bright.
- Quality keywords (L1Q*) in the science and standard products, a flag bitmask, and `banzai_floyds_qc` to add them
  to products already reduced and write them all to a table (docs/QC_KEYWORDS.md). Standards get their light
  relative to the ensemble of the other standards, science frames the distance to the standards used.
- New commands: `banzai_floyds_offline` (local database, sky flats, offline reduction in the right order),
  `banzai_floyds_make_phase_master`, `banzai_floyds_make_residual_template`, `banzai_floyds_correct_wavelengths`.
- Diagnostics and archive-product tools in `banzai_floyds.diagnostics` (re-extraction, flux recalibration, QA).
- Wavelength fit rejects misidentified arc lines: up to 3 refits clipping lines more than 5 robust standard
  deviations (at least 3 A) from the solution. Ar 6753/6767 (blended) and Ar 6416 were occasionally matched to the
  wrong peak in 2" arcs, up to 14 A off, and pulled the solution by up to 0.7 A; 46 of 258 arcs change.
- `offline.chain(..., timings={})` records the time of each step and of each frame; `offline.db_is_set_up`.
- Quick start: `docs/QUICKSTART.md` and `notebooks/quickstart_reduction.ipynb` (reduce a raw folder, then show the
  spectra, arc residuals, standard-to-standard flux accuracy, S/N, timing and how the standards enter the science
  spectra), with the checks in `banzai_floyds.diagnostics.quicklook`.
- Test data are now packaged.

1.1.0 (2026-06-03)
------------------

- We now adopt an outlier rejection version of the Kelson 2-D B-spline method for the background fits.
- The 1d files now carry both an optimal and an unweighted extraction. The SPECTRUM and EXTRACTED columns are renamed
  with explicit suffixes ('flux' is now 'flux_optimal' and 'flux_unweighted', 'fluxraw' is now 'fluxraw_optimal'
  and 'fluxraw_unweighted', and likewise for the errors and background), so readers of the old names need updating.
- The optimal extraction is now weighted by the variance of the model rather than of each pixel's own counts
  (Horne 1986), which biased faint fluxes low by 0.1-0.4 sigma. Its uncertainty no longer carries an extra factor of
  the summed profile weights, which made errors too small where pixels were masked.
- Added tools/floyds_1d_to_iraf.py to convert 1d files into IRAF multispec files for splot.
- Significant hardening to the profile fitting stage.
- Significant hardening to fringe fitting code
- Processed lamp flats now carry their own fringe pattern in a FRINGE extension, the way a stacked
  master does, so a single flat from a science frame's own block can calibrate it directly. Their
  SCI extension holds the fitted lamp continuum (SCI x FRINGE returns the flat) and the CONTINUUM
  extension is gone. FringeContinuumFitter is replaced by the FringeExtractor stage.
- Widened the fringe shift search window to +-8 pixels in x (matching y).
- Removed matched-filter 2D fit step from locating the order positions due to instabilities
- Significant updates to the wavelength solution, removing the 2-d match filter approach to
  increase the robustness of the fit.
- Fix a filenaming bug for the stacked fringe frames
  where all files on the same day would have the same name
  irrespective of slit width.
- Migrate to use astroscrappy for cosmic ray detection as Cosmic-CoNN was not
  trained on spectroscopic data. We now only run astroscrappy on
  science frames, not arcs or flats.
- Lamp flat cosmic rays are now found with astroscrappy at sigclip=8 (LampFlatCosmicRayDetector),
  instead of by comparing to the shifted stacked master. A master only predicts an individual
  flat's pattern to ~8%, against ~0.5% photon noise, so the comparison was flagging 40-60% of the
  red order and punching the holes back out of every extracted pattern. The fringes only look like
  cosmic-ray morphology at the science frames' sigclip of 5; by 8 they stop triggering it, so flats
  do not need a different algorithm after all, just a higher threshold. This needs no master, so it
  also works on the first flat of a new instrument.
- Reject lamp flats with more than 1% of the pixels in their orders saturated (SaturatedOrdersTest).
  banzai's SaturationTest measures the whole detector, which a FLOYDS frame can pass with its entire
  red order saturated.
- The stacked fringe pattern now reaches the edges of the order. The spline coefficients carry a
  smooth extension past the boundary of each pattern, so sampling next to the boundary no longer
  pulls in the fill value and the stack no longer has to erode a 3 pixel border off every flat.
- Moved FRINGE_CUTOFF_WAVELENGTH from 5200 to 6200 Angstroms. The pattern is flat to the noise
  floor blueward of there, and the dead pixels were diluting the per-pixel fringe S/N that decides
  whether we fit the pattern shift at all.
- The background fit is now resistant to cosmic rays, using a Huber M-estimator followed by a hard
  clip against the scaled median absolute deviation, so it can be used in cosmic ray detection.
  We no longer fit a background to wavelength bins whose background region does not straddle the
  trace, notably at the edge of the order where the tilted lines cause the too many pixels with x > xmax.

1.0.2 (2026-03-30)
------------------

- Bump banzai version to get archive retry logic

1.0.1 (2026-03-05)
------------------

- Update to skyflat list
- Bump banzai version to 1.30.0 to pull in date parse fix

1.0.0 (2026-03-04)
------------------

- Initial production release

0.27.0 (2026-03-03)
-------------------

- Adding UI docs to Read the Docs.

0.26.0 (2026-02-25)
-------------------

- Set the order height and initial order shape fit to be specific to each slit mask (aperture width)

0.25.0 (2026-02-20)
-------------------

- Fix to the k8s cron call to stack fringe frames

0.24.0 (2026-02-19)
-------------------

- Fixes to edge effects and nans in reductions

0.23.0 (2025-12-08)
-------------------

- Propagate masked pixels to the 1d extraction

0.22.0 (2025-10-27)
-------------------

- Made it easier to override background and extraction windows for re-extracting

0.21.0 (2025-10-07)
-------------------

- Added correct scaling to standard star files so that the output spectra are in ergs/s/cm^2/A
- Updated how we align fringe frames which should be more robust.

0.20.2 (2025-09-04)
-------------------

- Added an additional test to validate that we do indeed never use data off the chip for the background
  and that we always have a minimum background region size of 5 pixels on each side of the trace

0.20.1 (2025-08-26)
-------------------

- We now properly save the version of the banzai-floyds pipeline in the fits header rather than base banzai

0.20.0 (2025-08-21)
-------------------

- We now save the shifted fringe data used for the correction in each science spectrum frame.

0.19.0 (2025-08-15)
-------------------

- Updated how we trace the profile. We now stack the profile in a more robust way that should be less
  sensitive to sky brightness
- Updated the background region to always have at least 5 pixels on each side of the profile and to ignore the
  outermost 2 pixels in each order.

0.18.0 (2025-07-14)
-------------------

- Updated the wavelength solution to make the 2d solution more stable. We now fit features row by row in a
  flattened order image

0.17.1 (2025-04-29)
-------------------

- We now build arm64 docker images (for apple silicon) in the automated github actions

0.17.0 (2025-04-26)
-------------------

- Minor fixes to deployment
- Added readthedocs config

0.16.0 (2025-04-10)
-------------------

- Bugfix to not override L1PUBDAT for all frames
- We now anonymize the fringe frames better.

0.15.1 (2025-04-09)
-------------------

- Added documentation about data products

0.15.0 (2025-03-05)
-------------------

- Migrated setup infrastructure to poetry

0.14.0 (2025-02-06)
-------------------

- Initial order x-positions are now dynamic and stored in the db rather
  than being hard coded.

0.13.0 (2024-12-13)
-------------------

- Updated how we fit the profile center/width to better fit faint traces

0.12.0 (2024-12-11)
-------------------

- We now prefer calibrations in the following order: same block, same proposal, any public calibration.
- If a block is still going, we delay the processing in case there is a calibration taken at
  at the end of the block that we can use for processing
- We now only use arcs and flats taken with the same slit width as the science data

0.11.2 (2024-11-18)
-------------------

- Simplified the fitting for refining the peak centers. We no longer try to fit them all simultaneously
- Updated the line list to remove a less isolated arc line

0.11.1 (2024-11-12)
-------------------

- Fixes to the quality of the reductions
- We now trim the edges of orders better to remove artifacts

0.11.0 (2024-11-05)
-------------------

- Added the ability to combine the extraction from both orders into a single spectrum

0.10.0 (2024-11-05)
-------------------

- Numerous fixes based on commissioning experience
- Added/refactored the necessary logic to re-extract
  the data via the UI

0.9.0 (2024-04-02)
------------------

- Fixes based on Joey's comments
- Deployment fixes
- We now don't keep the filepath of the standards in the db. We assume they are in the archive
  or are in the install directory

0.8.0 (2024-03-18)
------------------

- Increased the memory limit on the containers to accommodate stacking
- Simplified the triggering flat stacking to make it more testable

0.7.0
-----

- Deployment fixes

0.6.0
-----

- Deployment fixes

0.5.0 (2023-11-03)
------------------

- Helm value fixes to get the pipeline scheduled on nodes.

0.4.0 (2023-11-02)
------------------

- Helm chart fixes.

0.3.0 (2023-11-01)
------------------

- Full alpha release

0.2.1 (2022-03-22)
------------------

- Added in test data from Siding Springs

0.2.0 (2022-02-23)
------------------

- Added order detection functionality

0.1.0 (2022-02-09)
------------------

- Initial Release
