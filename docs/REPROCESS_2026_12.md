# Reprocessing the AVA VM products for the December 2026 fixes

Two fixes change products that are already reduced (CHANGES.md, rm-improvements):

1. **Flux-standard references** (CALSPEC + per-star line masks). Changes the flux of every spectrum, most at the
   Balmer and He II lines of the standards (up to 7.5 per cent at observed H-beta for Feige 110 periods).
2. **Harmonic fringe fit and emission lines** (line masks + amplitude prior). Changes the red order of every
   science spectrum reduced with `FRINGE_METHOD = 'harmonic'`: H-alpha profiles, the narrow lines 5800-7500 A,
   and the 9300-9700 A water band where the stored correction is zero in some products.

Both are applied to products already on disk by `banzai_floyds_recalibrate`, without reducing the raw frames
again: about a second per product.

New reductions get both fixes from the code. Set the redshift table for them (step 3).

## 0. Wait

Turgon and the VM keep their current commit until their queues finish. Do nothing on the VM while a reduction
runs (`ps aux | grep banzai`).

## 1. Check the inputs on the VM (read-only)

The fringe redo needs, next to each science `-1d`, its `-2d` with the BINNED2D extension.
`work/banzai_run/lean_2d.py --drop-binned` removes it, so count first:

```bash
cd /data/ava/AVA/data/archive/spectroscopy
python - <<'EOF'
import glob
from astropy.io import fits
ones = glob.glob('**/*-1d.fits.fz', recursive=True)
missing = [p for p in ones if not glob.glob(p.replace('-1d', '-2d'))]
nobin = []
for p in ones:
    q = p.replace('-1d', '-2d')
    if glob.glob(q):
        with fits.open(q) as h:
            if 'BINNED2D' not in h:
                nobin.append(p)
print(len(ones), 'products;', len(missing), 'without -2d;', len(nobin), 'with a -2d but no BINNED2D')
EOF
```

Count on 2026-12-11: 10221 products, all harmonic. 4209 have BINNED2D and can be redone in place
(Fairall 9 726 of 734, NGC 4151, NGC 5548, NGC 6814, 3C 273, the banzai/processed tree). 1661 have a `-2d`
without BINNED2D (Mrk 817, Mrk 590, NGC 7469, NGC 4051) and their raw frames are on the VM, so they can be
reduced again there. 4351 have no `-2d` and no raw frames on the VM (Mrk 876, NGC 3227, Mrk 1044, Mrk 142,
Mrk 110 and about 50 other targets): those need the raw frames from the LCO archive (dry run and Juan's OK first).

Products without BINNED2D still get the sensitivity fix; their fringe correction is kept and the tool says
`fringe kept (the -2d has no BINNED2D)`. To redo those, reduce them again from raw (step 6).

The lamp patterns (`L1IDFRNG` in each header: phase masters or `-w91` lamp flats) must be under one of the
`--fringe-roots` folders.

## 2. Deploy the branch

The checkout and the Python environment belong to the `ava` account (`jvhs1` cannot write them), so as `ava`:

```bash
cd /data/ava/banzai-floyds          # the VM checkout (detached at 49c7553 until now)
git fetch && git checkout rm-improvements && git pull
/data/ava/miniforge3/envs/banzai/bin/pip install -e .
/data/ava/miniforge3/envs/banzai/bin/python -m pytest -q banzai_floyds/tests --ignore=banzai_floyds/tests/test_e2e.py
```

A dry run needs no deployment: from any copy of the code, `PYTHONPATH=<copy> python -m banzai_floyds.recalibrate`
(the 2026-12-11 dry run ran from `/tmp/jvhs1_recal/bf`).

## 3. Redshift table

```bash
python scripts/make_redshift_table.py /data/ava/AVA/data/ava.db /data/ava/AVA/data/floyds_redshifts.csv
export BANZAI_FLOYDS_REDSHIFTS=/data/ava/AVA/data/floyds_redshifts.csv   # also in the reduction service's env
```

96 of the 99 AGN have a redshift and a position. A target missing from the table still gets the strong-line mask
and the prior; only the catalogue of weak lines is lost (`L1FRGZ = -1`). Rewrite the table when ava.db gains a
target: a running worker reads it again when the file changes.

## 4. Dry run

Write into a new folder. Never overwrite the products in place.

```bash
P=/data/ava/AVA/data/archive/spectroscopy
banzai_floyds_recalibrate --standards $P/banzai/processed --db $P/banzai/floyds.db \
    --products "$P/*/reduced/*/*-1d.fits.fz" "$P/banzai/processed/**/*-1d.fits.fz" \
    --out /data/ava/recalibrated_2026_12 \
    --fringe --fringe-roots $P/banzai/processed \
    --redshifts $BANZAI_FLOYDS_REDSHIFTS --dry-run > dry_run.log 2>&1
```

Each line reports the median new / stored flux, the relative change at observed H-beta, the number of standards in
the new ensemble against the stored `L1FLXNST`, their stars, and what happened to the fringe correction. Check:

* `at observed Hbeta`: about -7 per cent for Feige 110 periods, -5 to -7 for HZ 44 and BD+28 4211, about 0 for
  GD71 / EG 274 only.
* The median new / stored is a grey factor: large where the stored ensemble had fewer standards (`was 3`). PrepSpec
  rescales the grey level with [O III], so it matters only for absolute fluxes.
* `fringe redone, largest change 6000-9000 A`: tens of per cent at H-alpha is expected for NGC 4051-like spectra.
  Count every `fringe kept (...)` reason.

## 5. Run, check, swap

Run the same command without `--dry-run`. Then:

* Compare a few products before and after: the narrow lines 6000-7400 A, the H-alpha profile, the water band.
  `work/scripts/fringe_validation.py` repeats the 25-AGN validation.
* Every rewritten product carries `L1SNSFIX = refs-2026-12` (and `L1FRGFIX` where the fringe was redone).
  Standards also get fresh `L1QSNLN` / `L1QSNRD` and flags.
* Only once checked, point AVA at `/data/ava/recalibrated_2026_12` (or move the originals to an archive folder and
  the new files in their place). Keep the originals until PrepSpec has been rerun on the new ones.

## 6. Not covered by the tool

* The telluric transmission is kept. A change of reference moves it by well under a per cent.
* Standards keep their fringe correction. They have no emission lines, and the prior changes them by about 0.2 per
  cent.
* Products without BINNED2D, and those whose stored fringe correction was zero (NaN in 9300-9700 A after the
  redo), need a full reduction from raw to recover the water band.
* The red-order sensitivity runaways (`SENSRED`) are a separate fault: products whose ensemble includes a flagged
  standard should be reduced again without it.
