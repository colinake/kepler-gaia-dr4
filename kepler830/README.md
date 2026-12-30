# Kepler-830 (KOI-1377): is the host a close double star?

Self-contained. Results: `RESULTS.md`. Tables: `data/`. Not peer reviewed. Nothing here is used by the research note in the rest of the repository.

`export K830_WORK=<work folder outside git>` (about 2.3 GB), then in `scripts/`:

1. `fetch.py roman|gaia|tables`: inputs. Needs mast.stsci.edu, roman-crds.stsci.edu, gea.esac.esa.int, exoplanetarchive.ipac.caltech.edu.
2. `gaiaphot.py $K830_WORK/gaia`: Gaia G flux against scan angle
3. `gaiafit.py $K830_WORK/gaia`, then `gaiamotion.py $K830_WORK/gaia`: pair fit to Gaia DR4 epoch images, 19 single-star controls, relative motion, injections
4. `pairfit.py 0001` and `0002` (`pairlib.py` holds the PSF code), then `joint.py real`, `joint.py inject 1|2|3`: Roman first-read fits, comparison stars, injections
5. `romancheck.py 137.3 36.9 .75 0|1|2`: do the Roman frames tolerate the Gaia pair?
6. `planet.py $K830_WORK .144 .0015 .75 .3 .80 .05`: chance alignment, separation in au, planet radius, transit duration

7. `fetch.py kepler`, then `lightcurve.py`, `tracks.py`, `colours.py`, `stars.py`, `transit.py`, `fpp.py`, `ebbound.py`, each with `$K830_WORK`: light-curve checks, the two stars, the planet on each star, false positives. `gaiaplx.py $K830_WORK/gaia $K830_WORK/gaia/catalogue.csv` is the parallax used by `stars.py`
8. `triceratops_check.py $K830_WORK`: cross-check, in a separate environment with triceratops and lightkurve

The planet radii and distance printed by `planet.py` keep the catalogue star size and are superseded by step 7.

Python 3.13 with numpy, scipy, pandas, astropy, asdf, gwcs, roman_datamodels, requests, batman-package, cosmic-popsynth.
