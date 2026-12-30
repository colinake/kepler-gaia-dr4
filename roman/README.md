# Roman commissioning imaging (F146) of the period-matched KOIs

Self-contained follow-up, separate from the work in the RNAAS note. Results: `RESULTS.md`. Scripts are in `scripts/`, tables in `data/`.

Run from the repository root (`python roman/scripts/<name>.py`). Large files go to `$ROMAN_WORK` (default `data/cache/roman`, git-ignored; make `raw/` inside it; about 25 GB for everything).

1. `footprint.py`: Roman frame list from MAST; which frames contain each KOI (`roman/data/lead_frames.csv`)
2. `gasync.py`: Gaia DR3 stars for those fields
3. `lib.py <frame> 9`, `stamps.py <frame> 4`: L2 frames; reference-star and unsaturated-star cutouts
4. `contrast.py <KOI> <frame>`: PSF subtraction, injection/recovery, leave-one-out controls (`contrast_fine.py`: finer grid, used for KOI-5833)
5. `valid.py`: recovery of real Gaia companions; `peaks.py`, `summary.py`, `figure.py`: tables and figure
6. `fetch_tpf.py`, `kepler_scene.py`: which star lost the light, from Kepler pixels
7. `pilot_grab.py`, `pilot_run.py`, `pilot_report.py`: pilot survey of confirmed small-planet hosts; `pilot_figure.py`: figure; `pilot_centroid_fetch.py`, `pilot_centroid_test.py`: Kepler centroid test; `noise_core.py`, `noise_test.py`, `noise_robust.py`: KOI-5833 light-curve noise test; `kepler_null.py`: planted-dip test of the centroid errors; `core_check_koi1377.py`: elongation check of KOI-1377
