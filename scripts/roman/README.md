# Roman commissioning imaging (F146) of the period-matched KOIs

Run from the repository root. Large files go to `$ROMAN_WORK` (default `data/cache/roman`, git-ignored; make `raw/` inside it; about 25 GB for everything).

1. `footprint.py`: Roman frame list from MAST; which frames contain each KOI (`data/roman/lead_frames.csv`)
2. `gasync.py`: Gaia DR3 stars for those fields
3. `lib.py <frame> 9`, `stamps.py <frame> 4`: L2 frames; reference-star and unsaturated-star cutouts
4. `contrast.py <KOI> <frame>`: PSF subtraction, injection/recovery, leave-one-out controls (`contrast_fine.py`: finer grid, used for KOI-5833)
5. `valid.py`: recovery of real Gaia companions; `peaks.py`, `summary.py`, `figure.py`: tables and figure
6. `fetch_tpf.py`, `kepler_scene.py`: which star lost the light, from Kepler pixels
