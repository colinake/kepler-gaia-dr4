# Kepler × Gaia DR4

Cross-matching every Kepler Object of Interest (KOI) host star against Gaia Data Release 4 (released 2026-12-02),
to find planet candidates whose host star DR4 now shows to be a binary, to have an unseen companion, or to be
otherwise not what the Kepler pipeline assumed.

## Status
Work in progress. Nothing here is a confirmed claim. See RESULTS.md for leads and what has been checked.

## Pipeline
| Step | Script | What it does | Output |
|---|---|---|---|
| 0 | (curl) | KOI cumulative table from the NASA Exoplanet Archive (9,564 KOIs, 8,214 host stars) | `data/koi_cumulative.csv` |
| 0 | `scripts/00_tic_ids.py` | KIC → TIC v8.2 → Gaia DR2 source_id via MAST. Drops TIC rows flagged SPLIT/ARTIFACT/DUPLICATE | `data/tic_for_koi_hosts.csv` |
| 2 | `scripts/02_ids_to_dr4.py` | DR2 → DR3 (`gaiadr3.dr2_neighbourhood`) → DR4 (`gaiadr4.dr3_neighbourhood`) + `gaiadr4.gaia_source` columns | `data/map_dr2_dr3.parquet`, `data/dr4_gaia_source_koi_hosts.parquet` |

| 3 | `scripts/03_dr4_flags.py`, `scripts/03b_orbit_tables.py` | Pull DR4 NSS, exoplanet and multiplicity tables for every matched source | `data/dr4_*.parquet` |
| 4 | `scripts/04_summary.py` | One row per host with every DR4 flag; flag rates by Kepler disposition | `data/host_flags.parquet` |

Findings so far: see [`RESULTS.md`](RESULTS.md).

`scripts/tap.py` is a small TAP client that goes through an HTTPS proxy. astroquery's Gaia module opens its own
sockets and does not.

## Known gaps and choices
- Positional cone joins against DR3/DR4 exceed the Gaia archive's 60 s anonymous limit even for 50 stars, so matching
  goes through catalog IDs instead.
- 195 of 8,214 KOI hosts have no clean TIC row; 15 more have no DR2 id. These 210 are not matched yet.

## Data sources
- NASA Exoplanet Archive, KOI cumulative table (DOI 10.26133/NEA4)
- MAST, TESS Input Catalog v8.2
- ESA Gaia DR4, Gaia Archive (gea.esac.esa.int)
