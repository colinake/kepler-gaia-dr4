"""Download the raw files that are not stored in this repository (see .gitignore):
  - Kepler long-cadence light curves (MAST public S3 bucket)  -> data/kepler_lc/<KIC9>/
  - TESS QLP sector 54 light curve of KOI-2677 (MAST HLSP)    -> data/tess/qlp_s54_v01.fits
  - Gaia DR4 neighbours of KOI-2677 within 90" (Gaia TAP)     -> data/tess/koi2677_neighbours.csv
  - ExoFOP public files (archival spectra, imaging)           -> data/exofop/<TIC>/files/
Run from the repository root: python scripts/fetch_raw_data.py
"""
import os, re, io, sys, zipfile, requests
sys.path.insert(0, os.path.dirname(__file__))

KICS = {  # KIC: what it is used for
    9958387: 'KOI-2677', 10850327: 'KOI-5833', 10991389: 'KOI-5850',
    11133306: 'Kepler-509 (scripts 29-30)', 6541920: 'Kepler-11 (shape-test control)', 10005758: 'Kepler-1662 (shape-test control)'}
TICS = [271253611, 28449691, 399827109, 416283848]   # ExoFOP pages of KOI-2677, KOI-5833, KOI-5850, Kepler-509
S3 = 'https://stpubdata.s3.amazonaws.com/'
QLP = ('https://archive.stsci.edu/hlsps/qlp/s0054/0000/0002/7125/3611/'
       'hlsp_qlp_tess_ffi_s0054-0000000271253611_tess_v01_llc.fits')

def get(url, path):
    if os.path.exists(path): return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    r = requests.get(url, timeout=300); r.raise_for_status()
    open(path, 'wb').write(r.content)

for kic, what in KICS.items():
    k9 = f'{kic:09d}'; prefix = f'kepler/public/lightcurves/{k9[:4]}/{k9}/'
    keys = re.findall(r'<Key>([^<]*llc\.fits)</Key>', requests.get(S3, params={'list-type': 2, 'prefix': prefix}, timeout=120).text)
    print(f'KIC {kic} ({what}): {len(keys)} light curves')
    for key in keys: get(S3 + key, f'data/kepler_lc/{k9}/{os.path.basename(key)}')

get(QLP, 'data/tess/qlp_s54_v01.fits'); print('TESS QLP S54: ok')

if not os.path.exists('data/tess/koi2677_neighbours.csv'):
    from tap import tap_query, GAIA
    d = tap_query(GAIA, """select source_id, phot_g_mean_mag as g, phot_bp_mean_mag as bp, phot_rp_mean_mag as rp,
      DISTANCE(POINT(ra,dec), POINT(294.757703704, 46.8311025917))*3600 as sep
      from gaiadr4.gaia_source where 1=CONTAINS(POINT(ra,dec), CIRCLE(294.757703704, 46.8311025917, 0.025))""")
    d.columns = d.columns.str.lower(); d.sort_values('sep').to_csv('data/tess/koi2677_neighbours.csv', index=False)
print('Gaia neighbours: ok')

for tic in TICS:
    out = f'data/exofop/{tic}/files'
    if os.path.isdir(out): continue
    r = requests.get('https://exofop.ipac.caltech.edu/tess/download_files_zip.php', params={'id': tic}, timeout=600); r.raise_for_status()
    zipfile.ZipFile(io.BytesIO(r.content)).extractall(out); print(f'ExoFOP TIC {tic}: ok')
