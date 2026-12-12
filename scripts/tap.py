"""Minimal TAP client (async, with table upload) that goes through the HTTPS proxy via requests."""
import io, time, requests, pandas as pd
from astropy.table import Table
from astropy.io.votable import from_table, parse_single_table

def tap_query(url, adql, upload_df=None, upload_name='hosts', poll=5, timeout=3600):
    data = {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'votable', 'QUERY': adql, 'PHASE': 'RUN'}
    files = None
    if upload_df is not None:
        buf = io.BytesIO(); from_table(Table.from_pandas(upload_df)).to_xml(buf); buf.seek(0)
        data['UPLOAD'] = f'{upload_name},param:{upload_name}'
        files = {upload_name: (f'{upload_name}.xml', buf, 'application/x-votable+xml')}
    r = requests.post(url + '/async', data=data, files=files, allow_redirects=False, timeout=120)
    r.raise_for_status()
    job = r.headers['Location']
    t0 = time.time()
    while True:
        ph = requests.get(job + '/phase', timeout=60).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        if time.time() - t0 > timeout: raise TimeoutError(job)
        time.sleep(poll)
    if ph != 'COMPLETED':
        raise RuntimeError(requests.get(job + '/error', timeout=60).text[:2000] or requests.get(job, timeout=60).text[:2000])
    res = requests.get(job + '/results/result', timeout=600)
    return parse_single_table(io.BytesIO(res.content), verify='ignore').to_table().to_pandas()

GAIA = 'https://gea.esac.esa.int/tap-server/tap'
