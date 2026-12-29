import re,os,requests
from concurrent.futures import ThreadPoolExecutor
S3='https://stpubdata.s3.amazonaws.com/'
for kic in (10850327,9958387):
    k9=f'{kic:09d}'; d=f'data/kepler_tpf/{k9}'; os.makedirs(d,exist_ok=True)
    ks=re.findall(r'<Key>([^<]*lpd-targ\.fits\.gz)</Key>',requests.get(S3,params={'list-type':2,'prefix':f'kepler/public/target_pixel_files/{k9[:4]}/{k9}/'},timeout=60).text)
    list(ThreadPoolExecutor(6).map(lambda k:open(d+'/'+os.path.basename(k),'wb').write(requests.get(S3+k,timeout=60).content),ks)); print(kic,len(ks))
