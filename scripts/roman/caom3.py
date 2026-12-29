import requests,json,sys,time
def go(filters,cols='obs_id,s_region,filters,t_min,s_ra,s_dec',n=50000,t=50):
    req=dict(service='Mast.Caom.Filtered',format='json',params=dict(columns=cols,filters=[dict(paramName='obs_collection',values=['ROMAN'])]+filters),pagesize=n,page=1,timeout=t)
    r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(req)},timeout=t+5); return r.json()
