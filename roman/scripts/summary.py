"""Per-KOI answer: could an unseen neighbour bright enough to make the dip hide in the Roman frame?
Needed contrast = -2.5 log10(depth): a total eclipse of a star of the host's colour. A redder star has a smaller F146
contrast, so this is conservative for anything but a white dwarf or hot star."""
import glob,os,pickle,numpy as np,pandas as pd
W=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'
k=pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name'); rows=[]; cc=[]
for f in sorted(glob.glob(W+'out_*.pkl')):
    o=pickle.load(open(f,'rb')); h=o['h']; L=o['lim']; need=-2.5*np.log10(k.loc[h['koi']].koi_depth*1e-6)
    s=np.array(sorted(L)); ok=np.array([L[x]>=need for x in s]); i=len(s)
    while i and ok[i-1]: i-=1
    rows.append(dict(koi=h['koi'],frame=h['frame'],koi_depth_ppm=k.loc[h['koi']].koi_depth,dmag_needed=round(need,2),excluded_beyond_arcsec=s[i] if i<len(s) else np.nan,n_refs=h['refs']))
    c=o['A'].assign(d=o['A'].sn>5).groupby(['sep','dm']).d.mean().reset_index(); cc.append(c.assign(koi=h['koi'],frame=h['frame']))
D=pd.DataFrame(rows); D.to_csv('roman/data/exclusion_summary.csv',index=False); print(D.to_string())
pd.concat(cc).rename(columns=dict(d='completeness',dm='dmag_F146')).round(3).to_csv('roman/data/completeness.csv',index=False)
