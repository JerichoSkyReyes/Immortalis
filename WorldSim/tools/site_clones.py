"""T10c: illumination uncertainty at CR1 from NASA PGDA's 100 LDEM clones (Barker et al. 2021).

    python3 tools/site_clones.py   (edit D and the clone glob below to your paths)

Clones: https://pgda.gsfc.nasa.gov/data/LOLA_5mpp/Site01/Clones/Site01_final_adj_5mpp_NNNN_err.tif
(41 MB each, 4 GB total; despite the _err name each is a full height map). About 12 min on 4 cores.
Writes per-clone results to /root/pgda/clone_results.json (copied to outputs/site_cr1_clones.json).
"""
import os
import sys,glob,statistics as st; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from worldsim.site import *
from multiprocessing import Pool
D='/root/lola/'
g20=read_pds3_img(D+'ldem_85s_20m.img',D+'ldem_85s_20m.lbl')
g80=read_pds3_img(D+'ldem_80s_80m.img',D+'ldem_80s_80m.lbl')
PTS=[(-89.4394,222.8065),(-89.4399,222.8524)]
def run(path):
    c=read_geotiff(path); out=[]
    for lat,lon in PTS:
        x,y=xy_south_polar(lat,lon); i,j=c.cell_of_xy(x,y)
        for hobs in (2.0,10.0):
            p=horizon_profile_multi([c,g20,g80],c.x(j),c.y(i),720,hobs)
            out.append(illumination_fraction(c,i,j,days=20*365.25,step_hours=3.0,profile=p)*100)
    return out
if __name__=='__main__':
    files=sorted(glob.glob('/root/pgda/clones/c*.tif'))
    with Pool(4) as pool: res=pool.map(run,files)
    labels=['p1 2m','p1 10m','p2 2m','p2 10m']
    print('clones',len(res))
    for k,l in enumerate(labels):
        v=sorted(r[k] for r in res); n=len(v)
        print(f"{l}: mean {st.mean(v):.2f}  sd {st.pstdev(v):.2f}  2.5-97.5% {v[int(0.025*n)]:.2f}-{v[min(n-1,int(0.975*n))]:.2f}  min {v[0]:.2f} max {v[-1]:.2f}")
    import json; json.dump({'labels':labels,'per_clone':res},open('/root/pgda/clone_results.json','w'))
