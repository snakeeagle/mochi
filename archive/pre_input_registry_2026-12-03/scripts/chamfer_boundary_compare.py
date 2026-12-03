"""Compare w_points.csv with recheck_boundary/points.csv (old points off the boundary, per-segment medians, groove width effect)."""
import glob, os, csv, json, numpy as np
def load(p): return list(csv.DictReader(open(p,encoding='utf-8')))
old=load('results/chamfer_profile/w_points.csv'); new=load('results/chamfer_profile/recheck_boundary/points.csv')
from scipy.spatial import cKDTree
from collections import defaultdict
out=defaultdict(list); off=defaultdict(lambda:[0,0])
fs={(q['part'],q['file']) for q in new}
for key in sorted(fs):
    n=[q for q in new if (q['part'],q['file'])==key]; o=[q for q in old if (q['part'],q['file'])==key]
    if not o: continue
    ex=np.array([[float(q['x'])+float(q['edge'])*float(q['nx']),float(q['y'])+float(q['edge'])*float(q['ny'])] for q in n]); wx=np.array([float(q['w_px']) for q in n])
    wl=np.array([[float(q['x'])+float(q['wall'])*float(q['nx']),float(q['y'])+float(q['wall'])*float(q['ny'])] for q in n]); t=cKDTree(wl)
    for q in o:
        d,i=t.query([float(q['wall_x']),float(q['wall_y'])]); off[key[0]][0]+=1
        if d>6: off[key[0]][1]+=1
        else: out[(key[0],q['segment'])].append((float(q['w_px']),wx[i]))
print({k:tuple(v) for k,v in off.items()},'(old points, of which >6 px from the boundary)')
sc={"Roller":11.19,"Vane":11.19,"Bush_suc":11.28,"Bush_dis":11.10}
for k in sorted(out):
    a=np.array(out[k]); print(k,len(a),'old',round(np.median(a[:,0])*sc[k[0]],0),'new',round(np.median(a[:,1])*sc[k[0]],0),'median diff um',round(np.median(a[:,1]-a[:,0])*sc[k[0]],1))
# which old points lie off the boundary
for key in sorted(fs):
    n=[q for q in new if (q['part'],q['file'])==key]; o=[q for q in old if (q['part'],q['file'])==key]
    if not o: print(key,'old points 0'); continue
    wl=np.array([[float(q['x'])+float(q['wall'])*float(q['nx']),float(q['y'])+float(q['wall'])*float(q['ny'])] for q in n]); d=cKDTree(wl).query([[float(q['wall_x']),float(q['wall_y'])] for q in o])[0]
    if (d>6).any(): print(key[0],key[1][13:21],'off',(d>6).sum(),'/',len(o),'segments',{s:sum(1 for q,e in zip(o,d) if e>6 and q['segment']==s) for s in {q['segment'] for q in o}})
# per part tip excluded
s=json.load(open('results/chamfer_profile/recheck_boundary/summary.json'))
g=[v for k,v in s['Roller'].items() if k not in('19_43_52','19_43_53')]; print('groove photos',len(g),np.median([v['w_um'] for v in g]),min(v['w_um'] for v in g),max(v['w_um'] for v in g),'w30',np.median([v['w30_um'] for v in g]))
for sd in ('face right','face left'):
    g=[v for k,v in s['Vane'].items() if v['side']==sd]; print('vane',sd,len(g),np.median([v['w_um'] for v in g]),[v['w_um'] for v in g],'w30',np.median([v['w30_um'] for v in g]))
for wv,wg,nm in ((.085,.066,'now'),(.092,.070,'recheck')):
    sc=(7.998-2*wv)/436.3; print(nm,'scale',round(sc*1e3,3),'groove visible',round(16.299/17.94e-3*sc,3),'true',round(16.299/17.94e-3*sc-2*wg,3))
