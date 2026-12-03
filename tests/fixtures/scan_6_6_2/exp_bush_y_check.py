"""Bush y vs groove centre: allowed range, bias amplification, visibility of both arc ends (PC2 60/45 Hz). Run: PYTHONPATH='src;.;field_kit/lib'"""
import numpy as np, csv, glob, json
from bench.truth import groove_centre_mm
R='results/chamfer_profile/'
def rd(d):
    a=np.array([[float(x) for x in r] for r in list(csv.reader(open(d+'/dof_9.csv',encoding='utf-8-sig')))[1:]])
    th=np.radians(a[:,1]); q=a[:,2:]*1e-6; q[:,[0,1,3,4,6,7]]*=1e3
    return a,np.array([groove_centre_mm(float(t),x) for t,x in zip(th,q)])
for tag in ('60','45'):
    a,og=rd(glob.glob(R+f'pc2_{tag}Hz_stable/wmap/measure*_2')[0])
    h=[ 'frame']; D=a[:,2:]
    print(tag,'raw medians x_s,y_s,x_d,y_d (um)',np.round(np.median(D[:,[3,4,6,7]],axis=0),1),'og median',np.round(np.median(og,axis=0),3))
    for nm,ix,iy,sg in (('suction',3,4,1),('discharge',6,7,-1)):
        x,y=D[:,ix],D[:,iy]
        # relative to groove centre (dof positions: world or relative?)
        dx=x if abs(np.median(x))<1000 else x-og[:,0]*1e3; dy=y if abs(np.median(y))<3000 else y-og[:,1]*1e3
        dx=dx-(og[:,0]*1e3 if nm and abs(np.median(x))<1000 and False else 0)
        b=np.radians(np.linspace(-47,47,95)); pen=np.max(sg*dx[:,None]*np.cos(b)+dy[:,None]*np.sin(b),axis=1)-28.5
        bm=np.degrees(b[np.argmax(sg*dx[:,None]*np.cos(b)+dy[:,None]*np.sin(b),axis=1)])
        print(' ',nm,'dx med %.0f sd %.0f  dy med %.0f sd %.0f'%(np.median(dx),np.std(dx),np.median(dy),np.std(dy)),'inside groove: %.0f%%, median penetration %.0f um at beta %.0f'%(100*np.mean(pen<=0),np.median(pen),np.median(bm)))
z=np.load(R+'rig_shape_consistency/offsets_raw_w4.npz'); print({k:z[k].shape for k in z.files})
print('y bounds for dx',[(d,round((28.5-d*np.cos(np.radians(47)))/np.sin(np.radians(47)),1)) for d in (7,14,21,28.5)])
for lo,hi in ((0,47),(-47,47),(10,47)):
    b=np.radians(np.linspace(lo,hi,200)); # edge bias 1 along normal, x fixed by flat: lsq dy
    print('arc',lo,hi,'dy per unit arc bias, x fixed: %.2f'%(np.sum(np.sin(b))/np.sum(np.sin(b)**2)))
print('tips visible: frame height mm',1024*.01794)
print('----')
for tag,per,f0,e0 in (('60',32.985,-1.8,0),('45',43.995,.04,0)):
    a,og=rd(glob.glob(R+f'pc2_{tag}Hz_stable/wmap/measure*_2')[0]); D=a[:,2:]
    ys=D[:,4]-og[:,1]*1e3; yd=D[:,7]-og[:,1]*1e3; n=len(ys); ph=((np.arange(n)-f0)/per*360)%360
    print(tag,'corr(dy_s,dy_d) %.2f; sd dy_s %.0f dy_d %.0f, sd of (y_s-y_d) %.0f, median y_s-y_d %.0f'%(np.corrcoef(ys,yd)[0,1],ys.std(),yd.std(),(ys-yd).std(),np.median(ys-yd)))
    b=(ph//30).astype(int); print('  theta bin: dy_s',[int(np.median(ys[b==k])) for k in range(12)],'\n             dy_d',[int(np.median(yd[b==k])) for k in range(12)],'\n     groove y - crank height',end=' ')
    h=4.5*np.cos(np.radians(ph))+np.sqrt(625-20.25*np.sin(np.radians(ph))**2); print('y_s vs y_d frame-second-difference noise',round(np.std(np.diff(ys,2))/6**.5,1),round(np.std(np.diff(yd,2))/6**.5,1), round(np.std(np.diff(ys-yd,2))/6**.5,1))
# visibility of both bush tips (arc ends) from edge detections
for c in ('60','45'):
    z=np.load(R+f'rig_shape_consistency{"" if c=="60" else "_45Hz"}/offsets_raw_w4.npz')
    for k in ('BS','BD'):
        o=np.isfinite(z[k]); n=o.shape[1]; na=int(n*.62)
        lo=o[:,:int(na*.15)].mean(1)>.5; up=o[:,int(na*.85):na].mean(1)>.5
        print(c,k,'frames lower arc end seen %.0f%%, upper %.0f%%, both %.0f%%'%(100*lo.mean(),100*up.mean(),100*(lo&up).mean()))
