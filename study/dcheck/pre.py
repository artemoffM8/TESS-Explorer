import csv, numpy as np, gzip,json,hashlib,io
from pathlib import Path
from astropy.time import Time
from scipy.stats import chi2
import os
os.chdir(Path(__file__).resolve().parent)
def save(file,rows):
 with open(file,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
  w.writeheader();w.writerows(rows)
def read(file):
 return list(csv.DictReader(open(file)))
a,d=read('pair.csv')
raw=gzip.decompress(Path('neighbor.gz').read_bytes()); assert hashlib.sha256(raw).hexdigest()==json.load(open('neighbor.json'))['sha256']
R=[]
for q in csv.DictReader(io.StringIO(raw.decode())):
 if not q['parallax_factor_al'] or not q['obs_time_bary_corr']: continue
 arr=lambda k: np.array([float(v) if v.strip() not in ('','null') else np.nan for v in q[k].strip('()').split(',')])
 x,y,s=map(arr,['scan_pos_angle','centroid_pos_al','centroid_pos_error_al'])
 m=np.array([v.strip()=='true' for v in q['used_by_agis_al'].strip('()').split(',')])&np.isfinite(x*y*s)&(s>0)
 if not np.any(m):continue
 w=1/s[m]**2; se=1/np.sqrt(w.sum());w/=w.sum()
 avg=lambda k:arr(k)[m]@w
 tt=(avg('obs_time_tcb')+float(q['obs_time_bary_corr']))/8.64e13-2739.375
 h=np.unwrap(np.deg2rad(x[m]))@w
 dx=(float(a['ra'])-float(d['ra']))*3600*np.cos(np.deg2rad(float(d['dec'])))+(float(a['pmra'])-float(d['pmra']))*tt/365250
 dy=(float(a['dec'])-float(d['dec']))*3600+(float(a['pmdec'])-float(d['pmdec']))*tt/365250
 R.append(dict(transit_id=q['transit_id'],fov=1+((int(q['transit_id'])>>15)&3),n_ccd=sum(m),t_tcb=tt,scan_angle=np.rad2deg(h),y=y[m]@w,se_ccd=se,scatter=np.std(y[m]),pf=float(q['parallax_factor_al']),blend=q['blended'],multipeak=q['multipeak'],ac=dx*np.cos(h)-dy*np.sin(h),al=dx*np.sin(h)+dy*np.cos(h),colour=avg('colour_factor_al'),ipd=avg('ipd_error_al')))
R.sort(key=lambda r:r['t_tcb'])
V=lambda k:np.array([r[k] for r in R])
t,y,s,ph,fov,pf,ac,al,col,ipd=map(V,'t_tcb y se_ccd scan_angle fov pf ac al colour ipd'.split())
h=np.deg2rad(ph); F=2*fov-3; U=np.c_[np.sin(h),np.cos(h)]; X=np.c_[U,U*t[:,None]/365.25,pf]; H=np.c_[np.ones(len(t)),np.cos(2*h),np.sin(2*h)]; M=np.c_[X,H*F[:,None]]; n=len(t)
rms=lambda v: np.sqrt(np.mean(v**2))
def fit(x,y=y,m=np.ones(n,bool),e=np.ones(n)):
 b=np.linalg.lstsq(x[m]/e[m,None],y[m]/e[m],rcond=None)[0];return b,y-x@b
if __name__=='__main__':
 for A in [X,np.c_[X,H],np.c_[X,F],M,np.c_[M,H],np.c_[M,H*col[:,None]],np.c_[M,H,np.cos(3*h),np.sin(3*h)],np.c_[M,H,np.cos(3*h),np.sin(3*h),col]]:
  b,r=fit(A); print(A.shape,np.round(b,3),rms(r),rms(r[abs(ac)>1.77]))
 for j in np.arange(0,90,15):
  z=abs((ph-7+90)%180-90);m=(z>=j)&(z<j+15); r=fit(X)[1];print(j,m.sum(),rms(r[m]),(F[m]*r[m]).mean(),np.median(V('scatter')[m]))
 print(dx,dy,np.rad2deg(np.arctan2(dx,dy)),sum(V('n_ccd')))
 D=np.load('observations.npz'); print(set(D['n_ids'])-set(V('transit_id')))
 v=D['n_radial_velocity'];e=D['n_radial_velocity_error'];print((v/e**2).sum()/sum(1/e**2),np.std(v),np.median(e),chi2.sf(sum(((v-np.average(v,weights=1/e**2))/e)**2),38))
