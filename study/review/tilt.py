"""Cross-axis shape test using Gaia DR4 AF2--AF9. No fitting of 1D profiles."""
import csv, numpy as np
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
def save(file,rows):
 with open(file,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
  w.writeheader();w.writerows(rows)
D=dict(np.load('windows.npz'))
h=np.deg2rad(D['angle']);k=len(h);Z=np.c_[np.ones(k),np.cos(2*h),np.sin(2*h)]
g=D['group'].astype(int);mask=D['mask']
def moments(name,L,J):
 c=lambda var:D[name+var][...,None,None]
 im=D[name+'window']-c('background')
 ok=np.isfinite(im).all(axis=(2,3))
 im=np.nan_to_num(im)
 # Anchor on the intensity peak. Carry signed, background-subtracted intensities throughout.
 i0,j0=np.unravel_index(im.reshape(k,8,-1).argmax(-1),(18,12))
 i,j=np.indices((18,12))
 i=i-i0[...,None,None];j=j-j0[...,None,None]
 weight=im*((abs(i)<=L)&(abs(j)<=J))
 total=np.sum(weight,axis=(2,3))
 ok &= (i0>=L)&(i0<18-L)&(j0>=J)&(j0<12-J)&(total>1e4)
 weight=weight/np.maximum(total[...,None,None],1)
 x=i*c('sample_size_al');y=j*c('sample_size_ac')
 mean=lambda q:np.sum(weight*q,axis=(2,3))
 x-=mean(x)[...,None,None];y-=mean(y)[...,None,None]
 return np.where(ok[:,:,None],np.stack([mean(x*x),mean(x*y),mean(y*y)],axis=2),np.nan)
def summary(Y,sel,extra=None):
 m=sel&np.isfinite(Y)
 X=Z if extra is None else np.c_[Z,extra]
 def fit(m):
  b=np.linalg.lstsq(X[m],Y[m],rcond=None)[0];r=Y-X@b
  b0=np.linalg.lstsq(X[m][:,[0]+list(range(3,X.shape[1]))],Y[m],rcond=None)[0]
  r0=Y-X[:,[0]+list(range(3,X.shape[1]))]@b0
  return b,r,r0
 b,r,r0=fit(m); co=[];cv=[];cv0=[]
 for u in np.unique(g[m]):
  te=m&(g==u);b1,r1,r2=fit(m&~te);co.append(b1);cv.extend(r1[te]);cv0.extend(r2[te])
 co=np.stack(co);se=co.std(axis=0)*np.sqrt(len(co)-1)
 return dict(n=sum(m),groups=len(co),C=b[1],S=b[2],C_err=se[1],S_err=se[2],cv=np.sqrt(np.mean(np.square(cv))),cv_null=np.sqrt(np.mean(np.square(cv0))))
if __name__=='__main__':
 result=[];profiles=[]
 print('angle signs',np.corrcoef(D['ac'],(D['Aid']&4095)-(D['Did']&4095))[0,1],np.corrcoef(D['al'],D['Aid']-D['Did'])[0,1])
 for L,J in [(3,2),(4,3),(5,4),(2,2)]:
  a=moments('A',L,J);d=moments('D',L,J)
  controls=np.c_[D['time']/365,D['fov'],D['bg']/50,np.eye(7)[D['ccd_row'].astype(int)-1,1:],D['gate0']/8]
  for name,z in [('D',d),('A',a),('delta',d-a)]:
   valid=np.sum(np.isfinite(z[:,:,0]),axis=1)>=4
   import warnings
   with warnings.catch_warnings():
    warnings.simplefilter('ignore',RuntimeWarning);Y=np.nanmedian(z,axis=1)
   if (L,J)==(3,2):
    for i in np.flatnonzero(mask&valid):profiles.append(dict(tag=name,transit_id=D['Did'][i],abc_id=D['Aid'][i],group=g[i],angle=D['angle'][i],varAL=Y[i,0],cross=Y[i,1],varAC=Y[i,2]))
   for cut,m in [('main',mask),('adjusted',mask),('ungated',D['gate0']==8),('wide',mask&(abs(D['ac'])>1.77)&(abs(D['al'])>.6)),('fov1',mask&(D['fov']==1)),('fov2',mask&(D['fov']==2)),('early',mask&(D['time']<0)),('late',mask&(D['time']>=0))]:
    for j,key in enumerate(['varAL','cross','varAC']):
     q=summary(Y[:,j],m&valid,controls if cut=='adjusted' else None)
     result.append(dict(window=f'{2*L+1}x{2*J+1}',series=name,stat=key,selection=cut,**q))
 save('moments.csv',profiles);save('tests.csv',result)
