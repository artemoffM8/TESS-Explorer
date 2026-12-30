"""Profile shape from public 2D CCD images, with simultaneous on-sky reference."""
from astrometry import *
from scipy.optimize import least_squares
from scipy.stats import spearmanr
data=dict(np.load('images.npz'))
D={k[2:]:v for k,v in data.items() if k.startswith('D_')}
A={k[2:]:v for k,v in data.items() if k.startswith('A_')}
x=np.arange(18)
def width(p,s):
 if not np.all(np.isfinite(p)) or not 4<=np.argmax(p)<=13 or p.max()<1000:return np.nan
 p=p/p.max()
 o=least_squares(lambda q:q[0]+q[1]*np.exp(-.5*((x-q[2])/q[3])**2)-p,[0,1,x[p.argmax()],1])
 z=abs(o.x[3]*s)
 return z if 30<z<75 else np.nan
def process():
 out=[]
 for i,r in enumerate(R):
  j0=np.nonzero(D['id']==int(r['transit_id']))[0]
  if not len(j0):continue
  j=j0[0];k=np.argmin(abs(A['id']-D['id'][j]))
  matched=abs(A['id'][k]-D['id'][j])<60000000 and A['row'][k]==D['row'][j] and A['fov'][k]==D['fov'][j] and abs(A['pf'][k]-ph[i])<.05
  row=dict(transit_id=r['transit_id'],group=group[i],angle=ph[i],ac=ac[i],al=al[i],fov=fov[i],ccd_row=D['row'][j],ipd=ipd[i],flag64=np.sum(D['gate'][j]&64>0),flag32=np.sum(D['gate'][j]&32>0),gate0=np.sum(D['gate'][j]==0),bg=np.nanmedian(D['bkg'][j]),abc_id=A['id'][k]if matched else '')
  for mode in ['al','core']:
   widths=[]
   for S,l in [(D,j),(A,k)]:
    w=np.array([width(u,v)for u,v in zip(S[mode][l],S['scale'][l])])
    if S is A and not matched:w[:]=np.nan
    widths.append(w)
   d,a=widths
   for key,w in [('D',d),('A',a),('delta',d-a),('dvar',d*d-a*a)]:
    m=np.isfinite(w)
    row[key+'_'+mode+'_n']=sum(m)
    row[key+'_'+mode]=np.median(w[m]) if sum(m)>=4 else np.nan
  out.append(row)
 save('image_widths.csv',out)
 return out
def axisfit(out):
 v=lambda k:np.array([r[k]for r in out])
 h=np.deg2rad(v('angle'));G=v('group')
 ac=abs(v('ac')); al=abs(v('al'));f=v('fov')
 Z=np.c_[np.ones(len(h)),np.cos(2*h),np.sin(2*h)]
 clear=(v('flag64')==0)&(v('ipd')<.09)
 nuisance=np.column_stack([Z,f-1,v('bg')/50.,np.eye(7)[v('ccd_row')-1,1:],v('gate0')/8])
 rows=[]
 for cut,mask in [('all',f>0),('clean',clear),('clean_ADJ',clear),('wide',clear&(ac>1.77)&(al>.6)),('ungated',v('gate0')==8),('fov1',clear&(f==1)),('fov2',clear&(f==2)),('lowbg',clear&(v('bg')<np.median(v('bg'))))]:
  M=nuisance if cut=='clean_ADJ' else Z
  for key in ['D_al','A_al','delta_al','dvar_al','D_core','A_core','delta_core']:
   Y=v(key);m=mask&np.isfinite(Y)
   def est(m):
    b=np.linalg.lstsq(M[m],Y[m],rcond=None)[0]
    return np.array([b[0],np.hypot(*b[1:3]),np.rad2deg(np.arctan2(b[2],b[1]))/2%180,np.cos(2*np.deg2rad(axis))*b[1]+np.sin(2*np.deg2rad(axis))*b[2]])
   b=est(m);b1=np.array([est(m&(G!=j))for j in np.unique(G[m])]);b1[:,2]=(b1[:,2]-b[2]+90)%180-90
   se=np.sqrt(len(b1)-1)*np.std(b1,axis=0)
   rows.append(dict(cut=cut,series=key,n=sum(m),n_ccd=sum(v(key+'_n')[m]),mean=b[0],amp=b[1],amp_err=se[1],axis=b[2],axis_err=se[2],along_ipd=b[3],along_ipd_se=se[3]))
 save('image_axis.csv',rows)
 print('all, high IPD, flag64, both',len(out),sum(v('ipd')>.09),sum(v('flag64')>0),sum((v('ipd')>.09)&(v('flag64')>0)))
if __name__=='__main__':axisfit(process())
