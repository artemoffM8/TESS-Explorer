"""Circular trials, cluster-wild false alarm control, including frequency selection."""
from astrometry import *
def search(name,t,design,data,z,err,period_range,seed=9313476,k=2500):
 g=np.cumsum(np.r_[True,np.diff(t)>2])
 n=len(t)
 q=np.linalg.qr(design/err[:,None],mode='reduced')[0]; y=data/err
 r=y-q@(q.T@y); yf=float(r@r)
 rng=np.random.default_rng(seed)
 signs=rng.choice([-1.,1.],size=(max(g)+1,k))
 flips=signs[g]*r[:,None]; flips-=q@(q.T@flips)
 flips/=np.linalg.norm(flips,axis=0)
 f=np.arange(1/period_range[1],1/period_range[0],1/(6*np.ptp(t)))
 res=[];top=np.zeros(k); h=2*z.shape[1]
 for b in range(0,len(f),512):
  a=(2*np.pi*f[b:b+512,None]*t[None,:])[:,:,None]
  w=np.concatenate([np.cos(a)*z,np.sin(a)*z],axis=2)/err[None,:,None]
  w-=q@(q.T@w)
  j=np.linalg.qr(w,mode='reduced')[0].transpose(0,2,1).reshape(-1,n)
  res.extend((j@r).reshape(-1,h).__pow__(2).sum(axis=1)/yf)
  s=j@flips
  top=np.maximum(top,(s*s).reshape(-1,h,k).sum(axis=1).max(axis=0))
 peaks=[];res=np.array(res)
 for idx in np.argsort(-res):
  if any(abs(f[idx]-v)<1/np.ptp(t) for v in peaks):continue
  peaks.append(f[idx])
  if len(peaks)==5:break
 best=max(res)
 row=dict(name=name,n=n,n_blocks=int(max(g)),n_trials=len(f),min_d=period_range[0],max_d=period_range[1],p_d=1/f[res.argmax()],peak=best,bootstrap=k,p_scan=(1+sum(top>=best))/(k+1),q95_scan=np.quantile(top,.95),other_peaks_d=' '.join('%.7g'%(1/v) for v in peaks[1:]))
 print(row,flush=True)
 return row
if __name__=='__main__':
 runs=[]
 for key,A,m in [('al_raw',X,allm),('al_fov',B,allm),('al_fov_ipd',B,ipd<.09),('al_fov_ac',B,abs(ac)>1.77)]:
  runs.append(search(key,t[m],A[m],y[m],U[m],np.ones(sum(m)),[2.,5000.]))
 D=np.load('observations.npz')
 tr=Time(2455197.5,D['n_obs_time_rv'],format='jd',scale='tcb').tdb.jd-2457000
 v=D['n_radial_velocity'];e=D['n_radial_velocity_error']
 for key,m in [('rv_all',v> -1e20),('rv_clean',D['n_flags']==0)]:
  runs.append(search(key,tr[m],np.ones((sum(m),1)),v[m],np.ones((sum(m),1)),e[m],[.5,5000.]))
 save('trials.csv',runs)
