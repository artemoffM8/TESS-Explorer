"""Fit the D component independently. Do not mix in flux from ABC."""
from pre import *
from scipy.optimize import minimize_scalar, least_squares, brentq
D=np.load('observations.npz')
tr=Time(2455197.5,D['n_obs_time_rv'],format='jd',scale='tcb').tdb.jd-2457000
v=D['n_radial_velocity'].astype(float);e=D['n_radial_velocity_error'].astype(float)
flag=D['n_flags'];fov=1+((D['n_ids'].astype(np.int64)>>15)&3)
blocks=np.cumsum(np.r_[True,np.diff(tr)>2]); clean=flag==0
align={r['transit_id']:r['ac'] for r in R}
cross=np.array([align.get(id,np.nan) for id in D['n_ids']])
cuts={'all':np.ones(len(tr),bool),'clean':clean,'deblended':~clean,'fov1':fov==1,'fov2':fov==2,'wide':abs(cross)>1.77}
def summary(key,m):
 u,y,s=tr[m],v[m],e[m];w=1/s**2
 b=np.average(y,weights=w)
 r=y-b;c2=sum((r/s)**2)
 def profile(q):
  var=s*s+q*q
  return sum((y-np.average(y,weights=1/var))**2/var+np.log(var))
 j=minimize_scalar(profile,bounds=(0,30),method='bounded').x
 jmax=brentq(lambda q:profile(q)-profile(j)-2.706,j,60)
 d=(u-np.average(u,weights=w))/365.25
 slope=sum(w*d*y)/sum(w*d*d)
 return dict(cut=key,n=m.sum(),span_days=np.ptp(u),mean=b,mean_err=1/np.sqrt(w.sum()),rms=rms(y-y.mean()),med_error=np.median(s),chi2=c2,dof=m.sum()-1,p_const=chi2.sf(c2,m.sum()-1),slope_yr=slope,slope_se=1/np.sqrt(sum(w*d*d)),extra_prof=j,jitter95=jmax)
# Gaia RVS wavelengths in vacuum. Fit the unshifted, barycentric spectral snapshots.
w=D['wave'].astype(float)
centers=[850.035,854.444,866.452]
coords=299792.458*np.log(w[None,:]/np.array(centers)[:,None])
ls,px=np.where(abs(coords-11.4)<200.)
vel=coords[ls,px]; L=np.eye(3)[ls];u=vel/200
Y=1-D['n_flux'][:,px].astype(float)
E=D['n_flux_error'][:,px].astype(float)
W=np.where(np.isfinite(Y*E)&(E>0),1/E**2,0.)
Y=np.nan_to_num(Y)
def profile(x,par):
 g,s,b=par
 di=x-g
 return np.c_[L,L*u[:,None], L*np.exp(-.5*(di/s)**2)[:,None], L/(1+(di[:,None]/b)**2)]
def meanprofile(m):
 wt=W[m].sum(axis=0)
 return (Y[m]*W[m]).sum(axis=0)/np.maximum(wt,1e-8),np.sqrt(wt)
def solve(m):
 y,ww=meanprofile(m)
 def calc(par):
  X=profile(vel,par)
  co=np.linalg.lstsq(ww[:,None]*X,y*ww,rcond=None)[0]
  return X@co,co
 o=least_squares(lambda p:(calc(p)[0]-y)*ww,[11,14,55],bounds=([-25,7,30],[45,32,115]))
 pred,c=calc(o.x)
 return o.x,c,pred,y,ww
def details(m):
 p,c,pred,y,ww=solve(m)
 # Project out the fitted single-star model and local derivatives in each spectrum stack.
 X=profile(vel,p)
 J=np.column_stack([X]+[(profile(vel,p+z)@c-pred)*100 for z in np.eye(3)*.01])
 Q=np.linalg.qr(ww[:,None]*J,mode='reduced')[0]
 # Search a common, displaced Gaussian Ca triplet. Depth convention = deepest line.
 shifts=np.r_[-155:-54:2,55:156:2]
 T=np.array([np.exp(-.5*((vel-p[0]-sh)/sig)**2)*np.array([.65,1,.95])[ls] for sig in [13.,21.] for sh in shifts])
 TT=T*ww[None,:]; Z=TT-(TT@Q)@Q.T
 norm=np.linalg.norm(Z,axis=1); normalized=Z/norm[:,None]
 r=(y-pred)*ww
 score=normalized@r
 # Cluster sign flips of epoch residuals, keeping lines and neighbouring pixels together.
 C=blocks[m];per=W[m]*(Y[m]-pred)/np.maximum(ww,1e-8)
 U=np.stack([per[C==k].sum(axis=0) for k in np.unique(C)])
 rng=np.random.default_rng(311699918)
 flips=rng.choice([-1.,1.],size=(5000,len(U)))
 nul=flips@(U@normalized.T); top=nul.max(axis=1)
 ix=np.argmax(score)
 # Fixed template injection in the tangent approximation with solar-like Ca depth ratios.
 data=[]
 for i in [int(np.argmin(abs(shifts-x))) for x in [-101,101]]:
  sim=nul[:,i]
  for depth in [.02,.04,.06,.10]:
   pwr=np.mean(sim+norm[i]*depth>np.quantile(top,.95))
   data.append(dict(shift=shifts[i],sigma=13,depth=depth,power=pwr))
 pks=dict(shift=np.tile(shifts,2)[ix],secondary_sigma=[13,21][ix//len(shifts)],depth=score[ix]/norm[ix],score=score[ix],q95=np.quantile(top,.95),p_search=(1+sum(top>=score[ix]))/(1+len(top)))
 return pks,data
def outputs():
 save('rv_summary.csv',[summary(k,m) for k,m in cuts.items()])
 rows=[];coadds=[];injections=[];curves=[]
 for k,m in cuts.items():
  p,c,pred,y,ww=solve(m)
  par=np.array([solve(m&(blocks!=b))[0] for b in np.unique(blocks[m])]);err=np.std(par,axis=0)*np.sqrt(len(par)-1)
  row=dict(cut=k,n=m.sum(),gamma=p[0],gamma_jack=err[0],sigma=p[1],sigma_jack=err[1],wing=p[2],wing_jack=err[2],chi2=sum(((pred-y)*ww)**2),dof=sum(ww>0)-15)
  peaks,power=details(m);row.update(peaks);rows.append(row)
  injections.extend([dict(cut=k,**val)for val in power])
  for i in range(len(vel)):coadds.append(dict(cut=k,wave=w[px[i]],line_nm=centers[ls[i]],vel=vel[i],flux=1-y[i],model=1-pred[i],error=1/ww[i] if ww[i]>0 else None))
  if k!='all':continue
  # Empirical per-scan velocities, local model with widths and depths held fixed.
  for i in range(len(v)):
   def loss(g):
    r=Y[i]-profile(vel,(g,p[1],p[2]))@c
    A=L*np.sqrt(W[i])[:,None]
    r=r*np.sqrt(W[i]);r-=A@np.linalg.lstsq(A,r,rcond=None)[0]
    return np.dot(r,r)
   g=minimize_scalar(loss,bounds=(-40,60),method='bounded').x
   curves.append(dict(transit_id=D['n_ids'][i],btjd=tr[i],fov=fov[i],flag=flag[i],ac=cross[i],rv=v[i],rv_se=e[i],gamma_ca=g,snr=D['n_expected_sig_to_noise'][i]))
 save('rv.csv',curves); save('lines.csv',rows);save('coadd.csv',coadds);save('injections.csv',injections)
if __name__=='__main__':outputs()
