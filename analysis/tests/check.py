"""TIC 311699919. Tests on released sector medians and out-of-block velocities.
Python 3.11+, numpy, scipy. Run from any directory. No network or Gaia API needed.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import csv
D=Path(__file__).resolve().parent
O=D/'results';O.mkdir(exist_ok=True)
def read(name):
 with (D/'input'/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,rows):
 with (O/(name+'.csv')).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def col(rows,key):return np.array([float(i[key]) for i in rows])
def rms(q):return np.sqrt(np.mean(q*q,axis=-1))
pi=np.pi
orb=read('orbits')[0];seed=read('seeds')[0]
P=float(orb['period'])*(1-1.550519768e-8)
E=float(orb['eccentricity']);W=np.deg2rad(float(orb['arg_periastron']));T=float(orb['tperi_btjd'])
rv=read('blind_velocities')
tr=col(rv,'btjd');vr=col(rv,'v12')
f=2*pi*(tr-float(seed['t0']))/float(seed['p'])
Xv=np.c_[np.ones_like(f),np.sin(f),np.cos(f)]
block=col(rv,'block')
def basis(m,e=E,w=W,velocity=False):
 m=(m+pi)%(2*pi)-pi
 a=m+e*np.sin(m)
 for _ in range(5 if np.max(e)<0.4 else 13):
  a-=(a-e*np.sin(a)-m)/(1-e*np.cos(a))
 assert np.max(abs(a-e*np.sin(a)-m))<3.e-12
 b=np.sqrt(1-e*e)
 if velocity:return b*(b*np.cos(a)*np.cos(w)-np.sin(a)*np.sin(w))/(1-e*np.cos(a))
 return (np.cos(a)-e)*np.sin(w)+b*np.sin(a)*np.cos(w)
def z(t,phase=0):return basis(2*pi*(t-T)/P+phase)
def v(t,phase=0):return basis(2*pi*(t-T)/P+phase,velocity=True)
conv=86400*P*np.sqrt(1-E*E)/(2*pi*299792.458)
def resid(X):return np.eye(len(X))-X@np.linalg.pinv(X)
def est(X,y):return np.linalg.lstsq(X,y,rcond=None)[0]
def k(rvsel):
 return est(np.c_[Xv,v(tr)][rvsel],vr[rvsel])[-1]
allrv=tr==tr;clean=col(rv,'clean')==1
K=k(allrv);A=K*conv
assert abs(K-20.820382750396966)<1.e-7
def jack(vals):
 q=np.array(vals);return np.sqrt((len(q)-1)*np.mean((q-q.mean(axis=0))**2,axis=0))
def group(j):
 t=[r for r in read('oc') if int(r['secondary'])==j]
 x=col(t,'cycle')/1000
 return t,col(t,'btjd'),col(t,'delta_s'),np.c_[x*0+1,x],col(t,'group'),np.hypot(col(t,'err_s'),12.)
def project(X,g):
 # Out-of-season residual operator with sqrt weights so the seven-value
 # ordinary RMS is exactly the equal-season score.
 H=np.eye(len(X))
 for season in np.unique(g):
  q=g==season
  H[np.ix_(q,~q)]-=X[q]@np.linalg.pinv(X[~q])
  H[q]*=np.sqrt(len(g)/(len(np.unique(g))*q.sum()))
 return H
def align():
 rows=[];clocks=[]
 for j in (0,1):
  data,t,y,X,g,err=group(j);R=resid(X)
  for sample,mask in [('all',allrv),('clean',clean)]:
   K0=k(mask);a0=K0*conv
   sk=jack([k(mask&(block!=b)) for b in np.unique(block[mask])])
   def vfit(m):
    def residual(p):
     q=vr[m]-p[0]*v(tr[m],p[1])
     return q-Xv[m]@est(Xv[m],q)
    return least_squares(residual,[K0,0.],ftol=1.e-13,xtol=1.e-13).x
   vk,vd=vfit(mask)
   ek,ed=jack([vfit(mask&(block!=b)) for b in np.unique(block[mask])])
   for weight in ['equal','error','error12']:
    sigma={'equal':np.ones_like(t),'error':col(data,'err_s'),'error12':err}[weight]
    Y=y/sigma;XX=X/sigma[:,None];M=resid(XX)
    def optimize(p):return M@(Y-a0*p[0]*z(t,p[1])/sigma)
    sol=least_squares(optimize,[1.,0.],ftol=1.e-13,xtol=1.e-13)
    ratio,phase=sol.x
    cov=np.linalg.inv(sol.jac.T@sol.jac)
    if weight=='equal':cov*=np.sum(sol.fun**2)/(len(t)-4)
    dr,dp=np.sqrt(np.diag(cov))
    fixed=z(t)/sigma
    r0=(M@fixed)@(M@Y)/np.sum((M@fixed)**2)/a0
    Y1=y-a0*z(t)
    pred=R@y-R@Y1
    rows.append(dict(series=j,rv=sample,weight=weight,K=K0,K_jack=sk,A_RV_s=a0,A_jack_s=sk*conv,
     ecc_phase_deg=np.rad2deg(phase),sd_phase_deg=np.rad2deg(dp),ratio=ratio,sd_timing=dr,
     sd_ratio_with_RV=np.hypot(dr,ratio*sk/K0),correlation=cov[0,1]/(dr*dp),A_timing_s=a0*ratio,
     fixed_phase_ratio=r0,rms_both=rms(R@(y-a0*ratio*z(t,phase))),rms_fixed=rms(R@Y1),held_fixed=rms(project(X,g)@Y1),
     K_RV_phase_free=vk,K_free_jack=ek,rv_phase_deg=np.rad2deg(vd),rv_phase_jack_deg=np.rad2deg(ed),
     timing_minus_RV_deg=np.rad2deg(phase-vd),amp_ratio_RV_free=ratio*K0/vk))
    if weight=='equal' and sample=='all':
     assert np.max(abs(R@y-col(data,'oc_s')))<1.e-5
     if not j:assert abs(rms(R@Y1)-14.4112587636)<1.e-8
     for i,h in enumerate(data):
      q=g==g[i]
      test=Y1[i]-X[i]@est(X[~q],Y1[~q])
      clocks.append(dict(series=j,sector=h['sector'],observed_s=(R@y)[i],measurement_s=h['err_s'],with_floor_s=err[i],predicted_s=pred[i],residual_s=(R@Y1)[i],held_pred_s=(R@y)[i]-test,held_residual_s=test))
 save('phase',rows);save('sectors',clocks)
 for x in rows:
  if x['rv']=='all' or x['weight']=='error12':
   print(x['series'],x['rv'],x['weight'],*[round(float(x[q]),4)for q in 'ecc_phase_deg sd_phase_deg ratio sd_timing sd_ratio_with_RV A_RV_s A_jack_s rv_phase_deg rv_phase_jack_deg rms_both'.split()])
def experiment():
 data,t,y,X,g,err=group(0);R=resid(X);H=project(X,g)
 M=resid(Xv);V=M@vr
 def stats(shape,kA):
  # All shapes sampled at exactly the retained epochs. No re-folding.
  out={}
  for kind,op in [('fit',R),('held',H)]:
   yd=op@y;Z=shape@op.T
   out['fixed_'+kind]=rms(yd-A*Z)
   out['rv_'+kind]=rms(yd-kA[:,None]*Z)
   if kind=='fit':
    amp=(Z@yd)/(Z*Z).sum(1)
    out['free_fit']=rms(yd-amp[:,None]*Z)
  return out
 obs=stats(z(t)[None,:],np.array([A]))
 def test(period,shift,e=E,w=W):
  p=np.asarray(period).reshape(-1,1);u=np.asarray(shift).reshape(-1,1)
  shape=basis(2*pi*(t-T)/p+u,e,w)
  rvf=basis(2*pi*(tr-T)/p+u,e,w,True)@M.T
  ka=(rvf@V)/(rvf**2).sum(1)*np.ravel(p*np.sqrt(1-e**2))*86400/(2*pi*299792.458)
  return stats(shape,ka)
 checks=[];pairs=[]
 def collect(tag,out,foreign=None):
  for key,score in out.items():
   limit=obs[key][0];n=len(score);hits=int(np.sum(score<=limit+1.e-9))
   p=hits/n
   checks.append(dict(control=tag,statistic=key,threshold_s=limit,trials=n,hits=hits,fraction=p,independent_20=1-(1-p)**20,union_bound_20=min(1.,p*20)))
  if foreign is not None:
   for i,item in enumerate(foreign):
    pairs.append(dict(source=item['gaia_dr4_source_id'],period=item['P_out'],**{a:b[i] for a,b in out.items()}))
 def batches(p,u):
  parts=[test(p[i:i+4096],u[i:i+4096])for i in range(0,len(u),4096)]
  return {key:np.concatenate([q[key] for q in parts]) for key in parts[0]}
 n=65536
 collect('phase',batches(np.full(n,P),(np.arange(n)+.5)*2*pi/n))
 rng=np.random.default_rng(311699919)
 for name,lo,hi in [('log30_2000',30,2000),('log330_435',330,435)]:
  p=np.exp(rng.uniform(np.log(lo),np.log(hi),200000));u=rng.uniform(0,2*pi,len(p))
  collect(name,batches(p,u))
 other=read('foreign')
 assert all(r['gaia_dr4_source_id']!=orb['source_id'] for r in other)
 assert len(other)==5247
 p=col(other,'P_out');e=col(other,'e_out')[:,None];w=np.deg2rad(col(other,'omega_out_deg'))[:,None]
 dt=T-(col(other,'t_periastron_bjd')-2457000.)
 scores=test(p,2*pi*dt/p,e,w)
 collect('foreign',scores,other)
 this=(p>=330)&(p<=435)
 collect('foreign330_435',{k:v[this] for k,v in scores.items()})
 save('controls',checks);save('donors',pairs)
 for row in checks:
  print(row['control'],row['statistic'],row['hits'],row['trials'],f"{100*row['fraction']:.4f}%")
if __name__=='__main__':align();experiment()
