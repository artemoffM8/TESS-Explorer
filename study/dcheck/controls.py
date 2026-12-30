"""Competing explanations for AL, held-out RV and paired equal-profile line model."""
import spectra as sp
from astrometry import *
from scipy.optimize import least_squares
def dr3():
 L=[x for x in gzip.decompress(Path('dr3.gz').read_bytes()).decode().splitlines() if x and not x.startswith('#')]
 selected=[]
 for r in csv.DictReader([L[0]]+L[3:],delimiter='\t'):
  if r['Source'] in [a['source_id'],d['source_id']]:
   selected.append({k:r[k].strip() for k in ['Source','Gmag','RUWE','Plx','e_Plx','pmRA','pmDE','IPDgofha','IPDgofhp','IPDfmp','RV','RVchi2']})
 save('dr3.csv',selected)
def axes():
 side=np.median(np.rad2deg(np.arctan2(ac,al)+h)%180)
 make=lambda ax:np.c_[H[:,0],np.cos(2*(h-np.deg2rad(ax)))]
 out=[]
 for label,m in [('all',allm),('ipd_lt_0.09',ipd<.09),('ac_gt_1.77',abs(ac)>1.77),('early',t<=0),('late',t>0)]:
  for what,v in [('scatter',V('scatter')),('centroid',y)]:
   for axisname,mat in [('null',H[:,[0]]),('ABC',make(side)),('IPD',make(axis)),('free',H)]:
    xx=mat if what=='scatter' else np.c_[X,mat*F[:,None]]
    b,r=fit(xx,v,m); hold=np.full(n,np.nan); phases=[]
    todeg=lambda b:np.rad2deg(np.arctan2(b[-1],b[-2]))/2%180
    for g in np.unique(group[m]):
     l,r1=fit(xx,v,m&(group!=g));hold[group==g]=r1[group==g]
     if axisname=='free':phases.append(todeg(l))
    q=dict(cut=label,data=what,axis=axisname,abc_pa=side,n=m.sum(),rms=rms(r[m]),cv_rms=rms(hold[m]))
    if axisname=='free':
     q.update(pa=todeg(b),jk_pa=np.std((np.array(phases)-todeg(b)+90)%180-90)*np.sqrt(len(phases)-1))
    out.append(q)
 save('axes.csv',out)
def intervals():
 measures=[]
 for k,m in [('all',sp.cuts['all']),('clean',sp.clean)]:
  # Constrain only that each component has non-negative narrow cores and wings
  # via post-fit checks. Explore an identical-line equal-light twin at fixed split.
  p,c,_,ystack,ww=sp.solve(m)
  for delta in [0,2,5,10,15,20,25,30,35,40,50,60,80]:
   def calc(par):
    Q=(sp.profile(sp.vel+delta/2,par)+sp.profile(sp.vel-delta/2,par))/2
    b=np.linalg.lstsq(ww[:,None]*Q,ww*ystack,rcond=None)[0]
    return (Q@b-ystack)*ww,b
   opts=[least_squares(lambda p:calc(p)[0],seed,bounds=([-25,7,30],[45,32,115]))for seed in [p,[12,10,90],[12,24,55]]]
   o=min(opts,key=lambda o:o.cost);r,b=calc(o.x)
   if not delta:base=r@r
   measures.append(dict(cut=k,split=delta,delta_chi2=r@r-base,gamma=o.x[0],sigma=o.x[1],wing=o.x[2],min_absorption_depth=b[6:].min()))
 save('twins.csv',measures)
def rv_alias():
 p=float(next(r for r in read('trials.csv') if r['name']=='rv_clean')['p_d'])
 w=1/sp.e;v=sp.v
 out=[]
 for label,period in [('best_clean',p),('abc1',2.03780953279),('abc2',378.2865922812)]:
  q=np.pi*2*sp.tr/period
  Z=np.c_[np.ones(len(q)),np.cos(q),np.sin(q)]
  for tr_k,te_k in [('clean','deblended'),('all','all')]:
   tr=sp.cuts[tr_k];te=sp.cuts[te_k];b,r=fit(Z,sp.v,tr,sp.e)
   rv0=np.average(sp.v[tr],weights=w[tr]**2)
   out.append(dict(hypothesis=label,period=period,train=tr_k,evaluate=te_k,n_train=sum(tr),n_evaluate=sum(te),semiamp=np.hypot(*b[1:]),train_dc=rv0,null_chi2=sum(((v[te]-rv0)*w[te])**2),fit_chi2=sum((r[te]*w[te])**2)))
 save('rv_alias.csv',out)
if __name__=='__main__': axes();intervals();rv_alias();dr3()
