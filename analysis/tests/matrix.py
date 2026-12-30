"""Profile one parameter at a time; compare every primary clock to every foreign orbit."""
from check import *
def readcohort(path):
 with (D.parent/'cohort'/path).open() as f:return list(csv.DictReader(f))
def profile():
 tab=[]
 for series in (0,1):
  data,t,y,X,g,err=group(series)
  for tag,mask in [('all',allrv),('clean',clean)]:
   aa=k(mask)*conv
   for mode in ('equal','error','error12'):
    se={'equal':np.ones_like(err),'error':col(data,'err_s'),'error12':err}[mode]
    R=resid(X/se[:,None])
    yy=R@(y/se);q=R@(z(t)*aa/se)
    scale=q@yy/(q@q);vscale=(1/(q@q))**.5
    if mode=='equal':vscale*=np.linalg.norm(yy-q*scale)/(len(t)-3)**.5
    opt=least_squares(lambda x:yy-R@(z(t,-x[0])*aa/se),[0.])
    dphi=np.rad2deg(1/np.linalg.norm(opt.jac))
    if mode=='equal':dphi*=np.linalg.norm(opt.fun)/(len(t)-3)**.5
    tab.append(dict(series=series,rv=tag,weight=mode,ratio_fixed_phase=scale,se_ratio=vscale,periastron_shift_deg=np.rad2deg(opt.x[0]),se_epoch_shift_deg=dphi))
 save('conditional',tab)
 print(tab[0])
 # A check of the independently communicated rounded reconstruction. The original science inputs above remain unrounded.
 o=np.array([-72,-120,124,258,-62,-62,-65])
 z0=np.array([-72,-107,112,246,-57,-78,-43])
 print('Rounded reconstruction RMS in seconds',rms(o-z0))
def external():
 other=read('foreign')
 ids={a['gaia_dr4_source_id'] for a in other}
 p=col(other,'P_out')[:,None];e=col(other,'e_out')[:,None];w=np.deg2rad(col(other,'omega_out_deg'))[:,None]
 t0=col(other,'t_periastron_bjd')[:,None]-2457000.
 inp=readcohort('input/timing.csv')
 result=[]
 for row in readcohort('results/primary.csv'):
  data=[r for r in inp if r['tic']==row['tic'] and r['secondary']=='0']
  y=col(data,'delta_s');t=col(data,'btjd')
  X=np.c_[y*0+1,col(data,'cycle')/1000]
  R=resid(X)
  # Exclude an identical source if a target was also in the external data release.
  exclude=np.array([r['gaia_dr4_source_id']!=row['source_id'] for r in other])
  shape=basis(2*pi*(t-t0)/p,e,w)[exclude]@R
  orbit=shape@(R@y)/(shape**2).sum(1)
  error=rms(R@y-orbit[:,None]*shape)
  hits=int((error<=float(row['own_s'])+1e-8).sum())
  result.append(dict(tic=row['tic'],hits=hits,total=len(error),fraction=hits/len(error),excluded_self=int((~exclude).sum())))
 save('external20',result)
 print('Self matches',sum(x['excluded_self']for x in result))
if __name__=='__main__':profile();external()
