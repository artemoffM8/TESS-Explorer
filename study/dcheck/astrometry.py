from pre import *
group=np.cumsum(np.r_[True,np.diff(t)>2])
G=H*F[:,None]
B=np.c_[M,H]
pol=np.c_[U*(t[:,None]/365.25)**2]
r5=fit(X)[1];rf=fit(M)[1];rb=fit(B)[1]
phi=lambda b:np.rad2deg(np.arctan2(b[7],b[6]))/2%180
axis=float(d['ipd_gof_harmonic_phase'])
z=abs((ph-axis+90)%180-90)
s0=np.hypot(s,.05)
allm=np.ones(n,bool)
def model_table():
 rows=[]
 im=np.load("images.npz"); safe_ids=im["D_id"][((im["D_gate"]&64)==0).all(axis=1)]
 good=np.isin(V("transit_id").astype(np.int64),safe_ids)&(ipd<.09)
 for sel,m in [('all',allm)]+[(f'ac_gt_{v}',abs(ac)>v) for v in [.5,1,1.77,2.4]]+[('ac_lt_1.77',abs(ac)<1.77),('ipd_lt_0.09',ipd<.09),('image_clean',good),('early',t<=0),('late',t>0),('all_w',allm)]:
  e=s0 if sel=='all_w' else np.ones(n)
  for tag,A in [('5p',X),('5p_accel',np.c_[X,pol]),('5p_fov',np.c_[X,F]),('5p_angle',np.c_[X,H]),('5p_color',np.c_[X,col]),('5p_fov_angle',M),('both',B),('both_accel',np.c_[B,pol])]:
   b,r=fit(A,m=m,e=e)
   loo=np.full(n,np.nan);axes=[];bvec=[]
   for g in np.unique(group[m]):
    b1,r1=fit(A,m=m&(group!=g),e=e);loo[group==g]=r1[group==g]
    bvec.append(b1[2:5])
    if A.shape[1]>=8:axes.append(phi(b1))
   row=dict(cut=sel,model=tag,n=m.sum(),groups=len(np.unique(group[m])),rms=rms(r[m]),cv_rms=rms(loo[m]),plx=b[4],pmra=b[2],pmdec=b[3])
   if tag in ['5p_fov_angle','both','both_accel']:
    row.update(fov_dc=b[5],fov_amp=np.hypot(*b[6:8]),fov_axis=phi(b),jack_axis=np.std((np.array(axes)-phi(b)+90)%180-90)*np.sqrt(len(axes)-1))
   cov=np.cov(np.array(bvec).T,ddof=0)*(len(bvec)-1)
   der=np.sqrt(np.diag(cov));c=cov/np.outer(der,der)
   row.update(pmra_err=der[0],pmdec_err=der[1],plx_err=der[2],rho_ra_dec=c[0,1],rho_ra_plx=c[0,2],rho_dec_plx=c[1,2])
   rows.append(row)
   if tag in ['5p','5p_fov_angle','both']:print(sel,tag,*[round(row[k],3) for k in ['n','rms','cv_rms','plx','pmra','pmdec','fov_axis','jack_axis'] if k in row])
 save('models.csv',rows)
def projected():
 rows=[]
 for j in np.arange(0,90,15):
  m=(z>=j)&(z<j+15)
  rows.append(dict(from_deg=j,to_deg=j+15,n=m.sum(),rms5=rms(r5[m]),mean_signed=np.mean(r5[m]*F[m]),median_scatter=np.median(V('scatter')[m]),rms_both=rms(rb[m])))
 save('direction.csv',rows)
 for i,r in enumerate(R):r.update(group=group[i],res5=r5[i],res_fov=rf[i],res_both=rb[i],axis_dist=z[i])
 save('al.csv',R)
 # Same-direction, opposite-FoV pairs. Use no transit more than once.
 pairs=[]
 for i in range(n-1):
  if t[i+1]-t[i]>.20 or F[i+1]==F[i] or abs((ph[i+1]-ph[i]+180)%360-180)>1:continue
  if pairs and pairs[-1]['second']==R[i]['transit_id']:continue
  pairs.append(dict(first=R[i]['transit_id'],second=R[i+1]['transit_id'],dt_hrs=24*(t[i+1]-t[i]),dtheta_deg=abs((ph[i+1]-ph[i]+180)%360-180),axis_dist=z[i],min_ac=min(abs(ac[i:i+2])),f2_minus_f1=F[i]*(r5[i]-r5[i+1]),corrected=F[i]*(rf[i]-rf[i+1])))
 save('pairs.csv',pairs)
 for lo in [0,1.77]:
  for j,k in [(0,45),(45,90)]:
   v=[p['f2_minus_f1'] for p in pairs if j<=p['axis_dist']<k and p['min_ac']>=lo]
   print(lo,j,len(v),np.median(v),sum(x>0 for x in v))
if __name__=='__main__': model_table();projected()
