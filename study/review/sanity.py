"""Independent sanity checks, including explicit signs and a conditional photocentre bias."""
from pathlib import Path
import numpy as np, json, csv, os
os.chdir(Path(__file__).resolve().parent)
P=json.loads(Path('system.json').read_text()); abc,D=P['pair'];f=P['free']
AU=149597870.7;GM=1.3271244e11;year=365.25*86400
def basis(data):
 a,d=np.deg2rad([data['ra'],data['dec']]); east=np.array([-np.sin(a),np.cos(a),0])
 out=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
 return np.array([east,np.cross(out,east),out])
X,Y=map(basis,(abc,D));direction=X@Y[2];theta=np.arctan2(np.linalg.norm(direction[:2]),direction[2])
px=.5*(abc['parallax']+D['parallax'])
rho=theta*180/np.pi*3600;sep=rho*1000/px
r=np.array([*direction[:2],0]);r*=sep/np.linalg.norm(r)
def vel(p,gamma):return np.array([p['pmra']*AU/year/px,p['pmdec']*AU/year/px,gamma])
mass=sum(P['masses']);rows=[]
for desc,gamma in [('profile',f['g_primary']),('catalog',abc['radial_velocity'])]:
 for frame in ['parallel','rotated']:
  vD=vel(D,D['radial_velocity'])
  v=(vD if frame=='parallel' else X@Y.T@vD)-vel(abc,gamma)
  h=np.cross(r,v);i=np.rad2deg(np.arccos(-h[2]/np.linalg.norm(h)))
  v0=np.linalg.norm(v);vesc=np.sqrt(2*GM*mass/(sep*AU))
  rows.append(dict(case=desc,frame=frame,pa_deg=np.rad2deg(np.arctan2(*r[:2])),rho_arcsec=rho,sep_au=sep,vr_kms=v[2],vt_kms=np.linalg.norm(v[:2]),v_kms=v0,vesc_kms=vesc,i_visual=i,i_plus_z=180-i,min_mass=mass*(v0/vesc)**2,max_depth_au=sep*np.sqrt((vesc/v0)**4-1) if vesc>v0 else None))
def store(name,rows):
 with open(name+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
store('wide_check',rows)
# The derivative of the positive-away light time must equal positive-away velocity divided by c.
period=f['period']*86400.;e=f['e'];omega=np.deg2rad(f['omega']);K=f['K12']
A=K*period*np.sqrt(1-e*e)/(2*np.pi*299792.458)
E=np.linspace(0,2*np.pi,10001);t=period/(2*np.pi)*(E-e*np.sin(E))
b=np.sqrt(1-e*e);nu=np.arctan2(b*np.sin(E),np.cos(E)-e)
delay=A*((np.cos(E)-e)*np.sin(omega)+b*np.sin(E)*np.cos(omega))
RV=K*(np.cos(nu+omega)+e*np.cos(omega))
massABC=(K+f['K3'])**3*b**3*period/(2*np.pi*GM*np.sin(np.deg2rad(f['inclination']))**3)
dev=max(abs(299792.458*np.gradient(delay,t,edge_order=2)-RV))
assert dev<.0001 and abs(massABC-3.45229)<.0001
print('LTTE coefficient, half range, derivative max discrepancy km/s, ABC mass',A,np.ptp(delay)*.5,dev,massABC)
# Deliberately hypothetical scales, no fit to D. Major-axis separation at reference time.
tab=[]
y=np.linspace(-2.5,2.5,10001);B=np.c_[np.ones(len(y)),y]
for a in [15.,24.,40.]:
 for offset in [0.,.05,.10,.15]:
  total=2.4;speed=np.sqrt(GM*total/(AU*a));period=2*np.pi*a*AU/speed/year
  track=offset*px*a*np.c_[np.cos(2*np.pi*y/period),np.sin(2*np.pi*y/period)]
  p=np.linalg.lstsq(B,track,rcond=None)[0];res=track-B@p
  tab.append(dict(a_au=a,mass_solar=total,delta_mass_light=offset,P_years=period,relative_kms=speed,photocentre_kms=offset*speed,linear_pm_masyr=np.linalg.norm(p[1]),rms2D_mas=np.sqrt(np.mean(np.sum(res*res,axis=1)))))
store('scales',tab)
