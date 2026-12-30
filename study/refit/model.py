"""TIC 311699919. One outer Keplerian orbit observed in angle, velocity and light time."""
from prepare import *
from scipy.optimize import least_squares
from scipy.constants import c,astronomical_unit
from astropy.constants import GM_sun,R_sun
import json
O=D/'results';O.mkdir(exist_ok=True)
def load(name):return read(I/(name+'.csv'))
def col(rows,name):return np.array([float(r[name]) if r[name] not in ('',None) else np.nan for r in rows])
def rms(x):return np.sqrt(np.mean(np.square(x)))
def save(name,rows):write(O/(name+'.csv'),rows)
def summary(name,data):
    (O/(name+'.json')).write_text(json.dumps(data,indent=2,ensure_ascii=False,default=lambda x:x.item(),allow_nan=False))
DAY=86400.;CL=c/1.e3;AU=astronomical_unit/1000;RS=R_sun.value/1e3;GM=GM_sun.value/1.e9
TCB=1/(1-1.550519768e-8)
orb=load('orbits')[0];source=load('gaia_source')[0]
ga=load('al_transits');rv=load('separated');oc=load('oc');seed=load('seeds')[0]
rvgeo={r['transit_id']:r for r in load('rvs_geometry')}
t0=float(seed['t0']);p0=float(seed['p']);phi0=float(seed['phase2'])
gt=col(ga,'btjd');tt=col(oc,'btjd');rt=col(rv,'btjd')
T=np.r_[gt,tt,rt];m=len(gt);l=m+len(tt)
nss=col(ga,'nss')==1;ang=np.deg2rad(col(ga,'scan_angle'))
east,north=np.sin(ang),np.cos(ang)
proj=np.c_[east,north,east*col(ga,'t_tcb')/365.25,north*col(ga,'t_tcb')/365.25]
par=col(ga,'pf');gy=col(ga,'y');gs=col(ga,'sigma_mas')
fluxchange=np.nan_to_num(col(ga,'g_ref_over_flux_minus1'),nan=0)
fl=col(oc,'secondary');cycles=col(oc,'cycle')+fl*phi0
yd=col(oc,'delta_s');sd=np.hypot(col(oc,'err_s'),12.)
v1,v2=col(rv,'v1'),col(rv,'v2')
clear=(col(rv,'blend')==0)
clean_geom=np.array([r['transit_id'] in rvgeo and float(rvgeo[r['transit_id']]['across_as'] or '0')**2>1.77**2 for r in rv])
ga_clear=np.abs(3.672*np.sin(ang-np.deg2rad(51.0076)))>1.77
keys='P e tau omega inc node parallax a0 K12 K3 K1 g1 g2 epoch drift sec'.split()
# omega and inclination, node in deg. tau in BTJD. TDB periods. Epoch and period offsets in seconds.
initial=np.array([378.28,.16,832.52,34.52,101.74,94.98,2.211,.414,21.,27.,85.,13.,-12.,-280.,.065,10.])
lower=np.array([330,.001,555,-235,60,35,1.6,.01,2,1,50,-60,-100,-1500,-1,-350])
upper=np.array([435,.60,1100,300,140,165,3.,.85,45,65,125,80,95,900,1,350])
def basis(p,t):
    period,e,peri,w,i,node=p[:6]
    w,i,node=np.deg2rad((w,i,node))
    a=2*np.pi*(t-peri)/period
    q=a+e*np.sin(a)
    for it in range(6):q-=(q-e*np.sin(q)-a)/(1-e*np.cos(q))
    S,C=np.sin(q),np.cos(q)
    b=np.sqrt(1-e*e)
    x=C-e;y=b*S
    h=x*np.cos(w)-y*np.sin(w)
    z=x*np.sin(w)+y*np.cos(w)
    E=np.sin(node)*h+np.cos(node)*np.cos(i)*z
    N=np.cos(node)*h-np.sin(node)*np.cos(i)*z
    # z and velocity defined positive away from the observer.
    delay=z*period*DAY*b/(2*np.pi*CL)
    vel=b*(b*C*np.cos(w)-S*np.sin(w))/(1-e*C)
    return E,N,delay,vel
def stellar(p,sign=-1,i_in=78.):
    P,e,tau,w,inc,node,px,a0,A,B,K1,g1,g2,ep,dp,shift=p
    pin=p0+dp/DAY;sin=np.sin(np.deg2rad(inc));si=np.sin(np.deg2rad(i_in))
    a_rel=(A+B)*P*DAY*np.sqrt(1-e*e)/(2*np.pi*sin*AU)
    mass=(a_rel*AU)**3*(2*np.pi/(P*DAY))**2/GM
    ratio=A/(A+B);beta=ratio-sign*a0/px/a_rel
    M3=ratio*mass;M12=mass-M3
    f=pin*DAY*K1**3/(2*np.pi*GM)
    M2=(f*M12**2)**(1/3)/si;M1=M12-M2
    ai=(GM*M12*(pin*DAY/(2*np.pi))**2)**(1/3)/RS
    return dict(period=P,e=e,peri=tau,omega=w,inclination=inc,node_AB=(node+(180 if sign<0 else 0))%360,parallax=px,distance=1e3/px,photocentre=a0,pi_mas=px,a_out_AU=a_rel,pericentre_AU=a_rel*(1-e),a_in_Rsun=ai,a_in_AU=ai*RS/AU,ratio_a=a_rel*AU/(ai*RS),M_total=mass,M12=M12,M3=M3,M1=M1,M2=M2,B=ratio,beta=beta,K12=A,K3=B,K1=K1,K2=K1*M1/M2,g_primary=g1,g_broad=g2,i_in=i_in,p_in=pin,ep_in=t0+ep/DAY,sec_shift=shift+(phi0-.5)*pin*DAY,clock_amplitude=A*np.sqrt(1-e**2)*P*DAY/(2*np.pi*CL))
def rvin(p,t):
    E,N,d,v=basis(p,t)
    return -np.sin(2*np.pi*((t-t0)-(p[13]+d*p[8])/DAY)/(p0+p[14]/DAY))
