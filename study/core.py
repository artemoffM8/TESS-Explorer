"""Units: masses in solar masses, lengths in au, dynamical time in days, reported speeds in km/s."""
from pathlib import Path
import numpy as np,csv,json
from astropy.constants import GM_sun,R_sun,c,au
from scipy.optimize import least_squares
D=Path(__file__).resolve().parent
I=D/'input';O=D/'results';O.mkdir(exist_ok=True)
def read(fn):return list(csv.DictReader(fn.open()))
def inp(name):return read(I/(name+'.csv'))
def out(name):return read(O/(name+'.csv'))
def write(name,rows):
    with (O/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def values(r,k):return np.array([float(v[k]) for v in r])
def arr(r,names):return np.array([float(r[k]) for k in names.split()])
def rms(v):return np.sqrt(np.mean(np.square(v)))
DAY=86400.;AU=au.value/1000;RS=R_sun.value/1000;C=c.value/1000;GM=GM_sun.value/1e9;MU=GM*DAY**2/AU**3
pi=np.pi
pair=inp('pair')
primary,neighbor=pair
joint=inp('joint')[0]
P,PE,ec,tau,omega,node,epoch=arr(joint,'p_in period e peri omega node_AB ep_in')
F=np.load(I/'joint.npz');x=F['allparams'][:16]
def sma(m,p):return (m*MU*(p/(2*pi))**2)**(1/3)
def read_model(choice='solar'):
    return {k:float(v) if k not in ['name','model'] else v for k,v in next(q for q in out('example') if q['name']==choice).items()}
def leg(i,o):
    i,o=np.deg2rad([i,o])
    return np.array([np.sin(o),np.cos(o),0.]),np.array([np.cos(i)*np.cos(o),-np.cos(i)*np.sin(o),np.sin(i)])
def kepler(t,inc,node,p,e,tp,w,a):
    h,j=leg(inc,node);w=np.deg2rad(w)
    r=h*np.cos(w)+j*np.sin(w);s=j*np.cos(w)-h*np.sin(w)
    M=2*pi*((np.asarray(t)-tp)/p%1);E=M+e*np.sin(M)
    for _ in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    L=np.sin(E);H=np.cos(E);b=np.sqrt(1-e*e)
    return a*np.array([np.multiply.outer(H-e,r)+np.multiply.outer(b*L,s),np.multiply.outer(2*pi/p/(1-e*H),np.ones(3))*(np.multiply.outer(-L,r)+np.multiply.outer(b*H,s))])
