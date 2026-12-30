"""Generate and validate 2027 windows. Numpy + Astropy, local data only."""
import csv
import json
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord, AltAz, HADec, EarthLocation, get_sun
from astropy.utils import iers
from astropy.time import Time
import astropy.units as u

ROOT=Path(__file__).resolve().parent
D=json.loads((ROOT/"models.json").read_text())
P=D["profiles"]
STAR=SkyCoord(D["ra_deg"],D["dec_deg"],unit="deg")
SSO=EarthLocation.from_geodetic(149.06725,-31.27542,1164)
SAAO=EarthLocation.from_geodetic(20+48/60+38.5/3600,-(32+22/60+46/3600),1800)
LASILLA=EarthLocation.from_geodetic(-70-44/60,-29.25,2400)
iers.conf.auto_download=False
iers.conf.auto_max_age=None
TAU=2*np.pi

def write(name,rows):
    with (ROOT/(name+".csv")).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def state(p,t):
    """BTJD to light-time delay in days, spectroscopic phase and velocities."""
    e=p["e"]
    w=np.deg2rad(p["omega"])
    M=TAU*((t-p["peri"])/p["period"]%1)
    E=M.copy()
    for _ in range(8):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    b=np.sqrt(1-e*e)
    z=(np.cos(E)-e)*np.sin(w)+b*np.sin(E)*np.cos(w)
    delay=p["K12"]*p["period"]*b*z/(TAU*299792.458)
    r=b*(b*np.cos(E)*np.cos(w)-np.sin(E)*np.sin(w))/(1-e*np.cos(E))
    phase=(t-delay-p["ep_in"])/p["p_in"]%1
    inner=np.sin(TAU*phase)
    a=p["g_primary"]+p["K12"]*r-p["K1"]*inner
    c=p["g_primary"]-p["K3"]*r
    v_b=p["g_primary"]+p["K12"]*r+p.get("K2",np.nan)*inner
    return dict(delay=delay,phase=phase,a=a,b=v_b,c=c,ac=a-c)

def bjd(t):
    return (t.tdb.jd-2457000)+t.light_travel_time(STAR,kind="barycentric").to_value(u.day)

def quadratures():
    p=P["free"]
    # Generate every 2027 inner quadrature, including the outer light-time delay.
    bounds=(Time(["2027-01-01","2028-01-01"]).tdb.jd-2457000-p["ep_in"])/p["p_in"]
    n=np.arange(np.floor(bounds[0])-1,np.ceil(bounds[1])+1,.5)+.25
    t0=p["ep_in"]+n*p["p_in"]
    x=t0.copy()
    for _ in range(4):
        x=t0+state(p,x)["delay"]
    t=Time(2457000+x,format="jd",scale="tdb",location=SSO).utc
    for _ in range(3):
        t=t+(x-bjd(t))*u.day
    assert np.max(np.abs(bjd(t)-x))<1e-8
    t=t[t.ymdhms.year==2027]
    # Forecast and evaluate sky geometry at the published minute, not at an
    # unreported higher-precision timestamp.
    return Time(np.rint(t.unix/60)*60,scale="utc",format="unix",location=SSO)

def geometry(t):
    ts=t[:,None]+np.arange(-15,16,5)*u.min
    frame=AltAz(obstime=ts,location=t.location,pressure=0*u.hPa)
    altitude=STAR.transform_to(frame).alt.deg
    sun=get_sun(ts).transform_to(frame).alt.deg
    ha=STAR.transform_to(HADec(obstime=ts,location=t.location,pressure=0*u.hPa)).ha.hour
    return altitude.min(1),sun.max(1),np.abs(ha).max(1)

def empirical(t):
    # Refit velocity differences with the same linear short ephemeris and
    # sine/cosine design as study/refit/spectra/blind.py. No astrometry here.
    v=np.genfromtxt(ROOT/"velocities.csv",names=True,delimiter=",")
    q=D["params"]
    assert np.allclose((v["btjd"]-q["t0_fit"])/q["p_fit"]%1,v["phase"])
    y=v["v12"]-v["v3"]
    fits={}
    for name,period in [("catalog",q["period"]),("year",365.25)]:
        def design(t):
            s=TAU*(t-q["t0_fit"])/q["p_fit"]
            l=TAU*t/period
            return np.c_[np.ones(len(t)),np.sin(s),np.cos(s),np.sin(l),np.cos(l)]
        train=design(v["btjd"])
        for subset,keep in [("all",np.ones(len(y),bool)),("clean",v["clean"]==1)]:
            beta=np.linalg.lstsq(train[keep],y[keep],rcond=None)[0]
            fits[subset+"_sine_"+name]=design(t)@beta
    return fits

def get_windows(t):
    x=bjd(t)
    h,s,ha=geometry(t)
    m={k:state(p,x) for k,p in P.items()}
    for i,utc in enumerate(t.isot):
        row=dict(utc=utc[:19],btjd=round(x[i],8),alt_min_deg=round(h[i],3),
                 sun_max_deg=round(s[i],3),abs_ha_max_hours=round(ha[i],3),
                 phase=round(m["free"]["phase"][i],6))
        for model in ["free","best"]:
            for name in "abc":
                v=m[model][name][i]
                if np.isfinite(v):
                    row[model+"_"+name+"_kms"]=round(v,4)
        for k,r in m.items():
            row[k+"_ac_kms"]=round(r["ac"][i],5)
        yield row

def main():
    rows=list(get_windows(quadratures()))
    visible=[r for r in rows if r["sun_max_deg"]<=-18 and r["alt_min_deg"]>=30]
    write("visible",visible)
    selected=["2027-05-02T13:29","2027-05-03T13:56","2027-07-01T16:19","2027-10-03T10:15"]
    chosen=[next(r for r in visible if r["utc"][:16]==t) for t in selected]
    for r in chosen:
        assert r["alt_min_deg"]>37 and r["sun_max_deg"]< -24 and r["abs_ha_max_hours"]<4
    write("visits",chosen)
    centers=Time([r["utc"] for r in chosen],scale="utc",location=SSO)
    grid=bjd(centers[:,None]+np.arange(-15,16)*u.min)
    shifts=[]
    for model in ["free","best","year"]:
        values=state(P[model],grid)["ac"]
        for i,j in [(1,2),(2,3)]:
            shifts.append(dict(model=model,utc1=chosen[i]["utc"],utc2=chosen[j]["utc"],
                               min_kms=round(values[j].min()-values[i].max(),5),
                               max_kms=round(values[j].max()-values[i].min(),5)))
    write("jitter",shifts)
    # Comparison with the two old visits and an earlier exploratory South
    # African pair. These latter sites are geometric examples only.
    comparison=[]
    for site,name,dates in [(LASILLA,"La Silla",["2027-09-11T00:14:11"]),
                            (SAAO,"Sutherland",["2028-09-09T18:39:32",
                                               "2027-07-07T19:03:16","2027-10-23T19:19:44"])]:
        for row in get_windows(Time(dates,scale="utc",location=site)):
            comparison.append(dict(site=name,**row))
    write("comparison",comparison)
    all_rows=chosen+comparison
    x=np.array([r["btjd"] for r in all_rows])
    joint={name:state(p,x)["ac"] for name,p in P.items()}
    predicted={**joint,**empirical(x)}
    comparisons=[]
    for name,i,j in [("May to July",1,2),("July to October",2,3),
                     ("September repeat",4,5),("South African illustration",6,7)]:
        delta={k:round(v[j]-v[i],5) for k,v in predicted.items()}
        comparisons.append(dict(baseline=name,utc1=all_rows[i]["utc"],utc2=all_rows[j]["utc"],
                             **delta,abs_free_year_gap=round(abs(delta["free"]-delta["year"]),4)))
    write("changes",comparisons)
    assert abs(comparisons[2]["free"]-12.426)<.002
    print(len(rows),"quadratures,",len(visible),"visible in 2027.")
    for row in comparisons:
        print(row["baseline"],row["free"],row["best"],row["year"],row["abs_free_year_gap"])

if __name__=="__main__":
    main()
