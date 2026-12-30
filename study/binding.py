"""Distinguish unknown line-of-sight separation from the measured projected separation."""
from core import *
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table
from astropy.utils.exceptions import AstropyWarning
import gzip,io,warnings
def table(name):
    txt=gzip.decompress((I/'field'/(name+'.gz')).read_bytes()).decode('utf-8-sig')
    a=[s for s in txt.splitlines() if s and not s.startswith('#')]
    return [{k:v.strip() for k,v in r.items() if k} for r in csv.DictReader(a[:1]+a[3:],delimiter='\t')]
def dr():
    data=[]
    for tag in ['dr1','dr2','dr3']:
        a=sorted(table(tag),key=lambda r:float(r['_r']))[:2]
        for j,r in enumerate(a):
            data.append(dict(release=tag,star='D' if j else 'ABC',source=r['Source'],parallax=r['Plx'],se=r['e_Plx'],pmra=r['pmRA'],pmdec=r['pmDE'],ruwe=r.get('RUWE',''),rv=r.get('RV',''),erv=r.get('e_RV',''),G=r.get('Gmag','')))
    for j,r in enumerate(pair):
        data.append(dict(release='dr4',star='D' if j else 'ABC',source=r['source_id'],parallax=r['parallax'],se=r['parallax_error'],pmra=r['pmra'],pmdec=r['pmdec'],ruwe=r['ruwe'],rv=r['radial_velocity'],erv=r['radial_velocity_error'],G=r['phot_g_mean_mag']))
    write('releases',data)
    field=table('local_us')
    use=[r for r in field if r['Source'] not in [w['source_id'] for w in pair] and r['pmRA'] and r['pmDE'] and r['Plx']]
    rr=values(use,'_r')*3600;plx=values(use,'Plx')
    dpm=np.hypot(values(use,'pmRA')-float(primary['pmra']),values(use,'pmDE')-float(primary['pmdec']))
    out=[]
    for cut in [(.2,.6),(.3,1.),(.5,2.),(1.,3.)]:
        m=(abs(plx-float(primary['parallax']))<=cut[0])&(dpm<=cut[1])
        out.append(dict(all=len(field),usable_other=len(use),plx=cut[0],dpm=cut[1],matches=m.sum(),nearest_arcsec=rr[m].min() if m.any() else '',expected_uniform=m.sum()*(3.672/3600)**2))
    write('field',out);print('control field',out)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',AstropyWarning)
        raw=gzip.decompress((I/'field/oirssa.gz').read_bytes())
        assert b'QUERY_STATUS" value="OK' in raw
        products=parse_single_table(io.BytesIO(raw)).to_table()
        print('CfA echelle',len(products))
ra,dec=values(pair,'ra'),values(pair,'dec')
pos=SkyCoord(ra,dec,unit='deg')
sep=pos[0].separation(pos[1]).arcsec
pa=pos[0].position_angle(pos[1]).rad
pm=arr(neighbor,'pmra pmdec')-arr(primary,'pmra pmdec')
par=values(pair,'parallax');px=par.mean()
mu_err=np.hypot(arr(primary,'pmra_error pmdec_error'),arr(neighbor,'pmra_error pmdec_error'))
gA=float(joint['g_primary']);sA=float(next(a for a in inp('joint_params') if a['parameter']=='g1')['conditional'])
gD,sD=arr(neighbor,'radial_velocity radial_velocity_error')
k=AU/DAY/365.25
def wide_vec(z=0.,rv=gD-gA,rel=pm,plx=px):
    r=sep*1000/plx*np.r_[np.sin(pa),np.cos(pa)]
    v=rel*k/plx
    return np.r_[r,z],np.r_[v,rv]
def elements(m,z=0.,rv=gD-gA,rel=pm,plx=px):
    r,v=wide_vec(z,rv,rel,plx);r0=np.linalg.norm(r)
    v0=np.linalg.norm(v);GMau=m*GM/AU;escape=np.sqrt(2*GMau/r0)
    specific=(v0**2-escape**2)/2
    a=-GMau/(2*specific)
    h=np.cross(r,v)
    ev=np.cross(v,h)/GMau-r/r0;e=np.linalg.norm(ev)
    q=h@h/GMau/(1+e)
    inc=np.rad2deg(np.arccos(-h[2]/np.linalg.norm(h)))
    return dict(mass=m,z=z,x=r[0],y=r[1],rho=sep,PA=pa*180/pi,proj=np.linalg.norm(r[:2]),distance=r0,vE=v[0],vN=v[1],vt=np.linalg.norm(v[:2]),vr=rv,vs=v0,vesc=escape,eps=specific,required_mass=v0**2*r0*AU/(2*GM),bound=int(specific<0),a=a,e=e,q=q,i=inc,period_yr=np.sqrt(a**3/m)*2*pi/np.sqrt(MU)/365.25 if a>0 else '')
def parameters():
    ex=read_model('best')
    m=sum(ex['M'+i] for i in 'ABCD')
    rows=[]
    sysmodels={'joint':(gA,sA),'catalog_unresolved':tuple(arr(primary,'radial_velocity radial_velocity_error'))}
    for label,model,cut in [('clean','free','clean'),('physical_solar','solar','base'),('physical_best','best','base')]:
        sysmodels[label]=tuple(arr(next(r for r in out('profile') if r['name']==model and r['mode']==cut),'g_primary se'))
    models={'DR4':(pm,mu_err)}
    for q in read(D/'dcheck/models.csv'):
        if q['model']=='both' and q['cut'] in ('all','ac_gt_1.77','ipd_lt_0.09','image_clean'):
            models[q['cut']]=(arr(q,'pmra pmdec')-arr(primary,'pmra pmdec'),np.hypot(arr(q,'pmra_err pmdec_err'),arr(primary,'pmra_error pmdec_error')))
    for name,(gam,se) in sysmodels.items():
        for tag,(rel,err) in models.items():
            val=elements(m,0,gD-gam,rel)
            rows.append(dict(pmcase=tag,gamma=name,gam=gam,sigma=np.hypot(se,sD),**val))
    write('velocities',rows)
    if abs(gD-gA)<2:print('nominal',rows[0])
    cases=[]
    for typ,mt in [('best',m),('solar',sum(read_model('solar')['M'+i] for i in 'ABCD')),('low',float(joint['M_total'])+1.25),('noC',float(joint['M12'])+1.25)]:
        for zz in [-10000.,-7000.,-5000.,-3000.,-1661.,-800.,0.,800.,1661.,3000.,5000.,7000.,10000.]:
            cases.append(dict(name=typ,**elements(mt,zz)))
    write('wide',cases)
    # Sensitivity of the sign of the energy, conditional on a prescribed depth. Not a posterior.
    simulations=[]
    rng=np.random.default_rng(311699919)
    N=100000
    std=rng.standard_normal((4,N))
    for mode in ['formal','plus_systematic','PM_clean','nominal_lowmass','catalog_unresolved']:
        rel,err=models['ipd_lt_0.09' if mode=='PM_clean' else 'DR4']
        gam,se=sysmodels['catalog_unresolved' if mode=='catalog_unresolved' else 'joint']
        m0=m if mode!='nominal_lowmass' else float(joint['M_total'])+1.25
        plx=px+std[0]*.03
        vt=np.linalg.norm((rel[:,None]+np.hypot(err[:,None],.06 if mode=='plus_systematic' else 0)*std[1:3])*k/plx,axis=0)
        vr=gD-gam+std[3]*np.sqrt(se*se+sD*sD+float(mode=='plus_systematic')**2)
        for z in [0,800,1661,3000,5000,7000,10000,50000]:
            rr=np.hypot(sep*1000/plx,z)
            esc=np.sqrt(2*m0*GM/(rr*AU))
            simulations.append(dict(model=mode,z=z,mass=m0,n=N,frac=np.mean(np.hypot(vt,vr)<esc),vlimit=np.median(np.sqrt(np.maximum(0,esc**2-vt**2)))))
    write('sensitivity',simulations)
    r=rows[0];amax=2*m*GM/AU/r['vs']**2;zmax=np.sqrt(amax**2-r['proj']**2)
    epx=np.hypot(*values(pair,'parallax_error'))
    signs=[dict(px0=px,delta_px=par[1]-par[0],error_mas=epx,los_error_pc=1000*epx/px**2,zlimit_au=zmax,dr_limit_kms=np.sqrt(r['vesc']**2-r['vt']**2),zlimit_mas=zmax/206264.806*px**2/1000,dv_error=np.hypot(sA,sD),mass=m)]
    write('limits',signs);print(signs)
if __name__=='__main__':dr();parameters()
