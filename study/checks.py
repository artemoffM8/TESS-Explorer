"""Cross-checks against contrasts, relative position and two separate RV reductions of D."""
from stars import *
from binding import pm,px,sep,pa,k,wide_vec,gA,gD,sD,sA,elements
import gzip
def contrasts():
    txt=gzip.decompress((D/'south/raw/soar_2021.gz').read_bytes()).decode()
    hdr=next(s for s in txt.splitlines() if s.startswith('_r'))
    row=next(s for s in txt.splitlines() if '17264-7750' in s and 'HLN 42' in s)
    dat={k:v.strip() for k,v in zip(hdr.split('\t'),row.split('\t'))}
    assert dat['Filt']=='I'
    rho,theta,year,mag=arr(dat,'Sep PA Epoch Dmag')
    v=sep*np.r_[np.sin(pa),np.cos(pa)]+pm*(year-2017.5)/1000
    ang=np.rad2deg(np.arctan2(*v))
    contrast=lambda dm:1/(1+10**(.4*dm))
    write('soar',[dict(**dat,expected_sep=np.linalg.norm(v),expected_pa=ang,diff_mas=1000*(rho-np.linalg.norm(v)),fD_I=contrast(mag))])
    cols=['G','BP','RP','J','H','K','TESS','Bessell_I']
    direct=np.r_[np.diff(values(pair,'phot_g_mean_mag')),np.diff(values(pair,'phot_bp_mean_mag')),np.diff(values(pair,'phot_rp_mean_mag')),obs[1,2:]-obs[0,2:]]
    rows=[dict(case='observed',**dict(zip(cols,direct)),TESS='',Bessell_I='',fD_I='',fD_T='')]
    bi=np.load(I/'bessell.npz')['mag']
    for case in ('ABCD','ABCDD','noIR','zp','DD_zp','Dlow','Dzero','lowext','DD_lowext'):
        r=min([q for q in out('summary') if q['model']==case],key=lambda q:float(q['Q']))
        age,fe=arr(r,'logAge FeH')
        y=np.c_[grid,bi][(grid[:,0]==age)&(grid[:,5]==fe)]
        y=y[:np.argmax(y[:,1])+1]
        y=y[np.r_[True,np.diff(y[:,1])>0]]
        f=10**(-.4*param(arr(r,'MA MB MC MD'),y)[:,[7,8,9,10,11,12,6,-1]])
        if case in ('ABCDD','DD_zp','DD_lowext'):f[-1]*=2
        dm=-2.5*np.log10(f[-1]/f[:3].sum(axis=0))
        rows.append(dict(case=case,**dict(zip(cols,dm)),fD_I=contrast(dm[-1]),fD_T=contrast(dm[-2])))
    write('contrast',rows)
    print('SOAR',out('soar')[0]);print(rows[1])
def gamma():
    gp=out('profile')
    dref=read(D/'dcheck/lines.csv');v=read(D/'dcheck/rv_summary.csv')
    rows=[]
    for name in ['free','best','DD']:
        for cut in ['base','clean']:
            m=next(r for r in gp if r['name']==name and r['mode']==cut)
            ga,se=arr(m,'g_primary se')
            for tag,gd,sed in [('Gaia',gD,sD),('epoch',*arr(v[int(cut=='clean')],'mean mean_err')),('CaII',*arr(dref[int(cut=='clean')],'gamma gamma_jack'))]:
                rows.append(dict(ABC=name,mask=cut,D=tag,gamma=ga,se_ABC=se,rv=gd,se_D=sed,dv=gd-ga,formal_err=np.hypot(sed,se),v3d=np.hypot(gd-ga,np.linalg.norm(pm)*k/px)))
    write('gamma',rows)
    plx=px-values(pair,'tentative_parallax_bias').mean()
    q=min((r for r in out('summary') if r['model']=='zp'),key=lambda a:float(a['Q']))
    write('zero',[dict(parallax=plx,**elements(arr(q,'MA MB MC MD').sum(),plx=plx))])
def forecast():
    rows=[];obsq=inp('quadratures')
    models={r['name']:r for r in out('profile') if r['mode']=='base' and r['name'] in ['free','best','solar','poor','year']}
    tt=values(obsq,'btjd')
    for key,q in models.items():
        pin,ep,period,e,tau0,w,inc,node0,ka,kb,k1,gam=arr(q,'p_in ep_in period e peri omega inclination node_AB K12 K3 K1 g_primary')
        a=ka*period*DAY*np.sqrt(1-e*e)/(2*pi*AU*np.sin(np.deg2rad(inc)))
        x,v=kepler(tt,inc,node0,period,e,tau0,w,a)
        ph=((tt-x[:,2]*AU/(C*DAY)-ep)/pin)%1
        v12=v[:,2]*AU/DAY
        va=gam+v12-k1*np.sin(2*pi*ph)
        vc=gam-v12*kb/ka
        for i,r in enumerate(obsq):
            vb=gam+v12[i]+read_model(key)['K2']*np.sin(2*pi*ph[i]) if key not in ['free','year'] else ''
            rows.append(dict(model=key,utc=r['utc'],btjd=tt[i],phase=ph[i],v_A=va[i],v_B=vb,v_C=vc[i],v_AB=gam+v12[i],v_A_minus_C=va[i]-vc[i],sites=r['sites'],altitudes_deg=r['min_alt_deg']))
    write('forecast',rows)
    pairs=[]
    for key in models:
        a,b=[r for r in rows if r['model']==key and r['utc'] in ['2027-09-11T00:14:11','2028-09-09T18:39:32']]
        pairs.append(dict(case=key,dt_days=b['btjd']-a['btjd'],source1=a['v_A_minus_C'],source2=b['v_A_minus_C'],change=b['v_A_minus_C']-a['v_A_minus_C']))
    write('compare',pairs);print(pairs)
if __name__=='__main__':contrasts();gamma();forecast()
