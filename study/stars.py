"""Co-eval MIST tests: fit all four fluxes, RV constraints, mean separation and light-centre orbit together."""
from core import *
from concurrent.futures import ProcessPoolExecutor
grid=np.load(I/'mist.npz')['grid']
old={(float(r['logAge']),float(r['FeH']),int(r['branch'])):r for r in inp('isochrones')}
data=inp('fold')[:146]
near=inp('twomass')
assert near[1]['designation']=='17262797-7749552'
obs=np.array([[float(r['phot_g_mean_mag']),float(r['bp_rp']),*arr(n,'j_m h_m k_m')] for r,n in zip(pair,near[::-1])])
# Colour excess is E(BP-RP). Ratios to it are approximate, near-IR checks are deliberately weak.
redden=np.array([1.98,1.,.72,.46,.30])
idx=[4,6,7,8,9,10];syst=[1.5,.025,.02,1.3,2.7,1.4]
W=np.linalg.inv(np.linalg.cholesky(F['cov'][np.ix_(idx,idx)]+np.diag(np.square(syst))))
phtol=np.array([.10,.065,.115,.115,.115])
def tab(age,fe):
    z=grid[(grid[:,0]==age)&(grid[:,5]==fe)]
    z=z[:np.argmax(z[:,1])+1]
    return z[np.r_[True,np.diff(z[:,1])>0]]
def param(m,t):
    j=np.clip(np.searchsorted(t[:,1],m),1,len(t)-1)
    lo=t[j-1];hi=t[j]
    return lo+((m-lo[:,1])/(hi[:,1]-lo[:,1]))[:,None]*(hi-lo)
u=np.linspace(0,1,29)
rings=np.sqrt(1-u[:-1]**2)
def blocked(d,R,r,ld):
    weight=np.diff(1-ld+ld*(u[1:]+u[:-1])/2,prepend=0.)
    a=R*rings;b=d[:,None]
    x=np.clip((b*b+a*a-r*r)/(2*b*a),-1,1);y=np.clip((b*b+r*r-a*a)/(2*b*r),-1,1)
    area=a*a*(np.arccos(x)-x*np.sqrt(1-x*x))+r*r*(np.arccos(y)-y*np.sqrt(1-y*y))
    return area@weight/(pi*a**2@weight)
t_obs=np.arange(0.,.115,.019)
folded=np.array([np.median([float(r['y']) for r in data if int(r['secondary'])==j and abs(abs(float(r['dt']))-d)<.005]) for j in (0,1) for d in t_obs])
def shape(dt,ii,R,Ft):
    ang=2*pi*(dt[:,None]+np.array([-.002,0,.002]))/P
    d=np.sqrt(1-(np.sin(np.deg2rad(ii))*np.cos(ang))**2).ravel()
    f=np.array([blocked(d,R[i],R[1-i],ld)*Ft[i] for i,ld in enumerate([.48,.61])])
    ph=ang.ravel();z=2*pi*.162/P
    loss=f+.00175*(np.cos(2*ph)-np.cos(2*z))+.0005*(np.cos(ph)-np.cos(z))*np.array([[1.],[-1.]])
    return 1-loss.reshape(2,-1,3).mean(axis=-1)
def scenario(z,mode,branch,t,details=False):
    a,b,d,ii,px,red=z[:6]
    hasC=mode not in ('ABD','ABDD')
    swapped=mode in ('ABCDD','DD_lowext','DD_noIR','ABDD','DD_zp')
    zp=mode in ('zp','DD_zp')
    bmain,bsec=values(pair,'tentative_parallax_bias') if zp else (0.,0.)
    mc,io=z[6:8] if hasC else (0.,0.)
    m=np.array([a,b,mc if hasC else a,d])
    p=param(m,t);rad=np.sqrt(10**p[:,4])*(5772/10**p[:,2])**2
    lum=10**(-.4*p[:,6:13])
    if not hasC:lum[2]=0.;m[2]=0;rad[2]=0
    if swapped:lum[3]*=2
    app=-2.5*np.log10(np.array([lum[:3].sum(axis=0),lum[3]]))
    mag=app[:,[1,2,4,5,6]].copy()
    mag[:,1]-=app[:,3]
    mag+=(10-5*np.log10(px))*np.array([1,0,1,1,1])+red*redden
    phot=(mag-obs)/phtol
    if mode in ('noIR','DD_noIR'):phot[:,2:]=0
    throughput={'Dlow':.31,'Dzero':0.}.get(mode,1.)
    Ft=lum[:,0].copy();Ft[3]*=throughput;Ft/=sum(Ft)
    beta=lum[2,1]/lum[:3,1].sum()
    ab=a+b;abc=ab+mc
    ai=sma(ab,P);ao=sma(abc,PE)
    k1=2*pi*ai*AU/(P*DAY)*np.sin(np.deg2rad(ii))*b/ab
    k2=k1*a/b
    v=2*pi*ao*AU*np.sin(np.deg2rad(io))/(PE*DAY*np.sqrt(1-ec*ec))
    alpha=px*ao*branch*(mc/abc-beta)
    if mode in ('ABD','ABDD','ABCD_phot'):kin=np.array([(px-x[6])/.04,(k1-x[10])/1.9])
    else:kin=W@(np.array([io,px+bmain,alpha,v*mc/abc,v*ab/abc,k1])-x[idx])
    h=rad*RS/(AU*ai)
    y=shape(t_obs,ii,h,Ft)
    amp=np.sin(np.deg2rad(ii))**2*(1.45*b/a*h[0]**3*Ft[0]+1.32*a/b*h[1]**3*Ft[1])
    lc=np.r_[(y.ravel()-folded)/.0009,(amp-.00175)/.00075]
    pri=np.array([(red-.185)/.085,(px+bsec-float(neighbor['parallax']))/.05])
    if mode in ('lowext','DD_lowext'):pri[0]=(red-.185)/.032
    vres=np.r_[kin,phot.ravel(),lc,pri]
    if not details:return vres
    row=dict(model=mode,sign=branch,logAge=t[0,0],FeH=t[0,5],Q=vres@vres,Qdyn=kin@kin,Qphot=(phot**2).sum(),Qlc=lc@lc,Qpri=pri@pri,i_in=ii,i_out=io,px=px,red=red,inner_au=ai,middle_au=ao if hasC else 0.,a_ph=alpha,KG=beta,K1=k1,K2=k2,K12=v*mc/abc,K3=v*ab/abc,ltte=v*mc/abc*PE*DAY*np.sqrt(1-ec*ec)/(2*pi*C),depth1=1-y[0,0],depth2=1-y[1,0],ellipsoidal=amp)
    for j,key in enumerate('ABCD'):
        row.update({'M'+key:m[j],'R'+key:rad[j],'T'+key:10**p[j,2] if m[j] else 0.,'fT'+key:Ft[j],'logg'+key:p[j,3] if m[j] else 0.})
    for j,k in enumerate(['ABC','D']):
        for i,col in enumerate(('G','color','J','H','K')):row[k+'_'+col]=mag[j,i]
    return row
def search(arg):
    age,metal,mode=arg
    t=tab(age,metal);lim=min(t[-1,1]-.00001,2.76)
    rows=[]
    for sign in ([-1] if mode in ('ABD','ABDD','ABCD_phot') else [-1,1]):
        prev=old.get((age,metal,sign),old[9.8,metal,sign])
        lo=[.63,.40,.48,65.,2.,.02];hi=[lim,min(lim,1.55),lim,89.,2.46,.42]
        a,b,mc,ii,io,px,red=arr(prev,'M1 M2 M3 i_in i_out px red')
        initial=[a,b,1.15 if mode!='ABCDD' else .94,ii,px,red]
        if mode not in ('ABD','ABDD'):
            lo.extend([.56,81.]);hi.extend([lim,123.]);initial.extend([mc,io])
        if mode in ('ABD','ABDD'):initial=[1.65,.91,1.15,76.,2.2,.19]
        start=np.clip(initial,np.array(lo)+.0001,np.array(hi)-.0001)
        if mode=='ABCD_phot':start=start[:-1];lo=lo[:-1];hi=hi[:-1]
        def vec(z):return np.r_[z,io] if mode=='ABCD_phot' else z
        def fun(z):return scenario(vec(z),mode,sign,t)
        res=least_squares(fun,start,bounds=(lo,hi),ftol=3e-7,x_scale='jac',max_nfev=1250)
        if not res.success:
            res=least_squares(fun,res.x,bounds=(lo,hi),ftol=1.e-5,x_scale=1.,max_nfev=800)
        r=scenario(vec(res.x),mode,sign,t,True)
        r.update(success=int(res.success),steps=res.nfev)
        rows.append(r)
    return rows
def calculate():
    jobs=[(a,b,mode) for mode in ('ABCD','noIR','ABCDD','ABD','ABDD','ABCD_phot','DD_noIR','lowext','DD_lowext','zp','DD_zp','Dlow','Dzero') for a,b in np.unique(grid[:,[0,5]],axis=0)]
    with ProcessPoolExecutor(5) as pool:
        rows=sum(pool.map(search,jobs,chunksize=4),[])
    rows.sort(key=lambda r:r['Q'])
    write('stellar',rows)
    summary=[]
    for mode in ('ABCD','noIR','ABCDD','ABD','ABDD','ABCD_phot','DD_noIR','lowext','DD_lowext','zp','DD_zp','Dlow','Dzero'):
        sub=[r for r in rows if r['model']==mode and r['success']]
        for fe in [-.75,-.5,-.25,0.,.25]:
            if any(r['FeH']==fe for r in sub):summary.append(next(r for r in sub if r['FeH']==fe))
        r=sub[0];print(mode,len(sub),{k:round(r[k],4) for k in ['Q','Qphot','Qlc','Qdyn','FeH','logAge','MA','MB','MC','MD','i_in','K12','K3','px','red','fTD']},flush=True)
    write('summary',summary)
    cases=[('best',None),('solar',0.),('poor',-.50)]
    cases=[dict(name=tag,**next(r for r in rows if r['success'] and r['model']=='ABCD' and (z is None or r['FeH']==z))) for tag,z in cases]
    write('example',cases)
    curves=[]
    for row in cases:
        for i,r in enumerate(data):
            if i>=73:break
            dt=abs(float(r['dt']))
            yy=shape(np.array([dt]),row['i_in'],np.array([row[k] for k in ['RA','RB']])*RS/(row['inner_au']*AU),np.array([row[k] for k in ['fTA','fTB']]))
            for j in range(2):
                v=data[73*j+i];curves.append(dict(model=row['name'],secondary=j,dt=float(v['dt']),obs=v['y'],predicted=yy[j,0]))
    write('light',curves)
if __name__=='__main__':calculate()
