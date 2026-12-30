"""Refit the template lines to the original RVS pixels subject to MIST predictions."""
from joint import *
def profiles():
    start=np.load(D.parent/'input'/'joint.npz')['allparams']
    cases=read(D.parent/'results'/'example.csv')
    cases.append(dict(name='DD',**min((r for r in read(D.parent/'results'/'summary.csv') if r['model']=='ABCDD'),key=lambda r:float(r['Q']))))
    tests=[('free',{}),('Gaia_D',{'g1':11.415644}),('Gaia_ABC',{'g1':14.57981731947401}),('K_SB1',{'K1':40.8354096504999}),('year',{'P':365.25})]
    for r in cases:
        fix={k:float(r[v]) for k,v in zip('inc parallax a0 K12 K3 K1'.split(),'i_out px a_ph K12 K3 K1'.split())}
        tests.append((r['name'],dict(P=start[0],e=start[1],**fix)))
    rows=[]
    for mode in ('base','clean'):
        for name,hold in tests:
            q,b,c,cb,_=direct(start=start,mode=mode,fix=hold)
            row={k:q[k] for k in 'mode success nfev al spectra times Q Q_AL Q_T Q_RV AL_RMS t1_RMS t2_RMS period e peri omega inclination node_AB parallax photocentre K12 K3 K1 g_primary ep_in p_in'.split()}
            if name=='free':q0=row['Q']
            rows.append(dict(name=name,**row,dQ=row['Q']-q0,se=np.sqrt(c[11,11]),block=np.sqrt(cb[11,11])))
            print(mode,name,q['success'],*(round(rows[-1][k],3) for k in 'dQ Q_AL Q_T t1_RMS K12 K3 g_primary se block'.split()),flush=True)
    write(D.parent/'results'/'profile.csv',rows)
if __name__=='__main__':profiles()
