"""Refit QLP events in all four archived sectors and match accepted TESS events."""
import hashlib
from astropy.io import fits
import numpy as np
from test20 import load
from scoring import HERE,save
from eclipse import remeasure

def main():
    seed=load('qlp/seeds')[0]
    rows=load('events')
    diffs=[]
    means=[]
    for kind in ('SAP','detrended'):
        frames={}
        for s,cad in [(12,1800),(13,1800),(39,600),(66,200)]:
            file=HERE/'data/qlp'/f'qlp{s}.fits'
            assert hashlib.sha256(file.read_bytes()).hexdigest() in [r['sha256'] for r in load('qlp/sources')]
            with fits.open(file) as h:
                assert int(h[0].header['TICID'])==311699919 and h[1].header['BJDREFI']==2457000
                a=h[1].data
                flux='SAP_FLUX' if kind=='SAP' else ('DET_FLUX' if s==66 else 'KSPSAP_FLUX')
                t,y=a['TIME'].astype(float),a[flux].astype(float)
                use=(a['QUALITY']==0)&np.isfinite(t+y)
                assert np.all(np.diff(t[use])>0)
                frames[s]=(t[use],y[use]/np.median(y[use]),cad)
        for j in (0,1):
            values=remeasure(seed,j,frames)
            for r in rows:
                if r['tic']!='311699919' or int(r['secondary'])!=j or r['good']!='1':continue
                key=(int(r['sector']),int(r['cycle']))
                if key not in values or not values[key][1]:continue
                offset=values[key][0]
                diffs.append(dict(flux=kind,secondary=j,sector=key[0],cycle=key[1],tesscut_s=r['shift_s'],
                                  qlp_s=offset,diff_s=offset-float(r['shift_s'])))
            for group in [[12],[13],[12,13],[39],[66],[12,13,39,66]]:
                d=[q['diff_s'] for q in diffs if q['flux']==kind and q['secondary']==j and q['sector'] in group]
                assert len(d)>1
                means.append(dict(flux=kind,secondary=j,sectors='+'.join(map(str,group)),n=len(d),
                             median_s=np.median(d),mean_s=np.mean(d),se_mean_s=np.std(d,ddof=1)/np.sqrt(len(d))))
    save('results/qlp_events.csv',diffs)
    save('results/qlp_summary.csv',means)
if __name__=='__main__':main()
