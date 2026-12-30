"""Align SPOC TESScut and QLP before comparing time stamps for TIC 311699919.
The compressed gaps archive encodes frame availability, not measured flux.
"""
import numpy as np
from astropy.io import fits
from scoring import HERE,save
from test20 import load
from eclipse import remeasure
from pathlib import Path
import csv,hashlib,io,zipfile,sys
D=HERE/'data/qlp'
def rebuild(folder):
    save_arrays={}
    for s in (100,101,102):
        file=Path(folder)/f'pixels{s}.zip'
        assert hashlib.sha256(file.read_bytes()).hexdigest() in [r['sha256'] for r in load('qlp/tesscut_sources')]
        with zipfile.ZipFile(file) as z:
            blob=z.read(next(n for n in z.namelist() if n.endswith('.fits')))
        with fits.open(io.BytesIO(blob)) as hd:
            q=hd[1].data
            u=q['TIME']-q['TIMECORR']
            keep=(q['QUALITY']==0)&np.isfinite(u)&np.isfinite(q['FLUX']).all(axis=(1,2))
            with np.load(D/'frames.npz') as data:
                assert np.array_equal(u[keep],data[f'time{s}']-data[f'corr{s}'])
            save_arrays[f'idx{s}']=np.rint((u-u[0])*432).astype(int)
            save_arrays[f'keep{s}']=keep
    np.savez_compressed(D/'gaps.npz',**save_arrays)

def compare():
    gaps=np.load(D/'gaps.npz')
    data=np.load(D/'frames.npz')
    results=[]
    differences=[]
    template=load('qlp/seeds')[0]
    event={(int(r['secondary']),int(r['sector']),int(r['cycle'])):float(r['shift_s']) for r in load('events')
           if r['tic']=='311699919' and r['good']=='1'}
    variants={}
    for s in (100,101,102):
        idx=gaps[f'idx{s}']
        keep=gaps[f'keep{s}']
        path=D/f'qlp{s}.fits'
        assert hashlib.sha256(path.read_bytes()).hexdigest() in [r['sha256'] for r in load('qlp/sources')]
        with fits.open(path) as hd:
            assert hd[0].header['TICID']==311699919 and hd[0].header['SECTOR']==s
            q=hd[1].data
            raw=q['TIME'].astype(float)
            num=q['CADENCENO'].astype(int)
            num-=num[0]
            sap=q['SAP_FLUX'].astype(float)
            det=q['DET_FLUX'].astype(float)
            good=q['QUALITY']==0
        # The unique best overlap of the two gap sequences fixes the cadence offset.
        counts=[len(np.intersect1d(idx,num+k,assume_unique=True)) for k in range(-150,151)]
        assert counts[150]==len(num) and counts.count(max(counts))==1
        clock=data[f'old{s}']
        u=data[f'time{s}']-data[f'corr{s}']
        flux=data[f'flux{s}'].astype(float)
        # Match fine variations at neighbouring lags, without using the QLP times.
        corr={}
        for lag in (-2,-1,0,1,2):
            pair,i,j=np.intersect1d(idx[keep],num+lag,return_indices=True)
            test=good[j]&np.isfinite(sap[j]+flux[i])
            ok=test[1:] & test[:-1] & (np.diff(pair)==1)
            x=np.diff(flux[i])[ok];y=np.diff(sap[j])[ok]
            corr[f'lag{lag}']=np.corrcoef(x,y)[0,1]
        pairs,i,j=np.intersect1d(idx[keep],num,return_indices=True)
        a=(raw[j]-u[i])*86400
        b=(raw[j]-clock[i])*86400
        row=dict(sector=s,n_spoc=len(idx),n_qlp=len(num),peak_matches=max(counts),next_matches=sorted(counts)[-2],
                 n_compared=len(i),raw_min_s=a.min(),raw_median_s=np.median(a),raw_max_s=a.max(),
                 target_min_s=b.min(),target_median_s=np.median(b),target_max_s=b.max(),**corr)
        print(row)
        results.append(row)
        for kind,Y in [('SAP',sap),('DET',det)]:
            use=good[j]&np.isfinite(Y[j])
            for mode,tt in [('as_delivered',raw[j]),('adopt_spoc',clock[i])]:
                variants.setdefault((kind,mode),{})[s]=(tt[use],Y[j][use]/np.median(Y[j][use]),200)
    save('results/late_frames.csv',results)
    for (kind,mode),series in variants.items():
        for sec in (0,1):
            values=remeasure(template,sec,series)
            for (s,k),(delay,ok) in values.items():
                if not ok or (sec,s,k) not in event:continue
                ref=event[sec,s,k]
                differences.append(dict(flux=kind,time=mode,secondary=sec,sector=s,cycle=k,
                                        reference_s=ref,qlp_s=delay,diff_s=delay-ref))
    save('results/late_events.csv',differences)
    summary=[]
    for kind,mode in variants:
        for j in (0,1):
            for sector in (100,101,102,0):
                r=[v['diff_s'] for v in differences if v['flux']==kind and v['time']==mode and v['secondary']==j
                    and (not sector or v['sector']==sector)]
                if len(r):
                    summary.append(dict(flux=kind,time=mode,secondary=j,sector=sector or 'all',n=len(r),
                             median_s=np.median(r),mean_s=np.mean(r),se_mean_s=np.std(r,ddof=1)/np.sqrt(len(r)) if len(r)>1 else ''))
    save('results/late_summary.csv',summary)
if __name__=='__main__':
    if len(sys.argv)>1:rebuild(sys.argv[1])
    compare()
