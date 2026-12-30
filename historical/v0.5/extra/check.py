"""Cross-sector, blinded checks of the primary DET signals. See README.md."""
from pathlib import Path
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import argparse
import fetch as f
import search as s

BASE=f.HERE


def residuals(star, method, flux, cadence):
    if cadence==200:
        prep=s.prepare(star,method,flux)
        y,sig=s.process(star[flux],prep)
        return prep[0],y,prep[3],sig
    if cadence not in (600,1800):
        raise ValueError(f'Unexpected cadence {cadence}')
    t,y,q=star['TIME'],star[flux],star['QUALITY']
    use=np.isfinite(t)&np.isfinite(y)&((q&24319)==0)
    t,y=t[use],y[use]
    f0=y/np.median(y)-1
    r=f0.copy()
    for sel in np.split(np.arange(len(t)),np.where(np.diff(t)>.10)[0]+1):
        r[sel]-=s.median_filter(f0[sel],size=min(109 if cadence==600 else 37,(len(sel)//2)*2+1),mode='reflect')
    sig=s.robust(r)
    return t,np.clip(r,-15*sig,15*sig),np.ones(len(t)),sig


def analyze(star,row,main,flux):
    period=float(main['period'])
    epoch=float(main['epoch_btjd'])
    dur_h=float(main['duration_h'])
    depth=float(main['depth_ppm'])
    threshold=float(main['threshold'])
    cadence=int(row['cadence_s'])
    t,y,w,sig=residuals(star,main['method'],flux,cadence)
    alt=s.predict(t,y,w,sig)
    ratio=alt['period']/period
    near=bool(abs(ratio-1)<.01)
    alias='half' if abs(2*ratio-1)<.01 else 'double' if abs(ratio*.5-1)<.01 else ''
    passed=bool(alt['score']>=threshold and alt['dips']>=2)
    n=round(((t[0]+t[-1])*.5-epoch)/period)
    ref=epoch+n*period
    offset=abs(s.centered(ref,alt['period'],alt['epoch_btjd']))*24
    tol=1+.01*period*24*abs(n)
    meaningful=tol < period*12
    fixed=s.BoxLeastSquares(t-t[0],y,dy=sig/np.sqrt(w)).power(
        [period],[dur_h/24],objective='snr',oversample=12)
    fixed_e=float(fixed.transit_time[0])+t[0]
    fixed_offset=float(s.centered(fixed_e,period,epoch))*24
    fixed_hits=s.events(t,y,w,period,fixed_e,dur_h/24)
    direct=s.events(t,y,w,period,epoch,dur_h/24)
    hits=s.events(t,y,w,alt['period'],alt['epoch_btjd'],alt['duration_h']/24)
    hit_ppm=np.array([v[2]*1e6 for v in hits])
    nrep=int(sum(hit_ppm>.35*alt['depth_ppm']))
    ddepth=np.array([v[2]*1e6 for v in direct])
    return dict(tic=row['tic'],sector=row['sector'],main_sector=main['sector'],
                split=main['split'],origin=main['origin'],method=main['method'],flux=flux,
                cadence_s=cadence,main_period=period,main_epoch_btjd=epoch,main_duration_h=dur_h,
                main_depth_ppm=depth,main_n_repeated=main['n_repeated'],main_snr=main['snr'],
                sap_agree=main['sap_agree'],sap_period=main['sap_period'],sap_passed=main['sap_passed'],
                main_score=main['score'],original_cut=threshold,
                blind_period=alt['period'],blind_epoch_btjd=alt['epoch_btjd'],
                blind_score=alt['score'],blind_snr=alt['snr'],blind_depth_ppm=alt['depth_ppm'],
                blind_duration_h=alt['duration_h'],blind_events=alt['events'],blind_dips=alt['dips'],
                blind_n_repeated=nrep,blind_passed=int(passed),
                blind_passed_full=int(passed and nrep>=3 and alt['snr']>=9),
                period_error_pct=100*abs(ratio-1),period_match=int(near),alias=alias,
                cycles=n,phase_offset_h=offset if near else '',drift_tolerance_h=tol,
                drift_informative=int(meaningful),phase_match=int(offset<tol) if near and meaningful else '',
                strict_phase=int(offset<1) if near else '',
                direct_median_ppm=float(np.median(ddepth)) if ddepth.size else '',
                direct_n_repeated=int(sum(ddepth>.35*depth)),direct_events=len(direct),direct_dips=sum(z[2]>0 for z in direct),
                direct_depths_ppm='|'.join(str(round(z[2]*1e6,1)) for z in direct),
                fixed_phase_shift_h=fixed_offset,fixed_depth_ppm=float(fixed.depth[0])*1e6,
                fixed_snr=float(fixed.power[0]),fixed_events=len(fixed_hits),
                fixed_dips=sum(z[2]>0 for z in fixed_hits),
                fixed_within_drift=int(abs(fixed_offset)<tol) if meaningful else '')


def analyze_one(pair):
    row,primary=pair
    star=s.readstar(row)
    flux='DET_FLUX' if 'DET_FLUX' in star else 'KSPSAP_FLUX'
    return analyze(star,row,primary,flux)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial',action='store_true')
    args=parser.parse_args()
    candidates=f.primaries(args.partial)
    manifest=s.readcsv(BASE/('interim.csv' if args.partial else 'manifest.csv'))
    bytic={}
    for m in manifest:
        assert m['sector']!=m['main_sector']
        bytic.setdefault(m['tic'],[]).append(m)
    todo=[(m,r) for r in candidates for m in bytic.get(r['tic'],[])]
    print('Signals',len(candidates),'cross-checks',len(todo),flush=True)
    s.RAW=f.RAW
    with ThreadPoolExecutor(4) as pool:
        out=list(pool.map(analyze_one,todo))
    assert len(out)==len(manifest)==len(bytic)
    f.write(BASE/('interim_check.csv' if args.partial else 'check.csv'),out)
    if not args.partial:
        f.write(BASE/'origins.csv',[dict(r,n_extra=len(bytic.get(r['tic'],[]))) for r in candidates])
    winners=[r for r in out if r['blind_passed'] and r['strict_phase']==1]
    if not args.partial:
        if winners:
            f.write(BASE/'repeated.csv',winners)
        else:
            (BASE/'repeated.csv').write_text((BASE/'check.csv').read_text().splitlines()[0]+'\n')
    print('period matches',sum(x['period_match'] for x in out),'also pass',
          sum(x['period_match']*x['blind_passed'] for x in out),'also strict phase',len(winners),
          'with full cuts',sum(x['blind_passed_full'] for x in winners))
    for r in winners:
        print(r['tic'],r['main_sector'],r['sector'],r['flux'],r['main_period'],
              r['blind_period'],r['blind_score'],r['blind_n_repeated'],r['phase_offset_h'],r['blind_passed_full'])


if __name__=='__main__':main()
