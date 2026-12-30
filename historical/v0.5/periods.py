#!/usr/bin/env python3
"""Поиск синусоид в кривых TESS QLP. Запуск из каталога с sample.csv:
python variable/periods.py
Параметры --root и --out переопределяют каталоги с данными и результатами.
Подробности методики и ограничения записываются вместе с результатами.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import time
import argparse
import csv
import hashlib
import math
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
LO, HI = 0.20, 40.0                 # циклов в сутки
BIN_COUNT = 40
TAU = 2*np.pi


def diff_phase(p, q):
    return abs((p - q + 0.5) % 1 - 0.5)


def robust(x):
    finite = np.isfinite(x)
    if finite.sum() < 5:
        return finite
    med = np.median(x[finite])
    sigma = 1.4826 * np.median(np.abs(x[finite] - med))
    return finite & (np.abs(x - med) <= 8 * sigma) if sigma > 0 else finite


def residual(t, y):
    """Вычесть среднее и линейный член отдельно на каждой половине."""
    z = np.array(y, dtype=float, copy=True)
    for h in (t < 0, t >= 0):
        if not h.any():
            continue
        tx = t[h]-np.mean(t[h])
        z[h] -= np.mean(z[h])
        if np.dot(tx, tx) > 0:
            z[h] -= tx * np.dot(tx, z[h]) / np.dot(tx, tx)
    return z


def fit(t, z, f):
    """z уже без тренда. Проецируем базис на то же дополнение пространства трендов."""
    angle = TAU*f*t
    c = residual(t, np.cos(angle))
    s = residual(t, np.sin(angle))
    M = np.array([[c@c, c@s], [c@s, s@s]])
    b = np.array([c@z, s@z])
    co = np.linalg.solve(M, b)
    return float((co@b)/(z@z)), float(np.hypot(*co)), float(np.arctan2(co[1], co[0])/TAU % 1)


def peak(t, z, lo=LO):
    # Быстрое приближение на сетке, затем точная оптимизация вблизи пика.
    df = 1 / (10 * np.ptp(t))
    grid = np.arange(lo, HI, df)
    power = LombScargle(t, z).power(grid, method='fast', assume_regular_frequency=True)
    f = float(grid[np.nanargmax(power)])
    return float(minimize_scalar(lambda x: -fit(t, z, x)[0],
                                 bounds=(max(lo, f-df*2), min(HI, f+df*2)),
                                 method='bounded', options={'xatol': 1e-8}).x)


def check_column(t, x, f, flux=False):
    good = robust(x)
    if good.sum() < 30:
        return (np.nan,)*3
    x = x[good]
    if flux:
        if np.median(x) <= 0:
            return (np.nan,)*3
        x = (x/np.median(x)-1)*1000
    z = residual(t[good], x)
    if np.std(z) <= 1e-12:
        return (np.nan,)*3
    return fit(t[good], z, f)


def analyze(path, entry, fast=False):
    lo = 1.0 if fast else LO
    threshold = .01 if fast else .10
    if entry.get('sha256') and hashlib.sha256(path.read_bytes()).hexdigest()!=entry['sha256']:
        raise ValueError(f'Контрольная сумма не совпадает. {path.name}')
    with fits.open(path, memmap=False) as hdus:
        h = hdus[0].header
        record = {k:int(h[j]) for k,j in [('tic','TICID'),('sector','SECTOR'),
                                            ('camera','CAMERA'),('ccd','CCD')]}
        for k, v in record.items():
            if k in entry and int(entry[k]) != v:
                raise ValueError(f'{path.name} – несовпадение поля {k}')
        data = hdus[1].data
        time = np.asarray(data['TIME'],float)
        flux = np.asarray(data['DET_FLUX' if fast else 'SYS_RM_FLUX'],float)
        mask = np.isfinite(time) & np.isfinite(flux) & (data['QUALITY']==0)
        clean = int(mask.sum())
        if clean < 30:
            raise ValueError(f'{path.name} – слишком мало измерений')
        mask[mask] = robust(flux[mask])
        tmid = float((time[mask].min()+time[mask].max())/2)
        t = time[mask] - tmid
        y = (flux[mask]/np.median(flux[mask])-1)*1000
        aux = {k:np.asarray(data[k][mask], float) for k in ('SAP_FLUX','SAP_BKG','SAP_X','SAP_Y')}
    z = residual(t, y)
    a, b = t<0, t>=0
    span = float(np.ptp(t))
    if min(a.sum(), b.sum()) < 50 or np.std(z)<1e-12:
        raise ValueError(f'{path.name} – неполная или постоянная серия')
    f = peak(t,z,lo)
    f1 = peak(t[a],z[a],lo)
    f2 = peak(t[b],z[b],lo)
    r2, amp, ph = fit(t,z,f)
    r21, amp1, ph1 = fit(t[a],z[a],f)
    r22, amp2, ph2 = fit(t[b],z[b],f)
    _, amp_train, ph_train = fit(t[a], z[a], f1)
    pred = residual(t[b], amp_train*np.cos(TAU*(f1*t[b]-ph_train)))
    test_r2 = 1-np.sum((z[b]-pred)**2)/np.sum(z[b]**2)
    raw_r2, raw_amp, raw_ph = check_column(t, aux['SAP_FLUX'], f, flux=True)
    bg_r2, x_r2, y_r2 = [check_column(t,aux[k],f)[0] for k in ('SAP_BKG','SAP_X','SAP_Y')]
    ratio = min(amp1,amp2)/max(amp1,amp2)
    drift = diff_phase(ph1,ph2)
    offset = max(abs(f1-f),abs(f2-f))*span
    stable = (r2>=threshold and min(r21,r22)>=threshold/2 and ratio>=.50 and drift<=.10
              and offset<=1 and test_r2>0 and f*span>=5)
    record.update(period_d=1/f, semiamp_ppt=amp, r2=r2, phase_diff=drift, stable=int(stable),
                  n_clean=clean,n_used=len(t),n_first=int(a.sum()),n_second=int(b.sum()),
                  span_d=span,mid_btjd=tmid, freq_per_d=f,cycles=span*f,phase_max=ph,
                  first_period_d=1/f1,second_period_d=1/f2,peak_offset=offset,
                  first_r2=r21,second_r2=r22,first_semiamp_ppt=amp1,second_semiamp_ppt=amp2,
                  min_max_amp=ratio,forecast_r2=test_r2,
                  sap_r2=raw_r2,sap_semiamp_ppt=raw_amp,sap_phase_diff=diff_phase(raw_ph,ph),
                  bg_r2=bg_r2,x_r2=x_r2,y_r2=y_r2)
    record.update(split=entry.get("split","extra"),tmag=float(h["TESSMAG"]))
    # Вычесть тренд, оцененный одновременно с синусоидой, для графика.
    model = amp*np.cos(TAU*(f*t-ph))
    display = z + model - residual(t,model)
    bi = np.floor((t*f-ph)%1 * BIN_COUNT).astype(int) % BIN_COUNT
    bins = []
    for j in range(BIN_COUNT):
        sel = bi==j
        def med(h):
            return float(np.median(display[h])) if h.any() else np.nan
        bins.append(dict(tic=record['tic'],sector=record['sector'],phase=(j+.5)/BIN_COUNT,
                         all_ppt=med(sel),first_ppt=med(sel&a),second_ppt=med(sel&b),
                         n_first=int(np.sum(sel&a)),n_second=int(np.sum(sel&b))))
    return record, bins


def compare(rows,lo=LO):
    for r in rows:
        peers = [p for p in rows if p['sector']==r['sector'] and p['tic']!=r['tic']]
        ccd = [p for p in peers if p['camera']==r['camera'] and p['ccd']==r['ccd']]
        def matches(items):
            return sum(abs(p['freq_per_d']-r['freq_per_d'])*r['span_d'] <= 1 for p in items)
        r.update(ccd_peers=len(ccd),ccd_matches=matches(ccd),sector_peers=len(peers),sector_matches=matches(peers))
        warn=[]
        if not (.5 <= r['sap_semiamp_ppt']/r['semiamp_ppt'] <= 2 and r['sap_phase_diff']<=.10):
            warn.append('sap')
        for label in ('bg','x','y'):
            if not np.isfinite(r[label+'_r2']):
                warn.append(label+'_missing')
            elif r[label+'_r2'] >= .05:
                warn.append(label)
        if r['ccd_matches']:
            warn.append('ccd')
        if r['sector_matches']>=3:
            warn.append('sector')
        if (min(r['freq_per_d']-lo, HI-r['freq_per_d'])*r['span_d'])<.5:
            warn.append('edge')
        r['flags']='|'.join(warn)
        r['priority']=int(r['stable'] and not warn)
    rows.sort(key=lambda r:(-r['priority'],-r['stable'],-r['r2']))


def write_csv(path,rows):
    def form(v):
        if isinstance(v,(float,np.floating)):
            return f'{v:.10g}' if math.isfinite(v) else ''
        return v
    with path.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k:form(v) for k,v in row.items()})


def export(path,rows):
    temp=path.with_suffix('.tmp')
    write_csv(temp,rows)
    temp.replace(path)


def project(rows):
    result=[]
    for r in rows:
        rating=(100*r['priority']+50*r['stable']+10*np.sqrt(r['r2'])+
                5*np.sqrt(max(0,r['forecast_r2']))+4*min(r['semiamp_ppt']/5,1)+r['min_max_amp'])
        result.append(dict(tic=r['tic'],sector=r['sector'],period=r['period_d'],score=rating,rank=0,**{
            k:r[k] for k in ('stable','priority','semiamp_ppt','r2','phase_diff','forecast_r2',
                               'ccd_peers','ccd_matches','sector_matches','flags','split',
                               'tmag','camera','ccd','phase_max','mid_btjd','peak_offset')}))
    result.sort(key=lambda r:(-r['score'],r['tic']))
    for i,r in enumerate(result,1):
        r['rank']=i
    return result


def job(task):
    p,entry,fast=task
    try:
        return analyze(p,entry,fast)
    except (ValueError,np.linalg.LinAlgError,ZeroDivisionError) as err:
        return dict(tic=entry['tic'],sector=entry['sector'],split=entry['split'],error=str(err)),None


def execute(args,pool,fast):
    prefix='fast_' if fast else ''
    complete=set()
    rows,folds,skipped=[],[],[]
    while True:
        manifest=args.root/'sample.csv'
        final=manifest.exists()
        if not final:
            manifest=args.root/'ingest'/'partial.csv'
        with manifest.open(encoding='utf-8-sig',newline='') as stream:
            entries=list(csv.DictReader(stream))
        todo=[(args.root/'raw'/Path(e['filename']).name,e,fast) for e in entries if e['tic'] not in complete]
        for r,bins in pool.map(job,todo,chunksize=4):
            complete.add(str(r['tic']))
            if bins is None:
                skipped.append(r)
            else:
                rows.append(r);folds.extend(bins)
            if fast and (len(complete)%100==0 or len(complete)==len(entries)) and rows:
                compare(rows,lo=1.)
                export(args.out/'candidates.csv',project(rows))
                print('fast',len(complete),'stable',sum(x['stable'] for x in rows),'skipped',len(skipped),flush=True)
        if final or not args.follow:
            break
        if not todo:
            time.sleep(3)
    compare(rows,lo=1. if fast else LO)
    export(args.out/(prefix+'periods.csv'),rows)
    export(args.out/(prefix+'folded.csv'),folds)
    if skipped:
        export(args.out/(prefix+'skipped.csv'),skipped)
    print(prefix+'periods.csv',len(rows),'stable',sum(r['stable'] for r in rows),
          'priority',sum(r['priority'] for r in rows),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--out',type=Path,default=HERE)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--follow',action='store_true',help='Дождаться финальной выборки, обновляя список.')
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for fast in (True,False):
            execute(args,pool,fast)


if __name__=='__main__':
    main()
