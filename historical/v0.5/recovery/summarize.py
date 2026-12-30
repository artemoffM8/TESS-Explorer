"""Prespecified denominators, Wilson intervals, aliases and unmodified-mass-scan cross-check."""
from select_stars import *
from math import sqrt,isclose
from collections import Counter
import statistics
def wilson(k,n):
    if not n:return ('','')
    z=1.959963984540054;p=k/n
    a=p+z*z/(2*n);b=z*sqrt(p*(1-p)/n+z*z/(4*n*n));d=1+z*z/n
    return (round(max(0,(a-b)/d)*100,3),round(min(1,(a+b)/d)*100,3))
def control(ms):
    columns=['tic','sector','period','epoch_btjd','score','snr','noise_ppm','passed','strong','n_repeated']
    if (R/'mass_control.csv').exists():return read(R/'mass_control.csv')
    keys={r['tic'] for r in ms}
    result=[]
    for start in range(100000,200000,1000):
        for v in read(B/f'chunks/{start}.csv'):
            if v['tic'] in keys:result.append({k:v[k] for k in columns})
    write(R/'mass_control.csv',result)
    return result
def main():
    ms=read(R/'manifest.csv');a=read(R/'trials.csv');assert len(ms)==1000 and len(a)==4000
    base={q['tic']:q for q in a if not float(q['input_depth'])}
    original=control(ms);assert len(original)==len(base)==1000
    err=0
    for v in original:
        z=base[v['tic']]
        for k in ['passed','strong','n_repeated','sector']:assert z[k]==v[k],(v['tic'],k)
        for k,kk in [('recovered_d','period'),('reported_epoch_btjd','epoch_btjd'),('score','score'),('snr','snr'),('noise_ppm','noise_ppm')]:
            assert isclose(float(z[k]),float(v[kk]),rel_tol=1e-9,abs_tol=1e-9),(v['tic'],k)
        err=max(err,abs(float(z['recovered_d'])-float(v['period'])))
    print('1000 mass controls reproduced, max period difference (d)',err)
    out=[];al=[];pairs=[]
    for value in (0.,.078,.01,.003):
        group=[q for q in a if float(q['input_depth'])==value]
        assert len({q['tic'] for q in group})==len(group)==1000
        subsets=[('all',group),('T<10',[q for q in group if float(q['tmag'])<10]),
                 ('10<=T<12',[q for q in group if 10<=float(q['tmag'])<12]),
                 ('T>=12',[q for q in group if float(q['tmag'])>=12]),
                 ('control_strong=0',[q for q in group if base[q['tic']]['strong']=='0']),
                 ('control_strong=1',[q for q in group if base[q['tic']]['strong']=='1'])]
        for label,g in subsets:
            n=len(g); row=dict(depth_pct=str(round(value*100,2)),subset=label,n=n)
            for k in ['passed','strong','period_ok','recovered','alias_strong']:
                row[k]=sum(int(q[k]) for q in g)
                row[k+'_pct']=round(100*row[k]/n,3) if n else ''
            row['lo95_pct'],row['hi95_pct']=wilson(row['recovered'],n)
            row['wrong_phase']=row['period_ok']-row['recovered']
            row['strong_other']=row['strong']-row['period_ok']-row['alias_strong']
            row['no_strong']=n-row['strong']
            out.append(row)
            if label=='all':print(row)
        counts=Counter(q['peak'] for q in group if q['strong']=='1')
        al.append(dict(depth_pct=round(100*value,2),**{k:counts[k] for k in ['P','P/2','2P','P/3','3P','2P/3','3P/2','4P','other']}))
        for b in (0,1):
            for d in (0,1):
                pairs.append(dict(depth_pct=round(100*value,2),control_strong=b,trial_strong=d,n=sum(int(base[q['tic']]['strong'])==b and int(q['strong'])==d for q in group)))
    write(R/'summary.csv',out);write(R/'aliases.csv',al);write(R/'pairs.csv',pairs)
    info=dict(unique_tic=len(base),control_match=len(original),period_max_abs_difference_d=err,
          tmag_range=[min(float(a['tmag']) for a in ms),max(float(a['tmag']) for a in ms)],
          tmag_median=statistics.median(float(a['tmag']) for a in ms),
          sector_counts=dict(sorted(Counter(int(q['sector']) for q in ms).items())),plan_sha256=h((R/'plan.json').read_bytes()))
    (R/'checks.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':main()
