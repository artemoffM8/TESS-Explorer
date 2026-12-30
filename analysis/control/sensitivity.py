"""Sensitivity to unstable fits, shared timing, and alternative photometry."""
import numpy as np
import csv
from scoring import HERE,models,col,save
from test20 import load

def results(name):
    with (HERE/'results'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def main():
    obs=load('timing')
    out=[]
    for o in load('orbits'):
        tic=o['tic']
        primary=[r for r in obs if r['tic']==tic and r['secondary']=='0']
        rv=load('rv_fit/'+tic)
        keep=[a for a in rv if a['train_ok']==a['v_fit_ok']=='1' and a['edge1']=='0' and
              abs(float(a['v3'])-float(a['start3']))<94.99]
        row=dict(tic=tic,n_total=len(rv),n_retained=len(keep))
        if len(keep)>5:
            row.update(**models(o,primary,col(keep,'btjd'),col(keep,'v12'),col(keep,'phase')))
        out.append(row)
    save('results/trimmed.csv',out)
    o=next(r for r in load('orbits') if r['tic']=='311699919')
    primary=[r for r in obs if r['tic']==o['tic'] and r['secondary']=='0']
    rv=load('blind_velocities')
    early=results('qlp_events')
    late=results('late_events')
    checks=[]
    seed=load('qlp/seeds')[0]
    cycles=[]
    for mode in ('as_delivered','adopt_spoc'):
        matches=[a for a in early if a['flux']=='SAP' and a['secondary']=='0']
        matches.extend([a for a in late if a['flux']=='SAP' and a['secondary']=='0' and a['time']==mode])
        cycles.append(sorted((int(r['sector']),int(r['cycle'])) for r in matches))
        for method in ('reference_s','qlp_s'):
            series=[]
            for row in primary:
                sample=[a for a in matches if a['sector']==row['sector']]
                group=[float(a[method] if method in a else a['tesscut_s']) for a in sample]
                # Recompute the cycle and time coordinate of each matched subset.
                cycle=np.median(col(sample,'cycle'))
                mid=float(seed['t0'])+cycle*float(seed['p'])
                series.append(dict(row,cycle=cycle,btjd=mid,delta_s=np.median(group)))
            metrics=models(o,series,col(rv,'btjd'),col(rv,'v12'),col(rv,'phase'))
            checks.append(dict(late_clock=mode,series=method,n_matched=len(matches),**metrics))
    assert cycles[0]==cycles[1]
    save('results/qlp_test.csv',checks)

if __name__=='__main__':main()
