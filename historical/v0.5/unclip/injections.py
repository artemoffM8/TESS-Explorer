"""Post-hoc cross-check with matched-period strong injections from ../recovery. No data downloads."""
from measure import *
import importlib.util
root=D/'recovery'
sys.path.insert(0,str(root))
spec=importlib.util.spec_from_file_location('r_injection',root/'run.py')
rec=importlib.util.module_from_spec(spec);spec.loader.exec_module(rec)

def main():
    ms=rec.verify();inputs=rec.pull(ms)
    arrays={m['tic']:a for m,a in zip(ms,inputs)}
    out=[]
    for r in rows(root/'trials.csv'):
        if r['period_ok']!='1':continue
        p=float(r['recovered_d']);e=float(r['reported_epoch_btjd'])
        depth=float(r['input_depth']);zero=float(r['input_epoch_btjd']);h=float(r['duration_h'])
        a=arrays[r['tic']];col='KSPSAP_FLUX'
        # Match the exact injection epoch used by run.py. Rephasing by an integer
        # number of cycles can change a numerically tied BLS peak after clipping.
        start=a['TIME'][np.isfinite(a['TIME'])][0]+float(r['phase'])*rec.P
        y=a[col]*(1-depth*rec.shape(a['TIME'],start))
        z=measure(dict(a,KSPSAP_FLUX=y),col,1800,p,e,h)
        assert abs(z['noise_ppm']-float(r['noise_ppm']))<1e-4
        orig=int(r['recovered']);swap=int(z['deeper']=='B')
        if swap:assert z['clip_replay']==1
        chosen=e+p*z['b_phase'] if swap else e
        delta=abs(s.centered(chosen,p,zero))*1440
        out.append(dict(tic=r['tic'],depth_pct=depth*100,old_ok=orig,swap=swap,unclip_b=z['unclip_b'],
                      new_ok=int(delta<=90),new_error_min=delta,old_error_min=float(r['phase_error_min']),
                      a_ppt=z['a_depth_ppt'],b_ppt=z['b_depth_ppt'],deeper=z['deeper']))
    write(U/'injections.csv',out)
    summary=[]
    for depth in rec.D[1:]:
        rr=[r for r in out if r['depth_pct']==depth*100]
        summary.append(dict(depth_pct=depth*100,total=len(ms),strong_matched=len(rr),
                        old=sum(r['old_ok'] for r in rr),swaps=sum(r['swap'] for r in rr),
                        unclip_selects_b=sum(r['unclip_b'] for r in rr),
                        gained=sum(not r['old_ok'] and r['new_ok'] for r in rr),
                        lost=sum(r['old_ok'] and not r['new_ok'] for r in rr),
                        diagnostic_ok=sum(r['new_ok'] for r in rr)))
    write(U/'injection_summary.csv',summary);print(summary)
if __name__=='__main__':main()
