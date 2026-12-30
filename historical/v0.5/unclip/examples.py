"""Reproduce the strongest disagreements and nearby light curves without the large archives."""
from neighbors import *
from compare import test_pair
import argparse

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collect',action='store_true',help='Rebuild the tiny subset from original FITS. Not required for replay.')
    parser.add_argument('--full',action='store_true',help='Read tables with the 1m suffix instead of 200k.')
    args=parser.parse_args()
    tag='1m' if args.full else '200k'
    file=U/f'examples_{tag}.npz'
    flips=list(rows(U/f'flips_{tag}.csv'))
    near=list(rows(U/f'neighbors_{tag}.csv'))
    tics={r['tic'] for r in flips}|{r['neighbor'] for r in near}|{'355307957'}
    secs=[r for r in rows(U/f'sectors_{tag}.csv') if r['tic'] in tics]
    pairs=[r for r in rows(U/f'pairs_{tag}.csv') if r['tic'] in tics]
    if args.collect:
        arrays={}
        for r in secs:
            meta={**r,**{k:int(r[k]) for k in ('batch','sector','cadence_s')}}
            for col,data in read_curve(meta).items():
                arrays[f"{r['tic']}_{r['role']}_{col}"]=data
        np.savez_compressed(file,**arrays)
        file.with_suffix('.sha256').write_text(hashlib.sha256(file.read_bytes()).hexdigest()+'\n')
    assert hashlib.sha256(file.read_bytes()).hexdigest()==file.with_suffix('.sha256').read_text().strip()
    stored={};data={}
    def compare(result,saved):
        for k,v in result.items():
            if isinstance(v,(float,np.floating)):ok=np.isclose(v,float(saved[k]),rtol=1.e-7,atol=2.e-6)
            else:ok=str(v)==saved[k]
            assert ok,(saved['tic'],k,v,saved[k])
    with np.load(file,allow_pickle=False) as archive:
        for r in secs:
            tic=r['tic'];role=r['role'];key=tic+'_'+role+'_';col=r['flux'];cad=int(r['cadence_s'])
            a={k[len(key):]:archive[k] for k in archive.files if k.startswith(key)}
            q=measure(a,col,cad,*[float(r[k]) for k in ('period','epoch_btjd','duration_h')])
            compare(q,r)
            stored[tic,role]=dict(tic=tic,sector=int(r['sector']),**q)
            t,y,d,sig=detrend(a,col,cad);data[tic,role]=(t,d)
    for r in pairs:
        tic=r['tic']
        z=dict(blind_passed=r['pass2'],period_match=r['match'],phase_offset_h=r['phase_h'],strict_phase=r['strict'])
        compare(test_pair(stored[tic,'main'],stored[tic,'extra'],z),r)
    for r in near:
        for role,suffix in [('main',''),('extra','2')]:
            if not r['n'+suffix]:continue
            n,rho=correlate(*data[r['tic'],role],*data[r['neighbor'],role])
            compare({'n'+suffix:n,'r'+suffix:rho},r)
    print(f'Matched {len(tics)} targets, {len(secs)} sectors, {len(pairs)} sector pairs and {len(near)} neighbor comparisons.')
if __name__=='__main__':main()
