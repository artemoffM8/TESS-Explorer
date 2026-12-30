"""Measure primary and alternative minima on the first 200k or on the full sample."""
from compare import *
from neighbors import neighbors,LEGACY
import argparse,time
from concurrent.futures import ProcessPoolExecutor
from collections import Counter

def base():
    stars=[r for r in rows(D/'base/stars.csv') if r['strong']=='1']
    keys={r['tic'] for r in stars}
    files={r['tic']:r for r in rows(D/'base/sample.csv') if r['tic'] in keys}
    old={}
    for project in ['tess100k','tess10k']:
        path=LEGACY/project/'extra'
        x={r['tic']:r for r in rows(path/'manifest.csv')}
        for r in rows(path/'check.csv'):
            tic=r['tic'];assert tic not in old
            old[tic]=(x[tic],r,path/'raw')
    group=[]
    for r in stars:
        tic=r['tic'];m=files[tic]
        path=next(t for t in (LEGACY/'tess100k/raw',LEGACY/'tess10k/raw') if (t/m['filename']).exists())
        opt=old[tic] if r['sector2'] else None
        if opt:
            assert opt[0]['sector']==r['sector2']
            assert int(r['strict'])==int(opt[1]['strict_phase']=='1' and opt[1]['blind_passed']=='1')
        group.append((r,m,path,opt))
        if len(group)>=20:yield 0,group;group=[]
    if group:yield 0,group

def batch(i):
    extra=json.loads((D/f'extra/chunks/{i}.json').read_text())
    cross={r['tic']:(m,z,D/'extra/raw') if z else None for r,_,m,z in extra}
    group=[]
    for r,m in zip(rows(D/f'chunks/{i}.csv'),rows(D/f'ingest/batches/{i}.csv'),strict=True):
        assert r['tic']==m['tic']
        if r['strong']!='1':continue
        r.update(cadence_s=1800,flux='KSPSAP_FLUX')
        group.append((r,m,None,cross.pop(r['tic'])))
    assert not cross
    return group

def process(job):
    i,group=job;output=[];pairs=[]
    if i:group=batch(i)
    for r,m,path,opt in group:
        tic=r['tic'];col=r['flux'];cad=int(r['cadence_s'])
        assert tic==m['tic'] and r['sector']==m['sector']
        if path:blob=(path/m['filename']).read_bytes()
        else:
            with (D/f'raw/{i}.bin').open('rb') as f:
                f.seek(int(m['offset']));blob=f.read(int(m['length']))
        a=lightcurve(blob,m,col,cad)
        p,e,h=[float(r[k]) for k in ('period','epoch_btjd','duration_h')]
        pos=dict(ra=float(m['ra']),dec=float(m['dec']),tmag=float(m['tmag']))
        first=dict(tic=tic,batch=i,**pos,role='main',sector=int(r['sector']),cadence_s=cad,flux=col,
                   sha256=m['sha256'],**measure(a,col,cad,p,e,h))
        assert np.isclose(first['noise_ppm'],float(r['noise_ppm']),rtol=1.e-7), (tic,first['noise_ppm'],r['noise_ppm'])
        output.append(first)
        if opt:
            mx,z,xpath=opt;col=z['flux'];cad=int(mx['cadence_s'])
            assert int(mx['tic'])==int(tic)==int(z['tic']) and z['method']=='clean'
            assert int(mx['sector'])==int(z['sector'])!=int(m['sector'])
            assert float(z['main_period'])==p
            x=lightcurve((xpath/mx['filename']).read_bytes(),mx,col,cad)
            px,ex,hx=[float(z[k]) for k in ('blind_period','blind_epoch_btjd','blind_duration_h')]
            second=dict(tic=tic,batch=i,**pos,role='extra',sector=int(mx['sector']),cadence_s=cad,flux=col,
                        sha256=mx['sha256'],**measure(x,col,cad,px,ex,hx))
            output.append(second);pairs.append(test_pair(first,second,z))
    return output,pairs

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='Use all 1,000,000 stars instead of 200,000.')
    parser.add_argument('--jobs',type=int,choices=[1,2],default=2)
    args=parser.parse_args()
    size=1000000 if args.full else 200000
    suffix='1m' if args.full else '200k'
    for i in range(100000,size,1000):
        for f in [f'raw/{i}.bin',f'extra/chunks/{i}.json',f'chunks/{i}.csv',f'ingest/batches/{i}.csv']:
            if not (D/f).exists():raise FileNotFoundError(f+' — wait for all extra/chunks, main chunks and flux packs.')
    jobs=list(base())+[(i,None) for i in range(100000,size,1000)]
    t=time.monotonic();parts=[];pairs=[]
    with ProcessPoolExecutor(args.jobs) as pool:
        for i,(p,b) in enumerate(pool.map(process,jobs),1):
            parts.extend(p);pairs.extend(b)
            if i%50==0 or i==len(jobs):
                print(f'{i}/{len(jobs)} groups, {len(parts)-len(pairs)} strong, {len(pairs)} pairs, {time.monotonic()-t:.1f} s',flush=True)
    assert len({r['tic'] for r in parts})==len(parts)-len(pairs)
    write(U/f'sectors_{suffix}.csv',parts)
    write(U/f'pairs_{suffix}.csv',pairs)
    cand=sorted([r for r in pairs if r['phase_miss'] and r['flip']],key=lambda r:(-r['swap_supported'],-r['swap_both'],-r['swap_within_hour'],r['change_only_h']))
    write(U/f'flips_{suffix}.csv',cand,list(pairs[0]))
    near=neighbors(parts,pairs,suffix)
    def counts(a,b):
        both=[r for r in b if r['match'] and r['pass2']]
        return dict(strong=sum(r['role']=='main' for r in a),extra=len(b),
            **{k+'_depth':dict(Counter(r['deeper'] for r in a if r['role']==k)) for k in ['main','extra']},
            **{k+'_unclip_b':sum(r['deeper']=='B' and r['unclip_b'] for r in a if r['role']==k) for k in ['main','extra']},
            clipped_replayed=sum(r['clip_replay']==1 for r in a),clipped_changed=sum(r['clip_replay']==0 for r in a),
            matched_passed=len(both),original_strict=sum(r['strict'] for r in b),
            misses=sum(r['phase_miss'] for r in b),both_minima_on_misses=sum(r['both_dips']*r['phase_miss'] for r in b),
            cross_alignment=sum(r['cross_alignment'] for r in b),
            cross_similar=sum(r['cross_alignment'] and r['depth_order']=='similar/similar' for r in b),
            both_b_on_strict=sum(r['strict'] and r['depth_order']=='B/B' for r in b),
            flips_on_misses=sum(r['flip']*r['phase_miss'] for r in b),
            flips_on_original_strict=sum(r['flip']*r['strict'] for r in b),
            **{k:sum(r[k] for r in b) for k in ('swap_within_hour','swap_both','swap_supported')})
    base_tics=set(r['tic'] for r in parts if r['batch']==0)
    result={'stars':size,'all':counts(parts,pairs)}
    for name,base_only in [('base',True),('new',False)]:
        result[name]=counts([r for r in parts if (r['tic'] in base_tics)==base_only],[r for r in pairs if (r['tic'] in base_tics)==base_only])
    result['flips_with_neighbors']=len({r['tic'] for r in near})
    print(json.dumps(result,indent=2));(U/f'summary_{suffix}.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
