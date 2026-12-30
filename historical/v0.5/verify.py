"""Cross-file consistency including the checks run on the million-star export."""
from assemble import *
def verify():
    stat=js(R/'summary.json')
    audit=js(D/'audit/full/summary.json')
    assert stat['total']==1000000==audit['total']==audit['unique_tic']==audit['unique_sha256']
    strong={r['tic'] for r in read(D/'extra/coverage.csv')}
    assert len(strong)+2023==stat['strong']
    assert len(strong)==len(read(D/'extra/coverage.csv'))
    assert not any(r['status']=='error' for r in read(D/'extra/coverage.csv'))
    t=set();c=collections.Counter();rep={}
    with (R/'index.bin').open('rb') as index:
        for i,r in enumerate(readrows(R/'stars.csv')):
            k=int(r['tic']);assert k not in t
            t.add(k);assert k==struct.unpack('<d',index.read(8))[0]
            idx=index.read(28);assert idx[0]==int(r['sector'])
            if i>=100000:assert (r['strong']=='1')==(r['tic'] in strong)==(r['tables']=='18')
            if r['sector2']:
                assert r['sector2']!=r['sector'] and r['strong']=='1'
                c['extra']+=1
                match=abs(float(r['period2'])/float(r['period'])-1)<.01
                assert match==(r['match']=='1')
                assert (r['strict']=='1')==(r['pass2']=='1' and match and float(r['phase_h'])<1)
            if r['strict']=='1':
                rep[r['tic']]=r;c['status_'+r['box_status']]+=1
            if r['box_status']:assert r['map_sector'] in [r['sector'],r['sector2']]
            for field in ('strong','n','ls_n_clean','passed','sap_pass','maps','ls_stable','strict','match','long_orbit'):c[field]+=integer(r[field])
        assert not index.read(1)
    assert len(t)==stat['total']
    for k,n in c.items():
        if not k.startswith('status_'):assert n==stat[k],(k,n,stat[k])
    assert c['status_near']==stat['near']
    q=read(R/'repeats.csv')
    assert len(q)==len(rep)==stat['strict'] and all(row==rep[row['tic']] for row in q)
    focus=rep['355307957']
    assert focus['gaia_dr4']=='5297727436751916416' and 'IJspeert-2024' in focus['catalogs']
    assert focus['box_status']=='near' and focus['long_orbit']=='1'
    g=read(D/'async/strict.csv')
    assert len(g)==len(rep) and {r['tic'] for r in g}==set(rep)
    a=js(D/'unclip/summary_1m.json')['all']
    assert all(a[k]==stat[v] for k,v in [('strong','strong'),('extra','extra'),('original_strict','strict'),('matched_passed','again')])
    atlas=js(R/'atlas.json')
    assert sum(map(len,atlas['maps'].values()))==stat['maps']
    assert len(atlas['other'])==stat['extra']
    assert len(read(R/'outer.csv'))==stat['near_long'] and len(read(R/'candidates.csv'))==stat['near_open']
    assert read(R/'review.csv')==[r for r in read(R/'outer.csv') if r['review']=='1']
    assert len(read(R/'long.csv'))==stat['long_orbit']
    assert (R/'index.bin').stat().st_size==36000000
    with (R/'chunks.html').open('rb') as h:
        for i in range(1000):
            s=h.readline()
            assert s.startswith(f'<script type="application/octet-stream" id="z{i}">'.encode()) and s.endswith(b'</script>\n')
            q=s.split(b'>',1)[1][:-10]
            assert len(q)==309336 and len(base64.b64decode(q[:37336]))==28000
            for ix in [0,499,999]:
                for j in [0,136]:
                    pos=37336+ix*272+j
                    assert len(base64.b64decode(q[pos:pos+136]))==100
        assert h.read()==b''
    print(dict(c),len(rep),'strict repeats. All checks passed.')
def hashes():
    for line in (D/'SHA256SUMS').read_text().splitlines():
        sha,file=line.split('  ',1)
        with (D/file).open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==sha,file
    print('Checksums OK')
if __name__=='__main__':hashes() if '--hashes' in sys.argv else verify()
