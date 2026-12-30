"""Descriptive cut for manual review. No significance or novelty inference."""
from assemble import *
def main(partial=False):
    key='200k' if partial else '1m'
    rep=read(R/'repeats.csv')
    un={v['tic']:v for v in read(D/f'unclip/pairs_{key}.csv')}
    dep={(v['tic'],v['role']):v for v in read(D/f'unclip/sectors_{key}.csv')}
    rows=[]
    for r in rep:
        if r['long_orbit']!='1' or r['box_status']!='near':continue
        tic=r['tic'];a=dep[tic,'main'];b=dep[tic,'extra'];u=un[tic]
        e=float(r['dr4_nss_period_error'] or 'inf')/float(r['dr4_nss_period'])
        score=abs(float(a['b_phase'] or -2)-float(b['b_phase'] or 2))
        g=float(r['gaia_dr4_period'] or 0)
        alias=any(abs(g/float(r['period'])/f-1)<.01 for f in (1,.5,2))
        good=bool(r['dr4_nss_type']=='Orbital' and float(r['gaia_sep_arcsec'] or 'inf')<1 and e<.2 and u['both_dips']=='1' and u['depth_order'] in ['A/A','B/B'] and score<.05)
        prior=int(r['roberts_520'] or 0) or int(r['compendium_2432'])
        t=dict(tic=tic,review=int(good),in_two_lists=prior,gaia_eb_same_or_harmonic=int(alias),two_minima=u['both_dips'],depth_order=u['depth_order'],
               phase_delta=round(score,4) if score<1 else '',a1_ppt=a['a_depth_ppt'],b1_ppt=a['b_depth_ppt'],a2_ppt=b['a_depth_ppt'],b2_ppt=b['b_depth_ppt'],
               fractional_nss_period_error=round(e,4) if np.isfinite(e) else '')
        t.update(r);rows.append(t)
    rows.sort(key=lambda t:(-t['review'],t['in_two_lists'],t['tic']!='355307957',-t['gaia_eb_same_or_harmonic'],-float(t['snr'])))
    assert len(rows)==js(R/'summary.json')['near_long']
    writer(R/'outer.csv',list(rows[0]),rows)
    writer(R/'review.csv',list(rows[0]),[r for r in rows if r['review']])
    report=dict(total=len(rows),review=sum(r['review'] for r in rows),outside=sum(bool(r['review'] and not r['in_two_lists']) for r in rows),published=sum(r['in_two_lists'] for r in rows),
                kinds=dict(collections.Counter(r['dr4_nss_type'] for r in rows)))
    put(R/'outer.json',report);print(report);print([a['tic'] for a in rows if a['review']][:45])
if __name__=='__main__':main('--test' in sys.argv)
