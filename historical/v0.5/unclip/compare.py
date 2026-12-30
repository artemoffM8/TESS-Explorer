"""Reevaluate only the choice of minimum in the independently found periods."""
from measure import *
def metric(a,b,phase_a=0.,phase_b=0.):
    p=a['period'];e=a['epoch_btjd']+p*phase_a
    pn=b['period'];en=b['epoch_btjd']+pn*phase_b
    n=round((b['mid_btjd']-e)/p)
    return abs(s.centered(e+n*p,pn,en))*24

def test_pair(a,b,z):
    offset=metric(a,b);gap=abs(b['mid_btjd']-a['mid_btjd'])
    n=abs(round((b['mid_btjd']-a['epoch_btjd'])/a['period']))
    drift=n*24*abs(a['period']-b['period'])
    matched=abs(b['period']/a['period']-1)<.01
    passed=int(z['blind_passed']);strict=int(passed and matched and offset<1)
    assert matched==bool(int(z['period_match']))
    if matched:assert abs(offset-float(z['phase_offset_h']))<1e-6,(a['tic'],offset,z['phase_offset_h'])
    assert strict==int(passed and str(z['strict_phase'])=='1')
    missed=int(matched and passed and not strict)
    both=int(a['a_ok'] and b['a_ok'] and a['b_ok'] and b['b_ok'])
    flip=int({a['deeper'],b['deeper']}=={'A','B'})
    any_b=int((a['deeper']=='B')!=(b['deeper']=='B'))
    ba=metric(a,b,a['b_phase'],0);ab=metric(a,b,0,b['b_phase'])
    change=(ba if a['deeper']=='B' else ab) if any_b else ''
    ref=metric(a,b,a['a_phase'],b['a_phase'])
    consistency='';deep='';shallow='';ratio='';unclip='';clipped='';rescue=0;paired=0;support=0
    if flip:
        depth=[];phase=[];other=[]
        for r in [a,b]:
            win='a' if r['deeper']=='A' else 'b';lose='b' if win=='a' else 'a'
            depth.append(r[win+'_depth_ppt']/r[lose+'_depth_ppt']);phase.append(r[win+'_phase']);other.append(r[lose+'_phase'])
        deep=metric(a,b,*phase);shallow=metric(a,b,*other)
        consistency=abs(s.centered((phase[0]-other[0])-(phase[1]-other[1]),1.,0.))*24*a['period']
        ratio=max(depth)/min(depth)
        c=a if a['deeper']=='B' else b
        unclip=c['unclip_b'];clipped=int(c['b_clip_frac']>=.2)
        rescue=int(missed and change<1)
        paired=int(rescue and deep<1 and shallow<1 and ref>=1 and ratio<2 and consistency<1)
        support=int(paired and unclip and clipped and c['clip_replay'])
    return dict(tic=a['tic'],sector=a['sector'],sector2=b['sector'],period=a['period'],period2=b['period'],
                match=int(matched),pass2=passed,strict=strict,phase_miss=missed,gap_d=gap,drift_proxy_h=drift,
                phase_h=offset if matched else '',refined_aa_h=ref,ba_h=ba,ab_h=ab,depth_order=a['deeper']+'/'+b['deeper'],
                both_dips=both,cross_alignment=int(missed and both and ba<1 and ab<1),flip=flip,change_only_h=change,both_deep_h=deep,both_shallow_h=shallow,
                phase_separation_error_h=consistency,depth_ratio_spread=ratio,clipped=clipped,unclip_b=unclip,
                swap_within_hour=rescue,swap_both=paired,swap_supported=support)
