"""Rebuild compact inputs from the local 20-object archive. No network access."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
from astropy.time import Time

HERE = Path(__file__).resolve().parent
IN = HERE / 'input'
IN.mkdir(exist_ok=True)
ROOT = (Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[2] / 'triples').resolve()
ARC = ROOT / 'gaia'
REF = 2457936.875
LB = 1.550519768e-8
provenance = []

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))

def save(name, table):
    with (IN / (name+'.csv')).open('w',encoding='utf-8',newline='') as h:
        w=csv.DictWriter(h, fieldnames=table[0],lineterminator='\n')
        w.writeheader()
        w.writerows(table)

def raw(dirname,name):
    f=dirname/'raw'/name
    data=gzip.decompress(f.with_suffix('.gz').read_bytes())
    meta=json.loads(f.with_suffix('.json').read_text())
    digest=hashlib.sha256(data).hexdigest()
    assert digest==meta['sha256']
    provenance.append(dict(file=str(f.relative_to(ROOT)),sha256=digest,utc=meta.get('start',meta.get('date')),url=meta['url']))
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))

def btjd(day,ref=REF):
    return float(Time(ref,float(day),format='jd',scale='tcb').tdb.jd-2457000.)

def elements(q, idx=''):
    p,tp,e,w=[q[k+idx] for k in ('period','t_periastron','eccentricity','arg_periastron')]
    return dict(period_tdb_d=float(p)*(1-LB),tperi_btjd=btjd(tp),e=e,omega_deg=w,
                period_tcb_d=p,tperi_tcb_d=tp,ref_jd_tcb=REF,
                period_error_tcb_d=q['period'+idx+'_error'],tperi_error_d=q['t_periastron'+idx+'_error'],
                e_error=q['eccentricity'+idx+'_error'],omega_error_deg=q['arg_periastron'+idx+'_error'])

T={q['tic']:q for q in rows(ROOT/'targets.csv')}
inner={q['tic']:q for q in rows(ROOT/'tess'/'seeds.csv')}
assert len(T)==20
assert {q['ref_epoch'] for q in rows(ARC/'gaia_source.csv')}=={'2017.5'}
nss=raw(ARC,'nss_two_body_orbit_0')
multi=raw(ARC,'nss_multiple_orbits_0')
rvs=raw(ARC,'rvs_two_body_orbit_0')
assert len(nss)==33 and len(multi)==len(rvs)==1
orbits=[]; spec=[]; epochs=[]
for tic,target in T.items():
    sid=target['gaia_dr4']
    items=[q for q in nss if q['source_id']==sid]
    q,=[q for q in items if q['solution_type']=='Orbital']
    assert float(q['period'])==float(target['dr4_nss_period'])
    assert not any(r['semi_amplitude_primary'] and float(r['period'])>30 for r in items)
    orbits.append(dict(tic=tic,source_id=sid,**elements(q),solution_id=q['solution_id'],
                       inclination_deg=q['inclination'],a0_mas=q['semi_major_axis'],parallax_mas=q['parallax'],
                       inner_tdb_d=inner[tic]['p'],inner_epoch_btjd=inner[tic]['t0']))
    for table,records,idx in [('nss_multiple_orbits',multi,'2'),('rvs_two_body_orbit',rvs,'')]:
        for r in records:
            if r['source_id']==sid:
                spec.append(dict(tic=tic,source_id=sid,solution_id=r['solution_id'],table=table,
                                 type=r.get('solution_type','astrometry_assisted'),**elements(r,idx),
                                 K_kms=r['semi_amplitude_primary'+idx],K_error_kms=r['semi_amplitude_primary'+idx+'_error']))
    for r in raw(ROOT/'rv','rv_'+tic):
        assert r['source_id']==sid
        epochs.append(dict(tic=tic,transit_id=r['transit_id'],source_id=sid,valid=r['rv_validity_flag'],
                           reason=r['rv_invalid_reason'],time_tcb=r['obs_time_rv'],
                           btjd=btjd(r['obs_time_rv'],2455197.5) if r['obs_time_rv'] else '',
                           rv_kms=r['radial_velocity'],err_kms=r['radial_velocity_error']))
assert len(spec)==2 and len(epochs)==773
save('orbits',orbits)
save('spectroscopic',spec)
save('epochs',epochs)
clk=rows(ROOT/'TESS-20-OC.csv')
keys='tic secondary sector sub n btjd cycle delta_s group'.split()
obs=[{k:q[k] for k in keys} for q in clk if q['tic'] in T]
assert len(obs)==654 and {q['tic'] for q in clk if q['tic'] not in T}=={'278956474B'}
save('timing',obs)
for f in ['targets.csv','TESS-20-OC.csv','tess/seeds.csv','gaia/gaia_source.csv']:
    provenance.append(dict(file=f,sha256=hashlib.sha256((ROOT/f).read_bytes()).hexdigest(),utc='',url=''))
save('sources',provenance)
print(len(orbits),'NSS shapes,',len(spec),'RV orbits,',len(epochs),'single-RV entries,',len(obs),'timing bins')
