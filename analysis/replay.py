"""Reproduce the reduced analyses offline with Python 3, NumPy, SciPy, Astropy."""
import subprocess,sys,csv
from pathlib import Path
root=Path(__file__).resolve().parent
def table(path):
 with (root/path).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def index(path,k='tic'):
 return {x[k]:x for x in table(path)}
def summary():
 meta=index('cohort/results/primary.csv')
 extra=index('tests/results/external20.csv')
 held={x['tic']:x for x in table('cohort/results/held.csv')if x['series']=='primary'}
 records=[]
 for rank,x in enumerate(sorted(table('cohort/results/dense.csv'),key=lambda v:float(v['phase_fraction'])),1):
  t=x['tic'];m=meta[t];f=extra[t];q=held[t]
  records.append(dict(phase_rank=rank,tic=t,gaia_dr4_id=m['source_id'],period_days=m['period_tdb_d'],
    seasons=m['seasons'],sectors=m['primary_sectors'],timing_bins=m['primary_bins'],
    linear_rms_s=x['linear_s'],orbit_rms_s=x['own_s'],rms_ratio=x['ratio'],
    shifted_hits=x['phase_hits'],shifted_total=x['phase_n'],shifted_fraction=x['phase_fraction'],
    peer_hits=x['donor_hits'],peers=x['donor_n'],external_hits=f['hits'],external_total=f['total'],
    held_status=q['status'],held_linear_s=q['linear_s'],held_orbit_s=q['own_s'],
    held_phase_hits=q['shifts_as_good'],held_phase_trials=q['shift_n'],held_peers=q['donors_as_good'],
    illustrative_20_phase=x['family_phase_rank_fraction'],illustrative_20_ratio=x['family_ratio_fraction']))
 assert len(records)==20 and records[0]['tic']=='311699919'
 assert records[0]['shifted_hits']=='180' and records[0]['external_hits']=='40'
 with (root/'controls-20.csv').open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,records[0].keys());w.writeheader();w.writerows(records)
if __name__=='__main__':
 for name in ('cohort/run.py','cohort/sensitivity.py','tests/check.py','tests/matrix.py','tests/reconcile.py','clock/clock.py','schedule/schedule.py'):
  print(name,flush=True)
  subprocess.run([sys.executable,'-B',str(root/name)],cwd=root,check=True)
 summary()
 rows={(r['control'],r['statistic']):r for r in table('tests/results/controls.csv')}
 assert rows['phase','fixed_held']['hits']=='1490'
 assert rows['foreign','fixed_held']['hits']=='13'
 assert len(table('sources/references.csv'))==26
 assert len(table('sources/esa_latest.csv'))==2
 assert len(table('schedule/visits.csv'))==4
 assert abs(float(table('schedule/changes.csv')[0]['free'])-23.50828)<0.001
 assert abs(float(table('tests/results/conditional.csv')[0]['ratio_fixed_phase'])-1.06063)<1.e-4
 assert abs(float(table('clock/results/templates.csv')[1]['rms_s'])-92.7634)<.001
 print('All checks passed.')
