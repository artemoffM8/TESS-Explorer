"""Run from any directory. Supply --spectra to refit all Gaia RVS profiles."""
from pathlib import Path
import subprocess,sys,csv
root=Path(__file__).resolve().parent
steps=['test20','controls','qlp','late','sensitivity','phase20','combine','held']
if '--spectra' in sys.argv:steps.insert(0,'extract')
for program in steps:
    subprocess.run([sys.executable,'-B',str(root/(program+'.py'))],check=True)
with (root/'results/full20.csv').open() as f: targets=list(csv.DictReader(f))
assert len(set(x['tic'] for x in targets))==20 and sum(int(x['n_rv']) for x in targets)==779
t=next(i for i in targets if i['tic']=='311699919')
for key,v in dict(circular_hits=3402,catalogue_hits=1475,n_donor=3601,native_either=7,
                  target_either=22,freq_hits=63).items():
    assert int(t[key])==v,(key,t[key],v)
with (root/'results/late_frames.csv').open() as f:frames=list(csv.DictReader(f))
assert sum(int(x['n_compared']) for x in frames)==31134
assert all(float(x['lag0'])>.7 for x in frames)
with (root/'results/qlp_test.csv').open() as f:samples=list(csv.DictReader(f))
assert len(samples)==4 and all(int(x['n_matched'])==62 for x in samples)
print('Verified 20 targets, 779 spectra, 31134 aligned late time stamps and 62 paired primary minima.')
