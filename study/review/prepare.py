"""Optional extraction from two Gaia DR4 EPOCH_IMAGE CSV files, columns entirely unchanged."""
import csv, gzip, json, hashlib, sys, os
import numpy as np
from pathlib import Path
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../../quad311/dcheck')
r=list(csv.DictReader((src/'image_widths.csv').open()))
meta=json.loads((src/'parameters.json').read_text())['sources']
out={k:np.array([float(v[k]) for v in r]) for k in ['group','angle','ac','al','flag64','ipd','ccd_row','fov','gate0','bg']}
t=list(csv.DictReader((src/'al.csv').open()))
assert [a['transit_id'] for a in t]==[a['transit_id'] for a in r]
out['time']=np.array([float(v['t_tcb']) for v in t])
out['mask']=(out['flag64']==0)&(out['ipd']<.09)
al={q['transit_id']:q for q in csv.DictReader(gzip.open(src/'neighbor.gz','rt'))}
out['ac_rate']=np.array([float(al[q['transit_id']]['ac_rate'])for q in r])
out['zeta']=np.array([float(al[q['transit_id']]['zeta'])for q in r])
for name,key in [('D','transit_id'),('A','abc_id')]:
 fn=Path('image'+name+'.tmp')
 tab={row['transit_id']:row for row in csv.DictReader(fn.open())}; sid=next(iter(tab.values()))['source_id']
 assert hashlib.sha256(fn.read_bytes()).hexdigest()==meta['image'+sid]['sha256']
 idx=[q[key] for q in r];out[name+'id']=np.array(idx,np.int64)
 assert len(set(idx))==len(r)
 def get(k):
  return np.stack([np.fromstring(tab[i][k][1:-1].replace('null','nan'),sep=',')for i in idx])
 for k in ['sample_size_al','sample_size_ac','shear_term_al','shear_term_ac','gates','background']:
  out[name+k]=get(k)[:,2:].astype('f4')
 out[name+'window']=get('af19_samples')[:,108:].reshape(-1,8,18,12).astype('f4')
np.savez_compressed('windows.npz',**out)
Path('sources.json').write_text(json.dumps({k:v for k,v in meta.items() if k.startswith('image')},indent=2))
