"""Optional extraction from public EPOCH_IMAGE CSV. Rerunning the analysis uses only images.npz."""
import csv,io,gzip,sys,zlib,zipfile,struct
from pathlib import Path
import numpy as np
def unpack(fn):
 b=Path(fn).read_bytes()
 if b[:2]==b'PK':
  if zipfile.is_zipfile(io.BytesIO(b)):
   with zipfile.ZipFile(io.BytesIO(b)) as z:b=z.read(z.namelist()[0])
  else:
   n,k=struct.unpack_from('<HH',b,26);b=zlib.decompressobj(-15).decompress(b[30+n+k:])
   b=b[:b.rfind(b'\n')+1]
 if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
 return list(csv.DictReader(io.StringIO(b.decode())))
def extract(fn,label):
 out=[]
 for r in unpack(fn):
  if len(r)!=35 or r['g_class'] not in ['0','1']:continue
  ar=lambda k:np.fromstring(r[k][1:-1].replace('null','nan'),sep=',')
  b=ar('background')[2:]
  im=ar('af19_samples')[108:].reshape(8,18,12)-b[:,None,None]
  # Retain along-scan profiles for full and central AC apertures.
  out.append(dict(id=int(r['transit_id']),pf=ar('scan_pos_angle')[5],fov=1+((int(r['transit_id'])>>15)&3),row=int(r['ccd_row']),gate=ar('gates')[2:].astype(int),scale=ar('sample_size_al')[2:],bkg=b,al=im.sum(axis=2),core=im[:,:,3:9].sum(axis=2)))
 print(label,len(out))
 return {label+'_'+k:np.array([r[k]for r in out])for k in out[0]}
if __name__=='__main__':
 data=extract(sys.argv[1],'D')
 if len(sys.argv)>2:data.update(extract(sys.argv[2],'A'))
 from pre import R
 good=np.isin(data['D_id'],[int(r['transit_id']) for r in R])
 Aidx=np.unique(np.argmin(abs(data['A_id'][:,None]-data['D_id'][good][None,:]),axis=0))
 data={k:(x[good]if k.startswith('D_') else x[Aidx]) for k,x in data.items()}
 np.savez_compressed('images.npz',**data)
