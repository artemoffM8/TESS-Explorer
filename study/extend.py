"""Build the small local stellar-interpolation grid used here. No shell extraction of the tar archive."""
from core import *
import hashlib
import tarfile,io
src=D/'downloads/MIST.txz'
url='https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.4_UBVRIplus.txz'
if __name__=='__main__':
    a=[];t=[]
    with tarfile.open(src,mode='r|xz') as archive:
        for f in archive:
            if not f.name.endswith('.iso.cmd'):continue
            z=f.name.split('_feh_')[-1].split('_')[0]
            m=float(z[1:])*(-1 if z[0]=='m' else 1)
            if not -.76<m<.31:continue
            b=archive.extractfile(f).read()
            head=b[:3000].splitlines()[12].decode().split()[1:]
            assert head[13]=='Bessell_I' and head[29]=='TESS' and head[30]=='Gaia_G_EDR3'
            x=np.loadtxt(io.BytesIO(b),usecols=(1,3,4,5,6,7,29,30,31,32,14,15,16,33,0,13))
            ok=(x[:,1]>.32)&(x[:,1]<3.15)&(x[:,0]>=7)&(x[:,0]<=10.11)&(x[:,13]<=2)&(x[:,3]>3.2)
            v=x[ok];print(z,len(v),len(np.unique(v[:,0])),flush=True)
            a.append(v)
            t.append(dict(name=f.name,n=len(v),sha=hashlib.sha256(b).hexdigest()))
    x=np.vstack(a)
    assert np.array_equal(x[:,:-1],np.load(I/'mist.npz')['grid'])
    np.savez_compressed(I/'bessell.npz',mag=x[:,-1])
