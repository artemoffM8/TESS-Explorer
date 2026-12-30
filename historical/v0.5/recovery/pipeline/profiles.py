"""Compact diagnostic profiles for *every* target. Median of each bin, original cadence."""
from search import *
import json
N=96
def profile(t,y,p,zero,q):
    ok=np.isfinite(t)&np.isfinite(y)&(q==0)
    y,t=y[ok],t[ok]
    y=(y/np.median(y)-1)*1000
    j=np.floor(((t-zero)/p+.5)%1*N).astype(int)%N
    n=np.bincount(j,minlength=N)
    right=n.cumsum()-n+(n//2)
    left=right-(n%2==0)
    y=y[np.lexsort((y,j))]
    vals=.5*(y[right.clip(0,len(y)-1)]+y[left.clip(0,len(y)-1)])
    return [float(v) if m else None for v,m in zip(vals.round(3),n)]
import base64,struct
from io import BytesIO
def encode(values):
    v=np.asarray(values,dtype=float);k=max(.00001,float(np.nanmax(abs(v)))/127)
    data=np.nan_to_num(np.rint(v/k),nan=-128).astype('int8')
    return base64.b64encode(struct.pack('<f',k)+data.tobytes()).decode()
