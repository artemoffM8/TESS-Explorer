"""One omitted wavelength window at a time. Same data and line model. No independence assumption."""
import joint as j
from joint import *
def tests():
    start=np.load(D.parent/'input'/'joint.npz')['allparams']
    mask=j.valid.copy()
    rows=[]
    for mode in ('base','clean'):
        for omit in [None,0,1,2,3]:
            j.valid=mask.copy()
            if omit is not None:j.valid[:,omit]=False
            r,b,c,cb,_=direct(start=start,mode=mode)
            rows.append(dict(mode=mode,omit_nm=sp.ca[omit] if omit is not None else 'none',success=r['success'],gamma=b[11],sigma=np.sqrt(c[11,11]),jack=np.sqrt(cb[11,11]),K1=b[10],K12=b[8],K3=b[9],period=b[0]))
    j.valid=mask.copy()
    write(D.parent/'results'/'rv_windows.csv',rows)
if __name__=='__main__':tests()
