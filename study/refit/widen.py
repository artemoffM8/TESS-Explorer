"""Repeat the fixed-year test after relaxing the parallax, size and orientation box."""
import joint as j
import numpy as np

def main():
    x = np.load(j.D.parent / "input"/ "joint.npz")["allparams"]
    j.low[4:8] = [5., -240., .01, .001]
    j.high[4:8] = [175., 420., 30., 30.]
    out=[]
    for mode in ("base","clean"):
        for tag in ("catalog","large","negative"):
            init=x.copy()
            if tag!="catalog":
                init[4:8]=[98.,98.,18.,15.] if tag=="large" else [74.,277.,2.,.7]
            q,_,_,_,_=j.direct(start=init,mode=mode,fix={"P":365.25})
            out.append(dict(start=tag, **{k:q[k] for k in
                "mode success nfev Q AL_RMS t1_RMS t2_RMS parallax photocentre omega inclination node_AB".split()}))
            print(out[-1])
    j.write(j.D.parent/"results"/"widen.csv", out)

if __name__=="__main__":
    main()
