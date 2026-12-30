"""Remove the upstream outer-corrected ephemeris from spectral template training."""
import csv
import numpy as np
from validation import t, groups, fit, velocity_trials, far, allp, ROOT, save

def extract():
    with (ROOT.parent/"input"/"seeds.csv").open(newline="") as src:
        seed = next(csv.DictReader(src))
    phase = (t-float(seed["t0"]))/float(seed["p"])%1
    z = -np.sin(2*np.pi*phase)
    for name,keep in (("all",allp),("clean",far)):
        records = []
        for g in np.unique(groups[keep]):
            hold = groups==g
            desc,q,_ = fit(mask=keep & ~hold,fix={2:0,14:0},Z=z)
            if not desc["converged"]:
                raise RuntimeError(f"Spectral fit failed for {name} group {g}")
            for j in np.flatnonzero(hold & keep):
                records.append(dict(btjd=t[j],phase=phase[j],block=g,**velocity_trials(q,j,Z=z)))
        save("seed_"+name+".csv",records)
if __name__=="__main__":
    extract()
