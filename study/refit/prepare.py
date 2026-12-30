"""Path and CSV helpers for the compact snapshot."""
from pathlib import Path
import numpy as np,csv,shutil,gzip,hashlib
D=Path(__file__).resolve().parent
I=D/'input';I.mkdir(exist_ok=True)
def write(p,rr):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,list(rr[0]));w.writeheader();w.writerows(rr)
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
TIC='311699919'
