"""Per-epoch velocities not conditioned on the long orbit. Difference nulls any common slit zero-point."""
from model import *
def read(name):return list(csv.DictReader((ROOT/name).open()))
def solve(X,y):return np.linalg.lstsq(X,y,rcond=None)[0]
def residual(X,y):return y-X@solve(X,y)
def rms(y):return np.sqrt(np.mean(y**2))
