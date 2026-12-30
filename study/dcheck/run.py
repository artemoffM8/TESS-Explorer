"""Offline check and all tables. Requires NumPy, SciPy, Astropy."""
import subprocess,sys,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
for fn in ['astrometry','trials','spectra','controls','images']:
 subprocess.run([sys.executable,'-B',fn+'.py'],check=True,env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
