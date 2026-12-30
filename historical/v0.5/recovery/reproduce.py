"""One-command local repeat including the original control check."""
from pathlib import Path
import sys,subprocess,hashlib
HERE=Path(__file__).resolve().parent
def hashes():
    return {f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in ('trials.csv','summary.csv','aliases.csv','pairs.csv','epoch_diagnostic.csv') if (HERE/f).exists()}
if __name__=='__main__':
    initial=hashes()
    for name in ['run.py','summarize.py','inspect_epochs.py']:
        subprocess.run([sys.executable,'-B',str(HERE/name)],cwd=HERE,check=True)
    if initial:
        final=hashes()
        changed=[name for name in initial if final.get(name)!=initial[name]]
        if changed:print('The following files are not identical byte-for-byte; compare software versions and rounding:',changed)
        else:print('Output CSV hashes agree.')
