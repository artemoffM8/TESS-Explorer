"""Remove the two sectors of the original search before repeating phase_audit."""
import sys
import numpy as np
from pathlib import Path
from collections import Counter
from phase_audit import check, read, write, N


def main(data, output):
    output.mkdir(parents=True,exist_ok=True)
    orbits, samples = read(data/'orbits.csv'),read(data/'timing.csv')
    sectors = {r['tic']:{r['sector'],r['sector2']} for r in read(Path(__file__).with_name('screen_sectors.csv'))}
    assert set(sectors) == {o['tic'] for o in orbits} and all(len(v)==2 for v in sectors.values())
    tested, excluded, eligible_baseline = [],[],[]
    for o in orbits:
        tic = o['tic']
        orig = [r for r in samples if r['tic']==tic and r['secondary']=='0']
        rows = [r for r in orig if r['sector'] not in sectors[tic]]
        counts = Counter(r['group'] for r in rows)
        minimum = len(rows)-max(counts.values())
        if len(counts)<3 or minimum<3:
            excluded.append(dict(tic=tic,retained=len(rows),seasons=len(counts),min_training_bins=minimum))
            continue
        tested.append(check(o, rows))
        eligible_baseline.append(check(o, orig))
    write(output/'omitted_by_tic.csv',tested)
    write(output/'omitted_exclusions.csv',excluded)
    summary = []
    for label, rows in (('original',eligible_baseline),('omitted',tested)):
        x = dict(sample=label,n=len(rows),rotations=N)
        for key in ('far','far_cv','full','full_cv'):
            for end in ('_passes','_expectation'):
                x[key+end]=sum(q[key+end] for q in rows)
        summary.append(x)
    write(output/'omitted_summary.csv',summary)


if __name__=='__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent)
