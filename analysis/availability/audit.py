"""Cross-check local Gaia spectra, orbital records, RV epochs and timing bins."""
from pathlib import Path
import csv
import gzip
from hashlib import sha256
import io
import json
import zipfile
import numpy as np
from astropy.io import fits
from one_template import read, save, accepted


def table(b):
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))


DATA = Path(__file__).resolve().parents[1] / "control" / "data"


def fetch(name):
    key = DATA / 'raw' / name
    m = json.loads(key.with_suffix('.json').read_bytes())
    b = gzip.decompress(key.with_suffix('.gz').read_bytes())
    assert sha256(b).hexdigest() == m['sha256']
    return m, b


def check_spectra(tic, sid, expected):
    info, body = fetch('spec_'+tic)
    names = set()
    points, good = [], []
    with zipfile.ZipFile(io.BytesIO(body)) as fits_set:
        for name in fits_set.namelist():
            assert sid+'-' in name and name.endswith('.fits')
            transit = name.rsplit('-',1)[-1].split('.')[0]
            assert transit not in names
            names.add(transit)
            with fits.open(io.BytesIO(fits_set.read(name)), memmap=False) as ff:
                data = ff[1].data
                x, y, e = [data[k] for k in ('wavelength','flux','flux_error')]
                assert np.all(np.diff(x)>0)
                points.append(len(x))
                good.append(int(np.count_nonzero(np.isfinite(y) & np.isfinite(e) & (e>0))))
    assert names == expected
    return dict(n_spectra=len(names), n_pixels_min=min(points), n_pixels_max=max(points),
                n_nonempty=sum(n>0 for n in good), min_finite_pixels_positive_unc=min(good),
                spectra_sha256=info['sha256'], spectra_utc=info.get('date',''), spectra_url=info['url'])


def main():
    orbits, observations, epochs, spec = [read('cohort/input/'+k) for k in
        ('orbits','timing','epochs','spectroscopic')]
    catalogue = {r['tic']:r['table'] for r in spec}
    out = []
    _, nss = fetch('nss_two_body_orbit_0')
    entries = {r['source_id']:r for r in table(nss) if r['solution_type']=='Orbital'}
    obs = table((DATA/'phase/TESS-20-OC.csv').read_bytes())
    times = table((DATA/'events.csv').read_bytes())
    for o in orbits:
        tic, sid = o['tic'],o['source_id']
        orbit = entries[sid]
        for a,b in [('period','period_tcb_d'),('t_periastron','tperi_tcb_d'),
                    ('eccentricity','e'),('arg_periastron','omega_deg')]:
            assert float(orbit[a]) == float(o[b])
        primary = [r for r in observations if r['tic']==tic and r['secondary']=='0']
        actual = [r for r in obs if r['tic']==tic]
        assert [{k:r[k] for k in observations[0]} for r in actual]==[r for r in observations if r['tic']==tic]
        events = [r for r in times if r['tic']==tic and r['secondary']=='0' and r['good']=='1']
        _, raw = fetch('rv_'+tic)
        single = table(raw)
        _, sb2 = fetch('sb2_'+tic) if (DATA/'raw'/('sb2_'+tic+'.gz')).exists() else (None,b'')
        double = table(sb2) if sb2 else []
        expected = {r['transit_id'] for r in single+double}
        assert all(r['source_id']==sid for r in single+double)
        assert len(expected) == len(single)+len(double)
        subset = [r for r in epochs if r['tic']==tic]
        assert len(single)==len(subset)
        for raw_r, r in zip(single,subset):
            for a,b in [('source_id','source_id'),('transit_id','transit_id'),('obs_time_rv','time_tcb'),
                        ('radial_velocity','rv_kms'),('radial_velocity_error','err_kms'),
                        ('rv_validity_flag','valid'),('rv_invalid_reason','reason')]:
                assert raw_r[a]==r[b]
        out.append(dict(tic=tic, gaia_dr4_id=sid, nss_period_tdb_d=o['period_tdb_d'],
                        primary_seasons=len({r['group'] for r in primary}),
                        primary_bins=len(primary), secondary_bins=len(actual)-len(primary),
                        primary_events_in_bins=sum(int(r['n']) for r in primary),
                        primary_events_good=len(events), rvs_single=len(single),
                        rvs_single_used=sum(accepted(r) for r in subset),
                        rvs_double=len(double), long_rv_orbit=catalogue.get(tic,''),
                        **check_spectra(tic,sid,expected)))
    assert len(out)==20
    save('audit.csv',out)
    for k in ('n_spectra','n_nonempty','rvs_single','rvs_single_used','rvs_double','primary_bins',
              'secondary_bins','primary_events_in_bins','primary_events_good'):
        print(k,sum(r[k] for r in out))
    print('Smallest number of pixels with flux and positive finite uncertainty:',
          min(r['min_finite_pixels_positive_unc'] for r in out))


if __name__ == '__main__':
    main()
