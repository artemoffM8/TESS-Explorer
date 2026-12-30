"""One row per system. All fractions are on [0,1]."""
from sensitivity import results
from scoring import save

def main():
    main=[v for v in results('recheck21') if v['count_in_family']=='1']
    spectra={r['tic']:r for r in results('full20')}
    fresh={r['tic']:r for r in results('seed20')}
    rows=[]
    for r in main:
        tic=r['tic']
        a=spectra[tic];b=fresh[tic]
        record={'tic':tic,'period_d':a['period_days'],'seasons':a['seasons'],'bins':a['bins']}
        record.update({'timing_'+k:r[k] for k in ('rms_linear','rms_gaia','ratio','held_linear','held_gaia',
                       'frac_all','frac_far','both_pass','null_both','full_kepler_fraction','held_kepler_fraction')})
        record.update({'rv_'+k:a[k] for k in ('n_rv','bad_train_blocks','bad_rv_fits','edge1','edge2','year_s',
                       'circular_s','circular_fraction','circular_rank','catalogue_s','catalogue_fraction','catalogue_rank')})
        record.update({'seed_'+k:b[k] for k in ('circular_rank','catalogue_rank')})
        record.update({k:a[k] for k in ('n_draws','permuted_hits','block_sign_hits','n_donor','native_either',
                      'target_either','n_freq','freq_hits','inside_scan')})
        rows.append(record)
    assert len(rows)==len(set(r['tic'] for r in rows))==20
    save('results/comparison.csv',rows)
if __name__=='__main__':main()
