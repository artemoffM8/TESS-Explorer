from bulk import *
def coords(s):
    cond=' OR '.join("1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',%.8f,%.8f,0.00111112))"%(float(t['ra']),float(t['dec'])) for t in s)
    return 'SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag FROM gaiadr4.gaia_source AS g WHERE '+cond
def processq(label,s,q):
    b=HERE/'async'/label;b.mkdir(parents=True,exist_ok=True)
    (b/'input.txt').write_text(q)
    run(b,s)
if __name__=='__main__':
    s=readcsv(HERE/'base/repeats.csv')[112:212]
    processq('direct',s,coords(s))
