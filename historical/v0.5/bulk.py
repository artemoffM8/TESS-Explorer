"""Anonymous asynchronous query to Gaia TAP, with a temporary table of public TIC coordinates."""
from gaia import *
from astropy.table import Table
import re
from urllib.parse import urlsplit
srv='https://gea.esac.esa.int/tap-server/tap/async'
def curl(*args):
    v=subprocess.run(['curl','-sS','--connect-timeout','20','--max-time','180',*args],capture_output=True,check=True)
    return v.stdout
def getjob(batch,s):
    coords=batch/'sky.xml'
    if s and not coords.exists():
        t=Table(rows=[(int(a['tic']),float(a['ra']),float(a['dec'])) for a in s],names=['tid','lon','lat'],dtype=['i8','f8','f8'])
        t.write(coords,format='votable')
    if not (batch/'input.txt').exists():
        adql="""SELECT u.tid,g.source_id,g.ra,g.dec,g.phot_g_mean_mag FROM TAP_UPLOAD.tics AS u
        JOIN gaiadr4.gaia_source AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.lon,u.lat,0.00111112))"""
    else:adql=(batch/'input.txt').read_text()
    (batch/'adql.txt').write_text(adql)
    result=curl('-i','-F','PHASE=RUN','-F','REQUEST=doQuery','-F','LANG=ADQL','-F','FORMAT=csv',
       *(['-F','UPLOAD=tics,param:starfiles','-F','starfiles=@'+str(coords)] if s else []),'-F','QUERY='+adql,srv)
    found=re.search(r'(?im)^location:\s*([^\s]+)',result.decode())
    if not found:print(result[:90],result[-300:]);raise RuntimeError('No job')
    job=found[1].replace('http://','https://')
    if not job.startswith(srv+'/'):raise ValueError('bad job URL')
    (batch/'link').write_text(job)
    return job
def run(batch,s):
    batch.mkdir(exist_ok=True,parents=True)
    link=batch/'link'
    job=link.read_text() if link.exists() else getjob(batch,s)
    for i in range(90):
        time.sleep(min(20,4+i))
        phase=curl(job+'/phase').decode().strip()
        print(batch.name,i,phase[:52],flush=True)
        if phase=='COMPLETED':
            raw=curl(job+'/results/result')
            print(raw[:150],len(raw),flush=True)
            assert b'source_id' in raw[:130]
            (batch/'result.csv').write_bytes(raw)
            return
        if phase in ('ERROR','ABORTED'):
            print(curl(job+'/error')[:400]);raise ValueError('query failed')
    raise TimeoutError
if __name__=='__main__':run(HERE/'async/positions',readcsv(HERE/'base/repeats.csv'))
