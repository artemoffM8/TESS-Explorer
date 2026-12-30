"""If TESScut or bracketing failed in sector 1, use blind sector 2, once."""
from pixel_run import *
def main():
    q=readcsv(P/'queue.csv')
    todo=[r for r in q if not (P/'maps'/(key(r)+'.json')).exists()]
    if not todo:
        print('no failures');return
    table=lambda x:{r['tic']:r for r in readcsv(HERE/f'extra/{x}.csv')}
    alt=table('check');manifest=table('manifest')
    queue=[]
    for r in todo:
        t=r['tic'];a=manifest[t];z=alt[t]
        assert a['main_sector']==r['sector'] and a['sector']==z['sector']!=r['sector'] and z['strict_phase']=='1' and z['blind_passed']=='1'
        queue.append(dict(tic=t,sector=z['sector'],ra=r['ra'],dec=r['dec'],qlp='extra/raw/'+a['filename'],sha256=a['sha256'],mode='box',reason='alternative_sector',period=z['blind_period'],epoch=z['blind_epoch_btjd'],duration_h=z['blind_duration_h']))
    writecsv(P/'alternative.csv',queue)
    with ThreadPoolExecutor(3) as pool:out=list(pool.map(one,queue))
    rows=[r for r in out if 'status' in r]
    if rows:writecsv(P/'alternative_locations.csv',rows)
    missed=[r for r in out if 'status' not in r]
    if missed:writecsv(P/'alternative_issues.csv',missed)
    print('alternative',len(rows),'unmapped',len(missed))
if __name__=='__main__':main()
