"""Public MAST QLP S3 follow-up data. Default mode reads the frozen extra/manifest.csv."""
import argparse, csv, hashlib, json, math, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE))
import sample as src
from astropy.io import fits
import numpy as np
from io import BytesIO

RAW=HERE/'raw'
MANIFEST=HERE/'manifest.csv'


def write(dest,rows):
    tmp=dest.with_suffix('.tmp')
    with tmp.open('w',newline='',encoding='utf-8') as f:
        out=csv.DictWriter(f, list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    tmp.replace(dest)


def primaries(partial=False):
    cut=json.loads((BASE/'pilot_thresholds.json').read_text())['methods']['clean']['cut']
    master=BASE/'sample.csv'
    if partial and not master.exists(): master=BASE/'ingest/partial.csv'
    catalog={r['tic']:r for r in src.read(master) if r['split']=='expansion'}
    if partial:
        raw=[entry for path in sorted((BASE/'cache').glob('group-*.json'))
             for entry in json.loads(path.read_text()) if entry['tic'] in catalog]
        assert all(z['sha']==catalog[z['tic']]['sha256'] for z in raw)
        det={z['tic']:z['det'] for z in raw if 'det' in z}
        sap={z['tic']:z['sap'] for z in raw if 'sap' in z}
    else:
        det={z['tic']:z for z in src.read(BASE/'results'/'det.csv') if z['tic'] in catalog}
        sap={z['tic']:z for z in src.read(BASE/'results'/'sap.csv') if z['tic'] in catalog}
    selected=[]
    for tic,r in det.items():
        if not (int(r['passed']) and int(r['n_repeated'])>=3 and float(r['snr'])>=9):continue
        row=catalog[tic]
        other=sap.get(tic,{})
        agree=bool(other and abs(float(other['period'])/float(r['period'])-1)<.01)
        selected.append(dict(r,tic=tic,sector=row['sector'],ra=row['ra'],dec=row['dec'],
                 split='expansion',origin='DET',threshold=cut,method='clean',
                 sap_agree=int(agree),sap_period=other.get('period',''),sap_passed=other.get('passed','')))
    return sorted(selected,key=lambda x:(-x['sap_agree'],-float(x['score']),int(x['tic'])))


def pointing_vectors():
    table=np.loadtxt(HERE/'pointings.csv',delimiter=',',skiprows=1)
    assert np.array_equal(table[:,0],np.arange(1,99))
    ra,dec,roll=np.deg2rad(table[:,1:]).T
    cos,sin=np.cos,np.sin
    pole=np.column_stack([cos(ra)*cos(dec),sin(ra)*cos(dec),sin(dec)])
    north=np.column_stack([-cos(ra)*sin(dec),-sin(ra)*sin(dec),cos(dec)])
    east=np.column_stack([-sin(ra),cos(ra),np.zeros_like(ra)])
    axis=north*cos(roll[:,None])-east*sin(roll[:,None])
    return np.array([pole*cos(theta)+axis*sin(theta) for theta in np.deg2rad([-36,-12,12,36])])


CENTERS=pointing_vectors()


def nearest(row):
    ra,dec=np.deg2rad([float(row['ra']),float(row['dec'])])
    vec=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    return np.rad2deg(np.arccos(np.clip(np.max(CENTERS@vec,axis=0),-1,1)))


def sequence(row):
    s=int(row['sector'])
    distances=nearest(row)
    assert distances[s-1]<20, (s,row['tic'],distances[s-1])
    return sorted((j for j in range(1,99) if j!=s and distances[j-1]<20),
                   key=lambda j:(abs(j-s), j))


def query(task):
    tic,s=int(task['tic']),int(task['sector'])
    found=[]
    visited=[]
    choices=sequence(task)
    for sector in choices:
        if found: break
        filename=f's{sector:04}-{tic}.fits'
        url=src.link(sector,tic)
        path=RAW/filename
        missing=HERE/'miss'/(filename+'.txt')
        visited.append(sector)
        if missing.exists():
            continue
        if path.exists():
            data=path.read_bytes()
        else:
            try: data=src.get(url)
            except ValueError as exc:
                if '404' in str(exc) and 'NoSuchKey' in str(exc):
                    missing.write_text('absent')
                    continue
                raise
        with fits.open(BytesIO(data),memmap=False) as hd:
            h,tab=hd[0].header,hd[1].data
            assert int(h['TICID'])==tic and int(h['SECTOR'])==sector
            cadence=round(float(hd[1].header['TIMEDEL'])*86400)
            flux='DET_FLUX' if 'DET_FLUX' in tab.names else 'KSPSAP_FLUX'
            valid=((tab['QUALITY']&1073766143)==0) & np.isfinite(tab['TIME'])
            if sector>=94: valid&=(tab['QUALITY'] & (1<<29))==0
            sap_n=int((valid & np.isfinite(tab['SAP_FLUX'])).sum())
            det_n=int((valid & np.isfinite(tab[flux])).sum())
            if min(sap_n,det_n)*cadence < 4*86400:
                missing.write_text(f'low coverage {sap_n} {det_n}')
                continue
            row=dict(tic=tic,sector=sector,main_sector=s,cadence_s=cadence,n=len(tab),
                     camera=int(h['CAMERA']),ccd=int(h['CCD']),clean_sap_n=sap_n,
                     clean_det_n=det_n,filename=filename,url=url,sha256=hashlib.sha256(data).hexdigest())
        if not path.exists():
            path.write_bytes(data)
        found.append(row)
    low=[j for j in visited if (p:=HERE/'miss'/f's{j:04}-{tic}.fits.txt').exists() and p.read_text().startswith('low')]
    reason=('ok' if found else 'no_nearby_pointing' if not choices else 'low_coverage' if low else 'no_v01_file')
    return found,dict(tic=tic,main_sector=s,sectors_checked='|'.join(map(str,visited)),n_found=len(found),
                      n_possible=len(choices),low_coverage='|'.join(map(str,low)),status=reason)


def download(row):
    sector,tic=int(row['sector']),int(row['tic'])
    if row['url']!=src.link(sector,tic) or row['filename']!=f's{sector:04}-{tic}.fits':
        raise ValueError('Bad path')
    path=RAW/row['filename']
    data=path.read_bytes() if path.exists() else src.get(row['url'])
    if hashlib.sha256(data).hexdigest()!=row['sha256']:
        raise ValueError(f'Checksum failed {path.name}')
    if not path.exists():path.write_bytes(data)
    return len(data)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--discover',action='store_true')
    parser.add_argument('--partial',action='store_true')
    args=parser.parse_args()
    RAW.mkdir(exist_ok=True)
    with ThreadPoolExecutor(7) as pool:
        if args.discover:
            (HERE/'miss').mkdir(exist_ok=True)
            tasks=primaries(args.partial)
            rows=[];coverage=[]
            print('Targets',len(tasks),flush=True)
            for batch,summary in pool.map(query,tasks):
                rows+=batch
                coverage.append(summary)
                if len(coverage)%10==0 and rows:
                    write(HERE/'interim.csv',rows)
                    print('Scanned',len(coverage),'Files',len(rows),flush=True)
            write(HERE/('interim.csv' if args.partial else 'manifest.csv'),rows)
            write(HERE/'coverage.csv',coverage)
        else:
            rows=src.read(MANIFEST)
        print('Files',len(rows),'Stars',len(set(r['tic'] for r in rows)),'Bytes',sum(pool.map(download,rows)),flush=True)


if __name__=='__main__':main()
