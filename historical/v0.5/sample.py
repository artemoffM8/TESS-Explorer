"""MAST QLP public FITS sample for TESS Explorer 1M."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse, csv, hashlib, http.client, math, random, re, ssl, struct
import threading, time, urllib.parse

BASE = Path(__file__).resolve().parent
RAW = BASE / 'raw'
ING = BASE / 'ingest'
MANIFEST = BASE / 'sample.csv'
HOST = 'stpubdata.s3.amazonaws.com'
PREFIX = f'https://{HOST}/'
SECTORS = tuple(range(1,14))
EXCLUDE = {2211313, 2211322, 2211371, 100138730, 114856917, 100014350,
           200226468, 200642707, 200656209, 300008948}
SEED = 938271041
HARD = 1073766143
FIELDS = ('tic','sector','split','tmag','flagged_pct','url','sha256','filename',
          'n','hard','flagged','camera','ccd','ra','dec','draw')
LOCAL = threading.local()
TLS = ssl.create_default_context(cafile='/etc/ssl/cert.pem' if Path('/etc/ssl/cert.pem').is_file() else None)


def get(url):
    if not url.startswith(PREFIX):
        raise ValueError(url)
    for n in range(5):
        con = getattr(LOCAL, 'con', None)
        if con is None:
            con = LOCAL.con = http.client.HTTPSConnection(HOST, timeout=20, context=TLS)
        try:
            con.request('GET', url[len(PREFIX)-1:])
            resp = con.getresponse()
            data = resp.read()
            if resp.status == 200:
                return data
            if resp.status not in (429, 500, 502, 503, 504):
                raise ValueError((url,resp.status,data[:160]))
            raise OSError(resp.status)
        except (OSError, http.client.HTTPException):
            con.close()
            LOCAL.con = None
            if n==4:
                raise
            time.sleep(2**n)


def link(s, tic):
    label = f's{s:04}'
    tid = f'{tic:016}'
    folders = '/'.join(tid[j:j+4] for j in range(0,16,4))
    return f'{PREFIX}mast/hlsp/qlp/{label}/{folders}/hlsp_qlp_tess_ffi_{label}-{tid}_tess_v01_llc.fits'


def header(data, offset):
    fields = {}
    for i in range(offset, len(data), 80):
        key = data[i:i+8].strip().decode('ascii')
        if key == 'END':
            return fields, ((i+80+2879)//2880)*2880
        fields[key] = data[i+10:i+30].strip().decode('ascii').strip("'").strip()
    raise ValueError('Invalid FITS header')


def metadata(data, sector, tic, draw):
    h, off = header(data, 0)
    tab, off = header(data, off)
    if (len(data)%2880 or int(h['TICID'])!=tic or int(h['SECTOR'])!=sector
            or h['NAXIS']!='0' or tab['XTENSION']!='BINTABLE'
            or [tab[f'TTYPE{i}'] for i in (1,3,6)] != ['TIME','SAP_FLUX','QUALITY']
            or [tab[f'TFORM{i}'] for i in range(1,7)] != list('DJEEEJ')
            or tab['NAXIS1']!='56' or tab['TTYPE4']!='KSPSAP_FLUX' or abs(float(tab['TIMEDEL'])*86400-1800)>.1):
        raise ValueError(f'Unexpected FITS structure {sector} {tic}')
    n = int(tab['NAXIS2'])
    rows = struct.iter_unpack('>d4xff4xi28x',data[off:off+56*n])
    if len(data)<off+56*n:
        raise ValueError('Truncated FITS')
    hard = flagged = clean = 0
    for t, f, k, q in rows:
        if math.isfinite(t) and math.isfinite(f) and not q & HARD:
            hard += 1
            clean += int(q==0 and math.isfinite(k))
            flagged += int(bool(q & (1<<29)))
    if hard<400 or clean<400:return None
    tmag = float(h['TESSMAG'])
    if not math.isfinite(tmag):return None
    url = link(sector,tic)
    return dict(tic=tic,sector=sector,split='million',tmag=tmag,draw=draw,flagged=flagged,
                flagged_pct=round(100*flagged/hard,6) if hard else 0.,hard=hard,n=n,
                camera=int(h['CAMERA']),ccd=int(h['CCD']),
                ra=float(h['RA_OBJ']),dec=float(h['DEC_OBJ']),
                filename=url.split('/')[-1],url=url,sha256=hashlib.sha256(data).hexdigest())


def read(path):
    with path.open(newline='',encoding='utf-8') as src:
        return list(csv.DictReader(src))


def write(path, rows):
    tmp = path.with_suffix('.tmp')
    with tmp.open('w',newline='',encoding='utf-8') as dst:
        writer=csv.DictWriter(dst,FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


from collections import deque,Counter
import io, os
BATCH=1000
TARGET={j:900000//13+int(j<=900000%13) for j in SECTORS}

def page(sector,i):
    dest=ING/'pages'/f'{i:04d}-{sector:02d}.txt'
    if not dest.exists():
        rng=random.Random(SEED+i*43+sector)
        start=((i*67)%150)*3000000+rng.randint(1,3000000) if i<150 else rng.randint(1,450000000)
        prefix=f'mast/hlsp/qlp/s{sector:04}/'
        tid=f'{start:016}'
        path='/'.join(tid[j:j+4] for j in range(0,16,4))
        query=urllib.parse.urlencode({'list-type':2,'prefix':prefix,'start-after':prefix+path+'/', 'max-keys':1000})
        body=get(PREFIX+'?'+query)
        ids=[int(k) for k in re.findall(rb'<Key>[^<]+-(\d{16})_tess_v01_llc\.fits</Key>',body)]
        rng.shuffle(ids)
        tmp=dest.with_suffix(f'.{os.getpid()}.tmp')
        tmp.write_text(' '.join(map(str,ids)))
        tmp.replace(dest)
    return list(map(int,dest.read_text().split()))

