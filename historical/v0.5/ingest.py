"""Streaming MAST mirror to resumable 1000-object FITS bundles."""
from sample import *
import sys,json
P=ING/'batches'
S=ING/'skips'
for f in (ING,P,S,RAW,ING/'pages'):f.mkdir(exist_ok=True,parents=True)
def candidate(item):
    j,t,draw=item
    for attempt in range(5):
        try:
            b=get(link(j,t))
            row=metadata(b,j,t,draw)
            return row,b
        except ValueError as err:
            if 'NoSuchKey' in str(err) and '404' in str(err):return None,b''
            print('INVALID',item,repr(err),flush=True)
            raise
        except (OSError,http.client.HTTPException) as err:
            print('NETWORK',item,str(err),flush=True)
            if attempt==4:raise
            time.sleep(12+4*attempt)
def stream(n):
    used=EXCLUDE|{int(r['tic']) for r in read(BASE/'base/sample.csv')}|set(map(int,(BASE/'base/exclude.txt').read_text().split()))
    left=TARGET.copy()
    start=100000
    while (P/f'{start}.csv').exists():
        assert (RAW/f'{start}.bin').exists()
        for row in read(P/f'{start}.csv'):
            t=int(row['tic']);assert t not in used
            left[int(row['sector'])]-=1;used.add(t)
        start+=BATCH
    done=start;begin=time.monotonic()
    rejects={int(f.stem.split('-')[-1]) for f in S.glob('*.txt')}
    used.update(rejects)
    queues={j:deque() for j in SECTORS}
    ranks={j:0 for j in SECTORS}
    seq=deque(j for a in range(max(left.values())) for j in SECTORS if a<left[j])
    def pick(j):
        while True:
            if not queues[j]:
                k=ranks[j];ranks[j]+=1
                queues[j].extend((j,t,f'{j:02d}-{k:04d}-{i:03d}') for i,t in enumerate(page(j,k)))
                if k>3000:raise ValueError('Pages exhausted')
                continue
            item=queues[j].popleft()
            if item[1] not in used:
                used.add(item[1]);return item
    pending=deque();rows=[];block=bytearray()
    print('start',start,n,'threads',len(rejects),'rejected before',flush=True)
    with ThreadPoolExecutor(n) as pool:
        try:
            while seq or pending:
                while seq and len(pending)<n*25:
                    item=pick(seq.popleft())
                    pending.append((item,pool.submit(candidate,item)))
                item,job=pending.popleft()
                r,b=job.result()
                if not r:
                    (S/f'{item[0]}-{item[1]}.txt').write_text(item[2]+' '+hashlib.sha256(b).hexdigest())
                    seq.append(item[0])
                    continue
                rows.append(dict(r,offset=len(block),length=len(b)))
                block.extend(b)
                if len(rows)==BATCH:
                    tmp=RAW/f'{done}.tmp';tmp.write_bytes(block);tmp.replace(RAW/f'{done}.bin')
                    dest=P/f'{done}.csv';temp=dest.with_suffix('.tmp')
                    with temp.open('w',newline='') as h:
                        w=csv.DictWriter(h,(*FIELDS,'offset','length'));w.writeheader();w.writerows(rows)
                    temp.replace(dest)
                    done+=BATCH;rows=[];block=bytearray()
                    dt=time.monotonic()-begin
                    print(done,round(dt,1),round((done-start)/dt,1),max(ranks.values()),flush=True)
        finally:
            for a,f in pending:f.cancel()
    assert done==1000000
    print('complete',done,flush=True)
if __name__=='__main__':stream(int(sys.argv[1]) if len(sys.argv)>1 else 64)
