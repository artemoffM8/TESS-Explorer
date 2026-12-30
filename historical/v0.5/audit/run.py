"""Independent, streaming audit of an on-disk TESS sample. No production imports. No network.
See README.md. Python 3.11+, NumPy and SciPy.
"""
from pathlib import Path
from collections import Counter,defaultdict,deque
from itertools import zip_longest
from contextlib import nullcontext
import argparse, csv, hashlib, json, math, os, re, time
import numpy as np
from scipy.spatial import cKDTree
OUT=Path(__file__).resolve().parent
D=OUT.parent
B=D/'base';ING=D/'ingest'
FROZEN=100000;N=1000000;STEP=1000
TARGET={k:900000//13+int(k<=900000%13) for k in range(1,14)}
EXCLUDE={2211313,2211322,2211371,100138730,114856917,100014350,200226468,200642707,200656209,300008948}
MASK=1073766143
SEC=180/math.pi*3600
CUT=6.056901320402092
def check(ok,*detail):
    if not ok:raise ValueError(detail)
def rows(path):
    with path.open(newline='') as h:yield from csv.DictReader(h)
def write(path,items):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='') as h:
        if items:
            w=csv.DictWriter(h,fieldnames=list(items[0]))
            w.writeheader();w.writerows(items)
    tmp.replace(path)
def dump(path,item):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(item,indent=2,ensure_ascii=False,allow_nan=False,default=lambda v:v.item())+'\n')
    tmp.replace(path)
def digest(b):return hashlib.sha256(b).hexdigest()
def chunks(folder):
    z=sorted(int(p.stem) for p in folder.glob('*.csv') if p.stem.isdigit())
    check(z==list(range(FROZEN,FROZEN+len(z)*STEP,STEP)) and len(z)<=900,'batch index gap',folder)
    return z
def fvalue(x):return float(x) if x else np.nan
def url_of(s,tic):
    name=f'hlsp_qlp_tess_ffi_s{s:04d}-{tic:016d}_tess_v01_llc.fits'
    tid=f'{tic:016d}'
    return f'https://stpubdata.s3.amazonaws.com/mast/hlsp/qlp/s{s:04d}/'+'/'.join(tid[i:i+4] for i in range(0,16,4))+'/'+name
def header(b,at):
    # Independent byte reader for the two fixed QLP HDUs. Only scalar cards are needed.
    cards={}
    for i in range(at,len(b),80):
        key=b[i:i+8].rstrip()
        if key==b'END':return cards,((i+80+2879)//2880)*2880
        if b[i+8:i+10]==b'= ':cards[key]=b[i+10:i+80].split(b'/',1)[0].strip().strip(b"'").strip()
    raise ValueError('incomplete FITS header')
dtypes={k:np.dtype(dict(names=['time','sap','corr','q'],formats=['>f8','>f4','>f4','>i4'],offsets=[0,12,16,24],itemsize=k)) for k in (56,60)}
def fits_check(b,r,tic,s):
    check(len(b)>0 and len(b)%2880==0 and digest(b)==r['sha256'],'FITS SHA or length',tic)
    h,at=header(b,0);d,at=header(b,at)
    width=56 if s<=13 else 60
    n=int(d[b'NAXIS2']);cad=1800 if width==56 else 200
    check(h[b'SIMPLE']==b'T' and h[b'NAXIS']==b'0' and d[b'XTENSION']==b'BINTABLE' and int(d[b'NAXIS1'])==width and n==int(r['n']) and abs(86400*float(d[b'TIMEDEL'])-cad)<.1 and len(b)>=at+n*width,'FITS structure',tic)
    check([d[b'TTYPE%d'%j] for j in (1,3,6)]==[b'TIME',b'SAP_FLUX',b'QUALITY'] and b''.join(d[b'TFORM%d'%j] for j in range(1,7))==b'DJEEEJ','FITS schema',tic)
    check(width!=56 or d[b'TTYPE4']==b'KSPSAP_FLUX','FITS corrected column',tic)
    for k,j in [('tic','TICID'),('sector','SECTOR'),('camera','CAMERA'),('ccd','CCD')]:
        check(int(h[j.encode()])==int(r[k]),'FITS identity',tic,k)
    for k,j in [('tmag','TESSMAG'),('ra','RA_OBJ'),('dec','DEC_OBJ')]:
        check(abs(float(h[j.encode()])-float(r[k]))<1e-8,'FITS metadata',tic,k)
    table=np.frombuffer(b,dtype=dtypes[width],count=n,offset=at)
    q=table['q'].astype(np.int32)
    good=np.isfinite(table['time'])&np.isfinite(table['sap'])&((q&MASK)==0)
    check(np.count_nonzero(good)==int(r['hard']) and np.count_nonzero(good&((q&(1<<29))!=0))==int(r['flagged']),'FITS cadence counts',tic)
    if width==56:check(np.count_nonzero(good&np.isfinite(table['corr'])&(q==0))>=400,'FITS clean',tic)
class Replay:
    """Round-robin, consume one page item at a time, append the sector of a skip to the tail."""
    def __init__(self,base_ids):
        self.seen=set(map(int,base_ids))|EXCLUDE|set(map(int,(B/'exclude.txt').read_text().split()))
        self.initial=len(self.seen)
        self.pages=[0]*14;self.pos=[0]*14;self.buf=[[] for _ in range(14)]
        self.skip={}
        for p in (ING/'skips').glob('*.txt'):
            s,t=map(int,p.stem.split('-'))
            draw,sha=p.read_text().split()
            check(t not in self.skip and t not in self.seen and re.fullmatch('[a-f0-9]{64}',sha),'skip malformed',p)
            self.skip[t]=(s,draw,sha)
        self.skipped=Counter();self.consumed=Counter();self.retained=Counter();self.duplicates=Counter()
        self.pending=deque();self.ptr=0;self.marks=hashlib.sha256();self.files=[]
    def next(self):
        while True:
            if self.ptr<900000:
                s=1+self.ptr%13;self.ptr+=1
            else:
                check(self.pending,'replay overflow')
                s=self.pending.popleft()
            while True:
                if self.pos[s]==len(self.buf[s]):
                    path=ING/'pages'/f'{self.pages[s]:04d}-{s:02d}.txt';raw=path.read_bytes()
                    self.files.append(dict(page=path.name,sha256=digest(raw)))
                    self.buf[s]=list(map(int,raw.split()))
                    check(len(self.buf[s])<=1000,'long page',path)
                    self.pos[s]=0;self.pages[s]+=1;continue
                k=self.pos[s];t=self.buf[s][k];self.pos[s]+=1
                self.consumed[s]+=1
                if t in self.seen:self.duplicates[s]+=1;continue
                self.seen.add(t);break
            draw=f'{s:02d}-{self.pages[s]-1:04d}-{k:03d}'
            if t in self.skip:
                ss,key,sha=self.skip.pop(t)
                check((s,draw)==(ss,key),'skip position',t,s,draw,ss,key)
                self.skipped[s]+=1;self.pending.append(s)
                self.marks.update(f'-{draw}/{t}/{sha}\n'.encode())
                continue
            self.retained[s]+=1;self.marks.update(f'+{draw}/{t}\n'.encode())
            return t,s,draw
    def report(self,at,out):
        left=900000-self.ptr+len(self.pending)
        check(N-at==left,'remaining',at,left)
        if at==N:check(not self.skip and self.retained==TARGET,'final sector totals or unreplayed skips',self.skip.keys(),self.retained)
        table=[]
        for s in TARGET:
            rem=TARGET[s]-self.retained[s]
            check(rem>=0 and self.consumed[s]==self.retained[s]+self.skipped[s]+self.duplicates[s],'queue accounting',s)
            table.append(dict(sector=s,quota=TARGET[s],accepted=self.retained[s],remaining=rem,skipped=self.skipped[s],seen_before=self.duplicates[s],page_items=self.consumed[s],pages=self.pages[s],unread_in_page=len(self.buf[s])-self.pos[s]))
        write(out/'queue.csv',table);write(out/'pages.csv',self.files)
        return dict(initial_distinct_ids_blocked=self.initial,replay_accepted=sum(self.retained.values()),replay_skips=sum(self.skipped.values()),skip_files_not_yet_reached=len(self.skip),read_pages=len(self.files),already_used_ids_bypassed=sum(self.duplicates.values()),remaining=left,sequence_sha256=self.marks.hexdigest())
def load(args,out):
    batches=chunks(ING/'batches');scans=chunks(D/'chunks')
    check(len(scans)<=len(batches),'chunks ahead of ingestion')
    count=min(len(batches),len(scans),(args.limit-FROZEN)//STEP)
    total=FROZEN+STEP*count
    if args.full:check(total==N,'full sample not yet committed',total)
    fields='id sector ra dec mag box ls epoch wave_min dur score depth ls_power ls_amp strong stable aux passed'.split()
    types=['i8','i2','f8','f8','f4','f8','f8','f8','f8','f4','f4','f4','f4','f4','?','?','?','?']
    a=np.empty(total,dtype=list(zip(fields,types)))
    hashes=np.empty(total,dtype='V32');sequence=hashlib.sha256();splits=Counter();raw_count=Counter();nbytes=Counter()
    split0={'scale':90000,'expansion':9000,'validation':900,'test':70,'train':30}
    for start in [-1]+scans[:count]:
        base=start==-1
        if base:
            src=B/'sample.csv';dst=B/'stars.csv';fold=B/'folds.txt';n=FROZEN;first=0
            raw_path=(B/'tess100k/raw' if (B/'tess100k/raw').is_dir() else D.parent/'tess100k'/'raw')
        else:
            src=ING/'batches'/f'{start}.csv';dst=D/'chunks'/f'{start}.csv';fold=D/'folds'/f'{start}.txt';n=STEP;first=start
            raw_path=D/'raw'/f'{start}.bin'
        check(fold.stat().st_size==272*n,'fold size',fold)
        pos=0;nr=0
        with (raw_path.open('rb') if args.raw and not base else nullcontext()) as stream:
            for j,(r,q) in enumerate(zip_longest(rows(src),rows(dst))):
                check(r is not None and q is not None and j<n,'row count',start,j)
                nr+=1;i=first+j
                t=int(r['tic']);s=int(r['sector']);sha=r['sha256'];splits[r['split']]+=1
                check(t>0 and t not in EXCLUDE and s>0 and q['tic']==r['tic'] and q['sector']==r['sector'],'TIC/order/sector',i,t)
                url=url_of(s,t)
                check(url==r['url'] and r['filename']==url.rsplit('/',1)[1] and re.fullmatch('[0-9a-f]{64}',sha),'archive link or hash',i,t)
                hashes[i]=bytes.fromhex(sha);sequence.update(f"{i}/{t}/{s}/{sha}\n".encode())
                if base:
                    for k in ('n','camera','ccd','ra','dec','tmag'):check(abs(float(q[k])-float(r[k]))<1e-7,'baseline metadata',k,t)
                    check(q['url']==url,'base URL',t)
                else:
                    check(r['split']=='million' and s in TARGET,'split',i,t)
                    compare=replay.next()
                    check((t,s,r['draw'])==compare,'draw replay',i,(t,s,r['draw']),compare)
                    size=int(r['length']);check(int(r['offset'])==pos and size>0 and size%2880==0,'byte offset',t)
                    pos+=size
                g=int(r['hard']);h=int(r['flagged']);nrow=int(r['n'])
                check(nrow>=g>=(400 if s<=13 else 4000) and 0<=h<=g and abs(float(r['flagged_pct'])-100*h/g)<=5.01e-7,'row quality',i,t)
                check(1<=int(r['camera'])<=4 and 1<=int(r['ccd'])<=4 and 0<=float(r['ra'])<360 and -90<=float(r['dec'])<=90 and math.isfinite(float(r['tmag'])),'coordinates',t)
                strong=int(q['strong']);stable=int(q['ls_stable']);passed=int(q['passed']);aux=int(q.get('ls_aux_pass',0))
                check(strong in (0,1) and stable in (0,1) and passed in (0,1) and aux<=stable and float(q['period'])>0,'analysis tags',t)
                if not base:
                    check(bool(strong)==bool(passed and float(q['snr'])>=9 and int(q['n_repeated'])>=3),'strong',t)
                    if abs(float(q['score'])-CUT)>1e-8:check(bool(passed)==(float(q['score'])>=CUT and int(q['dips'])>=2),'pilot cut',t)
                if stable:check(float(q['ls_period'])>0,'wave period',t)
                a[i]=(t,s,float(r['ra']),float(r['dec']),float(r['tmag']),float(q['period']),fvalue(q['ls_period']),float(q['epoch_btjd']),np.nan if base else float(q['ls_mid_btjd'])+float(q['ls_period'])*(.5+float(q['ls_phase_max'])),float(q['duration_h']),float(q['score']),float(q['depth_ppm']),fvalue(q['ls_r2']),fvalue(q['ls_amp_ppt']),strong,stable,aux,passed)
                if args.raw and i%args.stride==0:
                    if base:data=(raw_path/r['filename']).read_bytes()
                    else:
                        if stream.tell()!=pos-size:stream.seek(pos-size)
                        data=stream.read(size)
                    fits_check(data,r,t,s)
                    label='base' if base else 'new'
                    raw_count[label]+=1;nbytes[label]+=len(data)
        check(nr==n,'short batch',start,nr)
        if base:
            check(splits==split0,'base splits',splits)
            replay=Replay(a['id'][:FROZEN])
        elif args.raw or raw_path.exists():check(raw_path.stat().st_size==pos,'bundle size',start,pos)
        if (first+n)%25000==0:print('checked',first+n,'of',total,flush=True)
    rep=replay.report(total,out)
    ids=np.unique(a['id']).size;nsha=np.unique(hashes).size
    check(ids==nsha==total,'duplicate TIC or SHA',ids,nsha,total)
    stats=dict(status='complete' if total==N else 'partial',total=total,base=FROZEN,new=total-FROZEN,unique_tic=ids,unique_sha256=nsha,splits=dict(splits),ingest_committed=FROZEN+STEP*len(batches),scan_committed=FROZEN+STEP*len(scans),raw_check=args.raw,raw_stride=args.stride if args.raw else None,raw_checked=dict(raw_count),raw_bytes=dict(nbytes),all_fits_rehashed=sum(raw_count.values())==total,manifest_order_sha256=sequence.hexdigest(),**rep)
    return a,stats
def sphere(a):
    x=np.deg2rad(a['ra']);y=np.deg2rad(a['dec']);z=np.cos(y)
    return np.column_stack((np.cos(x)*z,np.sin(x)*z,np.sin(y)))
def radius(sec):return 2*np.sin(sec/(2*SEC))
def arc(d):return 2*np.arcsin(np.minimum(d/2,1))*SEC
def nearest(tree,sp,same):
    dist=np.empty(len(sp))
    for j in range(0,len(dist),25000):
        x=tree.query(sp[j:j+25000],k=[2 if same else 1])[0]
        dist[j:j+len(x)]=arc(x.ravel())
    return dist
def neighbors(a,sp,out):
    groups={'base':slice(0,FROZEN),'new':slice(FROZEN,len(a)),'all':slice(None)}
    tables=[]
    for field in ('all','base','new'):
        mask=groups[field];v=sp[mask]
        if len(v)==0:continue
        tree=cKDTree(v)
        ds=nearest(tree,v,True)
        if field=='all':da=ds
        for g in groups:
            if g=='all' and field!='all':continue
            local=groups[g]
            if field=='all':dd=da[local]
            elif g==field:dd=ds
            else:dd=nearest(tree,sp[local],False)
            for label,select in [('all',None),('box_strong',a['strong'][local]),('wave_stable',a['stable'][local])]:
                d=dd if select is None else dd[select]
                if not len(d):continue
                record=dict(target_sample=g,neighbors_from=field,signal=label,n=len(d),median_arcsec=round(float(np.median(d)),4))
                for r in (1,5,21,60,120):
                    n=int(np.sum(d<=r));record[f'n{r}']=n;record[f'pct{r}']=round(100*n/len(d),5)
                tables.append(record)
        del tree
    write(out/'crowding.csv',tables)
    return [r for r in tables if r['signal']=='all']
def separation(ra1,dec1,ra2,dec2):
    a,b,c,d=map(math.radians,[ra1,dec1,ra2,dec2])
    return SEC*2*math.asin(math.sqrt(math.sin(.5*(d-b))**2+math.cos(b)*math.cos(d)*math.sin(.5*(c-a))**2))
def maps(out,reuse=False):
    result=defaultdict(list);counts=Counter()
    dest=out/'map_records.csv'
    if not reuse:
        records=[]
        for folder,label in [(B/'maps','base'),(D/'pixels/registered/maps','new')]:
            for path in sorted(folder.glob('*.json')):
                raw=path.read_bytes()
                try:q=json.loads(raw)['result']
                except (ValueError,KeyError):
                    counts['unreadable']+=1;continue
                records.append(dict(population=label,path=str(path.relative_to(D)),sha256=digest(raw),
                     **{k:q.get(k,'') for k in ('tic','sector','mode','period','status','signal_ra','signal_dec','offset_px','amp_to_scatter','cut_sha256')}))
        write(dest,records)
    for q in rows(dest):
        counts[q['population']]+=1
        if q['mode'] not in ('wave','box'):continue
        if not (q['signal_ra'] and q['signal_dec'] and q['amp_to_scatter'] and q['period']):counts['no_position']+=1;continue
        k='box' if q['mode']=='box' else 'ls'
        result[int(q['tic']),k].append(q)
    return result,counts
def bestloc(reg,r,mode,p):
    choices=[x for x in reg.get((int(r['id']),mode),[]) if abs(float(x['period'])/p-1)<=.01]
    if not choices:return None
    return max(choices,key=lambda h:(h['status'] in ('near','offset'),int(h['sector'])==int(r['sector']),float(h['amp_to_scatter'])))
def loc_columns(q,r,other,side):
    def dist(s):return round(separation(float(q['signal_ra']),float(q['signal_dec']),s['ra'],s['dec']),3)
    return {f'{side}_{k}':v for k,v in dict(map_sector=q['sector'] if q else '',status=q['status'] if q else '',map_ra=q['signal_ra'] if q else '',map_dec=q['signal_dec'] if q else '',to_own_as=dist(r) if q else '',to_other_as=dist(other) if q else '',offset_px=q['offset_px'] if q else '').items()}
def evidence(reg,r,s,ka,kb,d):
    a=bestloc(reg,r,ka,r[ka]);b=bestloc(reg,s,kb,s[kb])
    aa=loc_columns(a,r,s,'a');bb=loc_columns(b,s,r,'b')
    dist=round(separation(float(a['signal_ra']),float(a['signal_dec']),float(b['signal_ra']),float(b['signal_dec'])),3) if a and b else ''
    goodA=a and a['status'] in ('near','offset');goodB=b and b['status'] in ('near','offset')
    if goodA and goodB and d>=15 and dist<10.5 and dist<.6*d:status='centroids_agree'
    elif goodA and a['status']=='offset' and aa['a_to_other_as']<10.5 and aa['a_to_own_as']>aa['a_to_other_as']+7:status='A_points_to_B'
    elif goodB and b['status']=='offset' and bb['b_to_other_as']<10.5 and bb['b_to_own_as']>bb['b_to_other_as']+7:status='B_points_to_A'
    elif goodA and goodB and a['status']==b['status']=='near' and dist>15:status='separate_centroids'
    elif a or b:status='unresolved'
    else:status='no_map'
    return dict(localization=status,centroid_gap_as=dist,**aa,**bb)
def compare(a,sp,out,raw=False,reuse=False):
    reg,map_counts=maps(out,reuse)
    candidates=np.flatnonzero(a['passed']|a['stable'])
    v=sp[candidates];tree=cKDTree(v)
    ii=tree.query_pairs(radius(120),output_type='ndarray')
    pairs=[];den=Counter();matched=Counter();seen=set();contenders=set()
    for idx,jdx in ii:
        i,j=sorted((int(candidates[idx]),int(candidates[jdx])))
        r,s=a[i],a[j];d=float(arc(np.linalg.norm(sp[i]-sp[j])))
        sep=round(d,4);which=('base' if i<FROZEN else 'new')+'_'+('base' if j<FROZEN else 'new')
        for ka,kb in [('box','box'),('ls','ls'),('box','ls'),('ls','box')]:
            if not (r['passed' if ka=='box' else 'stable'] and s['passed' if kb=='box' else 'stable']):continue
            f1=bool(r['strong' if ka=='box' else 'stable']);f2=bool(s['strong' if kb=='box' else 'stable'])
            if not f1 and not f2:continue
            channel='box' if ka==kb=='box' else 'wave' if ka==kb=='ls' else 'cross'
            if not f1 or not f2:channel+='_one_weak'
            den[channel]+=1;contenders.add((i,j))
            p,q=float(r[ka]),float(s[kb])
            ratio=q/p;fac=min((.5,1.,2.),key=lambda h:abs(math.log(ratio/h)))
            diff=max(ratio/fac,fac/ratio)-1
            if not diff<=.01:continue
            match='same' if fac==1 else 'half' if fac==.5 else 'double'
            matched[channel]+=1;seen.add((i,j))
            e0=r['epoch' if ka=='box' else 'wave_min'];e1=s['epoch' if kb=='box' else 'wave_min']
            frac='';ph='';near_phase=0
            if s['sector']==r['sector'] and np.isfinite(e0+e1):
                # Compare nearest minima at the midpoint. For 2:1, use the shorter period as the grid.
                if p<=q:short,long,ep,other=p,q,e0,e1
                else:short,long,ep,other=q,p,e1,e0
                dt=other+round((.5*(ep+other)-other)/long)*long-ep
                distance=abs(dt-round(dt/short)*short)
                frac=round(distance/short,5);ph=round(24*distance,4);near_phase=int(frac<=.05)
            ev=evidence(reg,r,s,ka,kb,sep)
            pairs.append(dict(tic_a=int(r['id']),tic_b=int(s['id']),populations=which,sector_a=int(r['sector']),sector_b=int(s['sector']),separation_as=sep,channel=channel,mode_a=ka,mode_b=kb,both_strong=int(f1 and f2),period_a=p,period_b=q,ratio_b_over_a=ratio,alias=match,fractional_error=round(diff,8),epoch_distance_h=ph,phase_distance=frac,in_phase=near_phase,tmag_a=round(float(r['mag']),4),tmag_b=round(float(s['mag']),4),amplitude_or_depth_a_ppt=round(float(r['depth']/1000 if ka=='box' else r['ls_amp']),6),amplitude_or_depth_b_ppt=round(float(s['depth']/1000 if kb=='box' else s['ls_amp']),6),ra_a=r['ra'],dec_a=r['dec'],ra_b=s['ra'],dec_b=s['dec'],**ev))
    support={'centroids_agree','A_points_to_B','B_points_to_A'}
    pairs.sort(key=lambda r:(r['localization'] not in support,-r['both_strong'],-r['in_phase'],r['fractional_error'],r['separation_as'],r['tic_a'],r['tic_b']))
    write(out/'pairs.csv',pairs)
    localized=[q for q in pairs if q['localization'] in support]
    write(out/'localized.csv',localized)
    if not raw:write(out/'rechecked_pairs.csv',[])
    reread=probes(a,localized,out) if raw else {}
    suspects=components(pairs,support,out)
    counts=control(a,ii,candidates,out)
    def count(what):
        block=[r for r in pairs if what(r)]
        return dict(signal_combinations=len(block),distinct_TIC_pairs=len({(r['tic_a'],r['tic_b']) for r in block}),distinct_TICs=len({r[key] for r in block for key in ('tic_a','tic_b')}))
    both=count(lambda r:r['both_strong'])
    check(counts['observed_1pct']==both['distinct_TIC_pairs'],'independent count mismatch')
    return dict(spot_checks=reread,inspection_graph=suspects,permutation=counts,maps_on_disk=dict(map_counts),eligible_TIC_pairs=len(contenders),selected_TIC_pairs=len(seen),combos_tested=dict(den),combos_within_one_percent=dict(matched),both_strong=count(lambda r:r['both_strong']),phase_within_5pct_and_both_strong=count(lambda r:r['both_strong'] and r['in_phase']),either_alias_and_both_strong=count(lambda r:r['both_strong'] and r['alias']!='same'),cross_base_new=count(lambda r:r['populations']=='base_new'),localized_possible_shared=count(lambda r:r['localization'] in support),map_status=dict(Counter(r['localization'] for r in pairs)))
def baseline():
    locked={'sample.csv':'2a9c36546fd711baa9a3752e5804253aaf1f394a808b0d43afd0e404bbd8eaab',
            'stars.csv':'a97063ee537489a11037ed136b25a54ddb235c8398276689e6db5f720a54cfee',
            'exclude.txt':'92ebbfa221733e1ac2f8b2aeda1e7c1be057b01c3a40fcae7d1349db67269bfa'}
    for name,value in locked.items():
        with (B/name).open('rb') as f:check(hashlib.file_digest(f,'sha256').hexdigest()==value,'baseline digest changed',name)
    check(len(set((B/'exclude.txt').read_text().split()))==612,'baseline skip file')
    return locked
def coordinate_twins(a,sp,out):
    ij=cKDTree(sp).query_pairs(radius(1.),output_type='ndarray')
    matches=[]
    for i,j in ij:
        r,s=a[i],a[j]
        matches.append(dict(tic_a=r['id'],tic_b=s['id'],sector_a=r['sector'],sector_b=s['sector'],ra_a=r['ra'],dec_a=r['dec'],ra_b=s['ra'],dec_b=s['dec'],separation_as=round(float(arc(np.linalg.norm(sp[i]-sp[j]))),6),box_a=r['strong'],box_b=s['strong'],wave_a=r['stable'],wave_b=s['stable']))
    matches.sort(key=lambda r:r['separation_as'])
    write(out/'within_1arcsec.csv',matches)
    return dict(pairs_le1as=len(matches),exact_coordinate_pairs=sum(x['separation_as']==0 for x in matches))
def control(a,ii,candidates,out):
    # Preserve sky positions, sector, sample membership, field crowding, eligible flags
    # and within-source cross-channel relations for each permutation. Shuffle paired
    # Box and LS periods together within sector + base/new + 2-bit signal type.
    strong,stable=a['strong'],a['stable']
    ids=np.flatnonzero(strong|stable)
    tags=a['sector'][ids]*8+4*(ids>=FROZEN)+2*strong[ids]+stable[ids]
    order=np.argsort(tags,kind='stable')
    pools=np.split(order,np.flatnonzero(np.diff(tags[order]))+1)
    i,j=candidates[ii[:,0]],candidates[ii[:,1]]
    both=(strong[i]|stable[i])&(strong[j]|stable[j])
    i=i[both];j=j[both]
    db=arc(np.linalg.norm(sphere(a[i])-sphere(a[j]),axis=1))
    take=[np.flatnonzero((db>lo)&(db<=hi)) for lo,hi in ((-1,21),(21,60),(60,120))]
    obs=[]
    rng=np.random.default_rng(370219)
    pos=np.empty(len(a),dtype=np.int32);pos[ids]=np.arange(len(ids))
    u,v=pos[i],pos[j]
    box=a['box'][ids];wave=a['ls'][ids];bx=strong[ids];wv=stable[ids]
    channels=[(box,box,bx[u]&bx[v]),(wave,wave,wv[u]&wv[v]),(box,wave,bx[u]&wv[v]),(wave,box,wv[u]&bx[v])]
    for k in range(65):
        perm=np.arange(len(ids))
        if k:
            for z in pools:
                if len(z)>1:perm[z]=rng.permutation(z)
        best=np.full(len(u),np.inf)
        for q,p,g in channels:
            ratio=q[perm[u[g]]]/p[perm[v[g]]]
            err=np.minimum.reduce([np.maximum(ratio/h,h/ratio)-1 for h in (.5,1.,2.)])
            best[g]=np.minimum(best[g],err)
        obs.append([[int(np.count_nonzero(best[at]<=tol)) for tol in (.001,.01)] for at in take])
    obs=np.array(obs);table=[]
    for m,label in enumerate(('0_21','21_60','60_120')):
        for k,tol in enumerate((.001,.01)):
            v=obs[1:,m,k]
            table.append(dict(annulus_arcsec=label,max_fractional_error=tol,eligible_pairs=len(take[m]),observed=int(obs[0,m,k]),permutations=64,seed=370219,random_mean=round(v.mean(),3),random_q025=float(np.quantile(v,.025)),random_q975=float(np.quantile(v,.975)),random_max=int(v.max())))
    write(out/'control.csv',table)
    return dict(n_pairs=len(i),observed_1pct=int(obs[0,:,1].sum()),random_mean_1pct=float(obs[1:,:,1].sum(axis=1).mean()),random_max_1pct=int(obs[1:,:,1].sum(axis=1).max()))
def components(pairs,support,out):
    # Connected components are inspection queues. Chaining does not prove a single physical origin.
    dad={};new=set();seen=set()
    def root(k):
        if k not in dad:dad[k]=k
        while k!=dad[k]:dad[k]=dad[dad[k]];k=dad[k]
        return k
    for q in pairs:
        if not q['both_strong']:continue
        if not (q['localization'] in support or (q['in_phase'] and q['fractional_error']<=.001)):continue
        i,j=q['tic_a'],q['tic_b'];dad[root(j)]=root(i)
        if q['populations'].startswith('new'):new.add(i)
        if q['populations'].endswith('new'):new.add(j)
        seen.add((i,j))
    sets=defaultdict(list)
    for k in dad:sets[root(k)].append(k)
    total=Counter(root(i) for i,j in seen)
    blocks=[]
    for label,group in sets.items():
        blocks.append(dict(n_tics=len(group),n_base=len(set(group)-new),n_new=len(set(group)&new),n_links=total[label],tics=' '.join(map(str,sorted(group)))))
    blocks.sort(key=lambda r:(-r['n_tics'],r['tics']))
    write(out/'inspect_groups.csv',blocks)
    return dict(suspected_components=len(blocks),tics=len(dad),links=len(seen),max_size=max(map(len,sets.values()),default=0))

def probes(a,matches,out):
    """Independently re-read a small selected set of same-sector primary QLP pairs.
    Values are descriptive. A shared signal is not an independent confirmation."""
    wanted=set();pairs=[];by=Counter();seen=set()
    for r in matches:
        i,j=r['tic_a'],r['tic_b']
        if (i,j) in seen or r['sector_a']!=r['sector_b'] or r['sector_a']>13 or not r['both_strong']:continue
        if not r['in_phase'] or r['fractional_error']>.002:continue
        band='1:1' if r['alias']=='same' else '1:2_or_2:1'
        key=band+'_'+('cross' if r['populations']=='base_new' else 'within')
        if by[key]>=10:continue
        by[key]+=1;seen.add((i,j));pairs.append(r);wanted.update((i,j))
    ids=np.flatnonzero(np.isin(a['id'],list(wanted)))
    groups=defaultdict(set)
    for k in ids:groups[(k//STEP*STEP) if k>=FROZEN else -1].add(int(a[k]['id']))
    stars={}
    for start,keep in groups.items():
        src=B/'sample.csv' if start<0 else ING/'batches'/f'{start}.csv'
        for r in rows(src):
            tic=int(r['tic'])
            if tic not in keep:continue
            if start<0:b=((B/'tess100k/raw' if (B/'tess100k/raw').is_dir() else D.parent/'tess100k'/'raw')/r['filename']).read_bytes()
            else:
                with (D/'raw'/f'{start}.bin').open('rb') as f:
                    f.seek(int(r['offset']));b=f.read(int(r['length']))
            fits_check(b,r,tic,int(r['sector']))
            _,at=header(b,0);h,at=header(b,at)
            check(h[b'TTYPE2']==b'CADENCENO','cadence ID schema',tic)
            table=np.frombuffer(b,dtype=dtypes[56],count=int(r['n']),offset=at)
            cad=np.ndarray(len(table),dtype='>i4',buffer=b,offset=at+8,strides=(56,))
            good=np.isfinite(table['time']+table['sap']+table['corr'])&(table['q']==0)
            stars[tic]=tuple(x[good].astype(float) for x in (cad,table['sap'],table['corr']))
    probe=[]
    def corr(x,y):
        if len(x)<100 or min(np.std(x),np.std(y))==0:return ''
        return round(float(np.corrcoef(x,y)[0,1]),5)
    for r in pairs:
        i,j=r['tic_a'],r['tic_b'];x=stars[i];y=stars[j]
        cad,u,v=np.intersect1d(x[0],y[0],return_indices=True)
        record={k:r[k] for k in ('tic_a','tic_b','sector_a','separation_as','period_a','period_b','alias','localization','centroid_gap_as','a_to_own_as','b_to_own_as')}
        record['matched_cadences']=len(cad)
        for k,name in [(1,'sap'),(2,'kspsap')]:
            first=x[k][u];second=y[k][v];gap=np.diff(cad)==1
            record[name+'_r']=corr(first,second)
            record[name+'_diff_r']=corr(np.diff(first)[gap],np.diff(second)[gap])
        probe.append(record)
    write(out/'rechecked_pairs.csv',probe)
    return dict(selected_pairs=len(probe),distinct_fits=len(stars),overlap_with_stride_not_subtracted=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='require exactly 1,000,000 rows and all sector quotas')
    parser.add_argument('--reuse-maps',action='store_true',help='use the previous local snapshot in the same output directory')
    parser.add_argument('--raw',action='store_true',help='recompute primary SHA, FITS headers and cadence counts')
    parser.add_argument('--limit',type=int,default=N,help='max rows including base, rounded down by 1000')
    parser.add_argument('--stride',type=int,default=1,help='check only every Nth FITS, starting with index 0')
    args=parser.parse_args()
    check(FROZEN<=args.limit<=N and args.stride>=1 and (args.raw or args.stride==1),'bad --limit or --stride')
    check(not args.full or (args.limit==N and args.stride==1),'no subsetting with --full')
    out=OUT/('full' if args.full else 'partial')
    out.mkdir(exist_ok=True)
    t0=time.monotonic()
    dump(out/'summary.json',dict(status='running',args=vars(args)))
    try:
        hashes=baseline()
        a,summary=load(args,out)
        summary["frozen_sha256"]=hashes
        sp=sphere(a)
        summary['neighbors']=neighbors(a,sp,out)
        summary['coordinate_checks']=coordinate_twins(a,sp,out)
        summary['signals']=compare(a,sp,out,args.raw,args.reuse_maps)
        summary['map_records_sha256']=digest((out/'map_records.csv').read_bytes())
        summary['runtime_s']=round(time.monotonic()-t0,3)
        summary['utc_end']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
        dump(out/'summary.json',summary)
        print(out/'summary.json',summary['status'],len(a),'TICs,',summary['signals']['selected_TIC_pairs'],'period-matched pairs',flush=True)
    except Exception as e:
        dump(out/'summary.json',dict(status='failed',error=repr(e),args=vars(args)))
        raise
if __name__=='__main__':main()
