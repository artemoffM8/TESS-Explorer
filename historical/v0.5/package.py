"""Package the frozen per-batch measurements, URLs, source code and quality tests."""
from assemble import *
import zipfile,shutil
def choose():
    for name in ['README.md','TESS-1000000.md','requirements.txt','pilot_thresholds.json','sample.py','ingest.py','scan.py','scale.py','profiles.py','periods.py','search.py','getpixels.py','registered.py','pixel_run.py','fallback.py','batchgaia.py','gaia.py','orquery.py','bulk.py','verify.py','replay.py','second.py','assemble.py','shortlist.py','atlas.html','viewer.js','validate/check.js','build.py','report.py','package.py']:
        yield D/name
    for folder in ['base','ingest/batches','ingest/skips','ingest/pages','chunks','folds','second','extra','pixels/registered','registry','recovery','audit','async','unclip','results']:
        for p in sorted((D/folder).rglob('*')):
            if not p.is_file():continue
            f=p.relative_to(D).as_posix()
            if set(p.relative_to(D).parts)&{'__pycache__','.DS_Store','raw','old1','partial','miss','baseline','positions','direct'}:continue
            if p.suffix in ('.tmp','.part','.bad','.log','.pyc','.partial','.run'):continue
            if p.name in ['log','flog','link','sky.xml','queue.partial.csv'] or p.name.startswith('failed'):continue
            if folder=='results' and p.name in ['index.bin','stars.csv','chunks.html','atlas.json']:continue
            if folder=='base' and p.name=='extract.py':continue
            if folder=='registry' and p.name in ('README.md','next.py','testmirror.py'):continue
            if folder=='async' and p.name=='input.txt':continue
            yield p
def run():
    manifest={};archive=D/'TESS-Explorer-1000000.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=2,allowZip64=True) as z:
        for i,p in enumerate(choose()):
            name=p.relative_to(D).as_posix();assert name not in manifest
            blob=p.read_bytes()
            z.writestr('tess1m/'+name,blob,compress_type=zipfile.ZIP_STORED if p.suffix in ['.npz','.zip','.gz'] else zipfile.ZIP_DEFLATED,compresslevel=2)
            manifest[name]=hashlib.sha256(blob).hexdigest()
            if i%1500==0:print(i,name,flush=True)
        z.writestr('tess1m/SHA256SUMS',''.join(h+'  '+n+'\n' for n,h in manifest.items()))
    with zipfile.ZipFile(archive) as z:
        for n,h in manifest.items():
            assert hashlib.sha256(z.read('tess1m/'+n)).hexdigest()==h,n
    print(len(manifest),archive.stat().st_size,flush=True)
if __name__=='__main__':run()
