from assemble import *
import shutil
def render(qa=False):
    a,b=(D/'atlas.html').read_text().split('<!--DATA-->')
    x=js(R/'summary.json')
    index=(R/'index.bin').read_bytes()
    assert len(index)==int(x['total'])*36
    a=a.replace('/*INFO*/',(R/'atlas.json').read_text().replace('<','\\u003c')).replace('/*INDEX*/',base64.b64encode(index).decode())
    review=[int(t['tic']) for t in read(R/'outer.csv') if t['review']=='1']
    assert len(review)==js(R/'outer.json')['review'] and 355307957 in review
    b=b.replace('/*JS*/',(D/'viewer.js').read_text().replace('/*REVIEW*/',json.dumps(review)))
    if qa:b=b.replace('</body>','<script>'+(D/'validate/check.js').read_text()+'</script></body>')
    dest=D/('validate/qa.html' if qa else 'TESS-Explorer-1000000.html')
    with dest.open('wb') as out,(R/'chunks.html').open('rb') as f:
        out.write(a.encode());shutil.copyfileobj(f,out);out.write(b.encode())
    print(dest.name,dest.stat().st_size)
if __name__=='__main__':render('--test' in sys.argv)
