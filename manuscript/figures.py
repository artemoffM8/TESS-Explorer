"""Rebuild all vector figures and the two 20-system tables from the release CSVs."""
from pathlib import Path
import math,csv,sys
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
D=Path(__file__).resolve().parent
A=Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'analysis'
C=A/'control/results'
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
ink='#162D42';blue='#145E91';rust='#A64622';slate='#526575';grid='#D4DDE4';grey='#879AA9'
W=490
def start(name,h):
    global can
    (D/'figures').mkdir(exist_ok=True)
    can=canvas.Canvas(str(D/'figures'/(name+'.pdf')),pagesize=(W,h),invariant=True)
    can.setTitle(name);can.setAuthor('artemoffM8');can.setLineCap(1)
def line(a,b,c,d,color=grid,w=.55):
    can.setStrokeColor(HexColor(color));can.setLineWidth(w);can.line(a,b,c,d)
def text(x,y,s,size=9,color=ink,align=0,bold=False):
    can.setFillColor(HexColor(color));can.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    [can.drawString,can.drawCentredString,can.drawRightString][align](x,y,str(s))
def dot(x,y,c=blue,r=2.3,hollow=False):
    can.setStrokeColor(HexColor(c));can.setFillColor(HexColor('#FFFFFF' if hollow else c));can.setLineWidth(.9)
    can.circle(x,y,r,stroke=1,fill=1)
def path(points,c=blue,width=1.2):
    can.setStrokeColor(HexColor(c));can.setLineWidth(width)
    p=can.beginPath();p.moveTo(*points[0])
    for xy in points[1:]:p.lineTo(*xy)
    can.drawPath(p)
def finish():
    can.showPage();can.save()
def compare():
    start('controls',151)
    data=rows(C/'calibration.csv')
    x=lambda a:167+15.35*a
    for v in [0,5,10,15,20]:
        line(x(v),14,x(v),118)
        text(x(v),2,v,8.5,slate,1)
    dot(169,139,r=2.7);text(177,136,'Observed',9.5,blue)
    dot(268,139,rust,2.7,True);text(276,136,'Mean after phase rotation',9.5,rust)
    for i,r in enumerate(data):
        y=105-i*27
        q=float(r['expected']);v=int(r['actual'])
        title=['Distant phases','Distant + seasonal gain','Full cycle','Full cycle + seasonal gain'][i]
        text(0,y-3,title,10,ink,0,i in (1,3))
        line(x(q),y,x(v),y,grey,1.35);dot(x(q),y,rust,3.05,True);dot(x(v),y,blue,3.05)
        text(x(q)-7,y-3,'%.2f'%q,9,rust,2)
        text(x(v)+7,y-3,v,10,blue,0,True)
    finish()
def atlas():
    allrows=rows(A/'control/data/phase/TESS-20-OC.csv')
    start('targets',509)
    for k,target in enumerate(sorted(rows(C/'timing20.csv'),key=lambda a:int(a['tic']))):
        z=[r for r in allrows if r['tic']==target['tic'] and r['secondary']=='0']
        assert len(z)==int(target['n_bins'])
        xx=[float(r['btjd']) for r in z]
        values=[float(r['oc_s']) for r in z];pred=[float(r['fitted_s']) for r in z]
        mx=math.ceil(max(map(abs,values+pred))/5)*5
        a=4+(k%4)*123;b=427-(k//4)*98
        text(a,b+67,target['tic'],9,blue if target['tic']=='311699919' else ink,0,True)
        text(a+108,b+67,'±%d s'%mx,8,slate,2)
        tr=lambda p:a+3+101*(p-min(xx))/(max(xx)-min(xx))
        y=lambda m:b+32+28*m/mx
        line(a,b+32,a+108,b+32,grid,.7);line(a,b+1,a+108,b+1,grid)
        for t,v,p in zip(xx,values,pred):
            x=tr(t);line(x,y(v),x,y(p),grey,.7)
            dot(x,y(v),blue,1.55)
            line(x-2.8,y(p),x+2.8,y(p),rust,1.45)
        text(a,b-9,str(round(min(xx))),7.5,slate)
        text(a+108,b-9,str(round(max(xx))),7.5,slate,2)
    dot(5,6,blue,1.85);text(12,3,'Primary timing',8.8)
    line(98,6,104,6,rust,1.5);text(110,3,'Fitted Gaia shape',8.8)
    text(484,3,'Time in BTJD',8.8,slate,2)
    finish()
def clocks():
    data=rows(A/'tests/results/sectors.csv')
    start('eclipses',184)
    for i in [0,1]:
        a=38+i*239
        t=[r for r in data if int(r['series'])==i]
        text(a,169,['Primary eclipses','Secondary eclipses'][i],10.4,ink,0,True)
        y=lambda v:31+(v+240)*.205
        for v in [-200,0,200,400]:
            line(a,y(v),a+202,y(v),grey if v==0 else grid,.6)
            text(a-6,y(v)-3,v,8.4,slate,2)
        for k,r in enumerate(t):
            x=a+14+28.6*k
            v,err,p=[float(r[n]) for n in ('observed_s','measurement_s','predicted_s')]
            line(x,y(v-err),x,y(v+err),blue,1.0)
            for s in (-1,1):line(x-2.7,y(v+s*err),x+2.7,y(v+s*err),blue,1)
            dot(x,y(v),blue,2.4)
            line(x-6,y(p),x+6,y(p),rust,1.7)
            text(x,19,r['sector'],8.8,slate,1)
    dot(40,6,blue,1.9);text(47,3,'Observed delay (s)',8.5)
    line(168,6,180,6,rust,1.6);text(187,3,'Gaia template with RV scale',8.5)
    text(476,3,'TESS sector',8.5,slate,2)
    finish()
def scans():
    start('periods',219)
    pts=rows(C/'periods.csv');r=[d for d in rows(C/'scan.csv') if 300<=float(d['period_d'])<=800]
    x=lambda p:40+.858*(p-300)
    for i,(key,ticks,lo,hi) in enumerate([('rms_s',[30,100,300,1000],20,1150),('rv_rms_kms',[5,8,11,14],3.7,14.4)]):
        b=127 if i==0 else 31
        fun=math.log10 if not i else float
        y=lambda q:b+70*(fun(q)-fun(lo))/(fun(hi)-fun(lo))
        text(40,b+78,['Primary prediction error (s)','Velocity residual RMS (km/s)'][i],10,ink,0,True)
        for v in ticks:
            line(40,y(v),469,y(v));text(33,y(v)-3,v,8.6,slate,2)
        for j,c in [(1,blue),(2,rust)]:
            p=float(pts[j]['period_d'])
            can.setDash(2,2);line(x(p),b,x(p),b+70,c,.72);can.setDash()
        path([(x(float(d['period_d'])),y(float(d[key]))) for d in r],ink,1.2)
        for j,c in [(1,blue),(2,rust)]:
            p=float(pts[j]['period_d']);v=float(pts[j][key]);dot(x(p),y(v),'#FFFFFF',3.65);dot(x(p),y(v),c,2.55)
            text(x(p)+11,y(v)+(-5 if i==0 else (-11 if j==2 else 1)),['','378.29','681.2'][j],9,c,0,True)
    for p in range(300,801,100):text(x(p),17,p,8.5,slate,1)
    text(256,2,'Trial period (days)',9,ink,1)
    finish()
def late():
    r=rows(C/'late_frames.csv');start('times',114)
    x=lambda j:92+(j+250)*1.48
    for j in [-250,-200,-150,-100,-50,0]:
        line(x(j),26,x(j),101)
        text(x(j),14,j,8.4,slate,1)
    for i,row in enumerate(r):
        y=88-i*24;text(2,y-3,'Sector '+row['sector'],9.6,ink)
        limits=[x(float(row['target_'+tag+'_s'])) for tag in ('min','median','max')]
        line(limits[0],y,limits[-1],y,blue,1.5)
        for m in limits[::2]:line(m,y-3,m,y+3,blue,1.15)
        dot(limits[1],y,blue,2.7)
        dot(x(float(row['raw_median_s'])),y,rust,2.8,True)
    text(277,1,'QLP minus reference time (s)',9,ink,1)
    finish()
def tables():
    time=sorted(rows(C/'timing20.csv'),key=lambda r:int(r['tic']))
    rv={q['tic']:q for q in rows(C/'full20.csv')}
    assert len(time)==len(rv)==20 and sum(int(q['n_primary']) for q in time)==3453
    assert sum(int(q['n_rv']) for q in rv.values())==779
    def fmt(p):return ('%.3f' if float(p)<.01 else '%.2f')%(100*float(p))
    def out(file,v):
        with (D/(file+'.tex')).open('w') as f:
            for a in v:
                line=' & '.join(map(str,a))+r' \\'
                if a[0]=='311699919':line=r'\bfseries\color{navy} '+line
                print(line,file=f)
    trows=[];vrows=[]
    for r in time:
        tic=r['tic'];v=rv[tic]
        trows.append([tic,'%.1f'%float(r['period_tdb_d']),r['n_primary'],r['n_bins'],r['n_seasons'],
           *['%.1f'%float(r[k]) for k in ('linear_held_s','orbit_held_s')],
           'Y' if r['far_sine_and_improves']=='1' else '--',
           'Y' if r['all_sine_and_improves']=='1' else '--',
           fmt(r['kepler_fit_fraction']),fmt(r['kepler_held_fraction'])])
        vrows.append([tic,v['n_rv'],v['blocks'],v['bad_train_blocks'],v['bad_rv_fits'],v['edge1'],v['edge2'],
                      *['%.1f'%float(v[k]) for k in ('year_s','circular_s','catalogue_s')],
                      fmt(v['catalogue_fraction'])])
    out('timings',trows);out('velocity',vrows)
if __name__=='__main__':
    compare();atlas();clocks();scans();late();tables()
