"""Generate the Russian diagnostic plot from the archived, untrimmed samples."""
from measure import *
import xml.etree.ElementTree as ET

def main():
    tic='355771612'
    file=U/'examples_200k.npz'
    assert hashlib.sha256(file.read_bytes()).hexdigest()==file.with_suffix('.sha256').read_text().strip()
    records=[r for r in rows(U/'sectors_200k.csv') if r['tic']==tic]
    ink='#172F47';quiet='#536A7A';raw='#047667';clip='#BD501E'
    sheet=['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="788" viewBox="0 0 1160 788">',
           '<title>Выбор минимума у TIC 355771612 в секторах 8 и 9</title>',
           '<desc>Более глубокий из двух минимумов сначала выбран, затем пропущен. При ограничении обеих глубин на уровне 15 сигм в центре они становятся неразличимыми.</desc>',
           '<rect width="1160" height="788" fill="white"/>',
           '<g font-family="Arial, Helvetica, sans-serif">']
    def label(x,y,txt,size=16,color=ink,weight=400,anchor='start'):
        sheet.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{txt}</text>')
    def line(x1,y1,x2,y2,c='#D9E3E9',style=''):
        sheet.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" {style}/>')
    def circle(x,y,c,size):
        sheet.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size}" opacity=".79" fill="{c}"/>')
    label(44,40,'TIC 355771612   /   TESS QLP',16,raw,700)
    label(44,82,'Почему поиск выбрал разные затмения',32,ink,700)
    circle(49,113,raw,4);label(62,119,'Поток после удаления тренда',17,quiet)
    circle(369,113,clip,4);label(382,119,'Значение, переданное в поиск после ограничения на уровне −15σ',17,quiet)
    line(44,139,1112,139)
    label(44,177,'Δ поток, %',15,quiet,600)
    label(398,177,'A  ·  Выбор исходного поиска',19,ink,700,'middle')
    label(884,177,'B  ·  Другой минимум',19,ink,700,'middle')
    with np.load(file,allow_pickle=False) as archive:
        for i,r in enumerate(records):
            key=tic+'_'+r['role']+'_';col=r['flux'];a={k[len(key):]:archive[k] for k in archive.files if k.startswith(key)}
            t,y,d,sig=detrend(a,col,int(r['cadence_s']));p=float(r['period']);e=float(r['epoch_btjd'])
            base=204+i*242
            label(44,base+74,'Сектор '+r['sector'],17,ink,700)
            label(44,base+97,'−'+f'{1500*sig:.1f}'.replace('.',',')+'%',16,clip,700)
            label(44,base+117,'порог',14,quiet)
            for j,k in enumerate('ab'):
                x=24*s.centered(t,p,e+p*float(r[k+'_phase']));z=abs(x)<=3.5
                left=173+j*486;Y=lambda v:base+15-v*2.50
                X=lambda v:left+(v+3.5)*450/7
                sheet.append(f'<rect x="{left}" y="{base}" width="450" height="190" fill="#F5F8F9"/>')
                for u in (-60,-40,-20,0):
                    line(left,Y(u),left+450,Y(u))
                    label(left-8,Y(u)+5,str(u).replace('-','−'),14,quiet,400,'end')
                for u in range(-3,4):
                    label(X(u),base+211,str(u).replace('-','−'),14,quiet,400,'middle')
                edge=Y(-1500*sig)
                line(left,edge,left+450,edge,clip,'stroke-dasharray="4,4"')
                for v,f in zip(x[z],d[z]):
                    circle(X(v),Y(100*f),raw,3.8)
                    if f< -15*sig:
                        line(X(v),edge,X(v),Y(100*f),clip,'stroke-opacity="0.13"')
                        circle(X(v),edge,clip,3.4)
    line(44,678,1112,678)
    label(580,706,'Время от центра каждого минимума, часы',17,quiet,400,'middle')
    label(44,747,'Оба затмения превышают порог. При поиске они выглядят почти одинаково глубокими.',19,ink,700)
    label(44,773,'Каждая точка соответствует 30-минутному измерению. По горизонтали совмещены все циклы сектора.',15,quiet)
    sheet.append('</g></svg>')
    doc='\n'.join(sheet);ET.fromstring(doc)
    (U/'minimum.svg').write_text(doc)
if __name__=='__main__':main()
