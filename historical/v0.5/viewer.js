"use strict";
const $=id=>document.getElementById(id), html=(id,s)=>$(id).innerHTML=s, txt=(id,s)=>$(id).textContent=s;
const esc=t=>String(t??'').replace(/[<>"'&]/g,k=>({'<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;','&':'&amp;'}[k]));
const bytes=s=>{if(Uint8Array.fromBase64)return Uint8Array.fromBase64(s);const v=atob(s),a=new Uint8Array(v.length);for(let i=0;i<v.length;i++)a[i]=v.charCodeAt(i);return a};
const D=JSON.parse($('info').textContent),C=D.counts,N=C.total,buf=bytes($('index').textContent),view=new DataView(buf.buffer);
const num=(n,k=0)=>Number(n).toLocaleString('ru-RU',{maximumFractionDigits:k}),fmt=(n,k=5)=>Number.isFinite(+n)&&n!==''&&n!=null?(+n).toFixed(k).replace('.',','):'—';
const id=i=>view.getFloat64(36*i,true),at=(i,j)=>buf[i*36+j],val=(i,j)=>view.getFloat32(i*36+j,true),flag=i=>at(i,9),pos=i=>at(i,10),sector=i=>at(i,8),p=i=>val(i,12),sig=i=>val(i,16),wave=i=>val(i,20),power=i=>val(i,24),deep=i=>val(i,28);
const preferred=355307957, specific=(i)=>id(i)===preferred, rep=i=>!!(flag(i)&8),near=i=>rep(i)&&pos(i)===1,front=i=>near(i)&&(flag(i)&64),empty=i=>near(i)&&(flag(i)&32)&&!at(i,34);
const isFree=i=>{const a=D.ga[id(i)];return empty(i)&&(flag(i)&128)&&a&&!a[1]&&!a[2]&&!a[3]&&!a[9]};
const qa=location.hash.match(/^#(?:tic-)?(\d+)$/i),wanted=qa?+qa[1]:preferred;
let cursor=-1,all=[],page=0,mode=0,chunk=-1,extras,folds,chart={},size=10,typing;
const review=new Set(/*REVIEW*/),inReview=i=>front(i)&&review.has(id(i));
const opts=[['near','Повтор у цели',near],['orbit','У цели и длинная орбита',front],['review','Тройки для проверки · '+review.size,inReview],['long','Все длинные орбиты',i=>flag(i)&64],['open','Нет совпадения в 18 таблицах',empty],['free','Также без класса и орбиты Gaia',isFree],['rep','Строгий повтор',rep],['off','Повтор со смещением',i=>rep(i)&&pos(i)===2],['map','Есть карта пикселей',i=>at(i,33)>0],['strong','Сильный провал',i=>flag(i)&2],['dip','Прошли первый порог',i=>flag(i)&1],['wave','Устойчивое колебание',i=>flag(i)&4],['all','Вся выборка',i=>true]];
const counters=[['all','Целей TIC',N],['strong','Сильный провал',C.strong],['rep','Строгий повтор',C.strict],['near','Повтор у цели',C.near],['orbit','У цели и длинная орбита',C.near_long]];
html('counts',counters.map(([k,a,n])=>`<button data-k="${k}"><b>${num(n)}</b><span>${a}</span></button>`).join(''));
html('filter',opts.map(([k,s])=>`<option value="${k}">${s}</option>`).join(''));
const ranks=new Float64Array(N),sectors=new Set();
for(let i=0;i<N;i++){sectors.add(sector(i));let f=flag(i);ranks[i]=1e10*specific(i)+2e8*!!inReview(i)+1e9*(+near(i))+1e8*(!!(f&64))+1e7*(+rep(i))+1e6*!!(f&2)+1e5*!!(f&4)+Math.min(sig(i),99999);if(id(i)===wanted)cursor=i}
for(let s of [...sectors].sort((a,b)=>a-b))$('sector').add(new Option('Сектор '+s,s));
const style=(s,k='')=>`<span class="chip ${k}">${s}</span>`;
function badge(i){
 if(inReview(i))return style('Проверить тройку','hint');
 if(front(i))return style('Две шкалы времени','hint');
 if(near(i))return style('У цели','on');
 if(rep(i)&&pos(i)===2)return style('Смещение','off');
 if(rep(i))return style('Повтор','hint');
 if(flag(i)&2)return style('Сильный');
 if(flag(i)&4)return style('Колебания');
 return style('S'+sector(i));
}
function filters(hold=false){
 let k=$('filter').value,s=+$('sector').value,match=opts.find(a=>a[0]===k)[2],q=$('search').value.replace(/\D/g,'');
 let order=$('order').value;
 all=[];let exact=-1;
 for(let i=0;i<N;i++)if((!s||s===sector(i))&&match(i)&&(!q||String(id(i)).includes(q))){all.push(i);if(q&&id(i)===+q)exact=i}
 const c={priority:(a,b)=>ranks[b]-ranks[a],period:(a,b)=>p(a)-p(b),longer:(a,b)=>p(b)-p(a),snr:(a,b)=>sig(b)-sig(a),r2:(a,b)=>power(b)-power(a),tic:(a,b)=>id(a)-id(b)}[order];
 all.sort(c);
 if(exact>=0){all.splice(all.indexOf(exact),1);all.unshift(exact)}
 if(!hold||!all.includes(cursor))cursor=all.length?all[0]:-1;
 page=cursor<0?0:Math.floor(all.indexOf(cursor)/size);
 for(let b of $('counts').children)b.classList.toggle('active',b.dataset.k===k);
 txt('result','Найдено '+num(all.length));drawList();
 $('star').hidden=cursor<0;$('empty').hidden=cursor>=0;
 if(cursor>=0)choose(cursor,false)
}
function drawList(){
 html('list',all.slice(page*size,(page+1)*size).map(i=>`<button class="item ${i===cursor?'selected':''}" data-i="${i}"><div class="top"><b>TIC ${id(i)}</b>${badge(i)}</div><div class="muted top"><span>${$('filter').value==='wave'?'Pлс '+fmt(wave(i),5):'P '+fmt(p(i),5)} сут.</span><span>${$('filter').value==='wave'?'R² '+fmt(power(i),2):'S/N '+num(sig(i),1)} · S${sector(i)}</span></div></button>`).join(''));
 txt('page',all.length?(page+1)+' / '+num(Math.ceil(all.length/size)):'—');
 $('prev').disabled=!page;$('next').disabled=(page+1)*size>=all.length;
}
function reset(k){$('filter').value=k;$('search').value='';$('sector').value=0;$('order').value='priority';filters()}
function collapse(v){for(let q of ['list','pager'])$(q).classList.toggle('collapsed',v);txt('mobileToggle',v?'Показать список':'Скрыть список')}
$('mobileToggle').onclick=()=>collapse(!$('list').classList.contains('collapsed'));
$('prev').onclick=()=>{page--;drawList()};$('next').onclick=()=>{page++;drawList()};
$('list').onclick=e=>{let b=e.target.closest('button');if(b){choose(+b.dataset.i,true);if(innerWidth<=850)collapse(true)}};
$('search').oninput=()=>{clearTimeout(typing);typing=setTimeout(()=>{$('filter').value='all';$('sector').value=0;filters();if(innerWidth<=850)collapse(false)},160)};
for(let k of ['filter','sector','order'])$(k).onchange=()=>{filters();if(innerWidth<=850)collapse(false)};
$('counts').onclick=e=>{let b=e.target.closest('button');if(b){reset(b.dataset.k);collapse(false)}};
function getDetails(i){
 if(chunk!==Math.floor(i/1000)){
  chunk=Math.floor(i/1000);let block=$('z'+chunk).textContent;
  extras=new DataView(bytes(block.slice(0,37336)).buffer);folds=block.slice(37336)
 }
 let j=i%1000;
 return Array.from({length:7},(_,h)=>extras.getFloat32(j*28+4*h,true))
}
function choose(i,update){
 cursor=i;let tid=id(i),s=sector(i),[mag,ra,dec,score,epoch,h,amp]=getDetails(i);
 if(update){drawList();try{history.replaceState(null,'','#tic-'+tid)}catch{}}
 txt('tic','TIC '+tid);html('quality',badge(i));txt('coords',`Сектор ${s}  ·  T ${fmt(mag,2)}  ·  α ${fmt(ra,5)}°  ·  δ ${fmt(dec,5)}°`);
 const label='s'+String(s).padStart(4,0),name=String(tid).padStart(16,0);
 $('raw').href=`https://stpubdata.s3.amazonaws.com/mast/hlsp/qlp/${label}/${name.match(/.{4}/g).join('/')}/hlsp_qlp_tess_ffi_${label}-${name}_tess_v01_llc.fits`;
 const a=D.other[tid];$('featured').hidden=tid!==preferred;
 html('keys',[['Период BLS',fmt(p(i),6)+' сут.'],['Глубина BLS',fmt(deep(i)/10000,3)+' %'],['S/N · повторы',num(sig(i),1)+' · '+at(i,32)],['Период ЛС',fmt(wave(i),5)+' сут.']].map(([k,v])=>`<div class="key"><small>${k}</small><b>${v}</b></div>`).join(''));
 for(let b of $('tabs').children)b.hidden=+b.dataset.mode>=2&&!a;
 mode=$('filter').value==='wave'?1:0;phase();
 const m=D.maps[tid]||[];
 $('mapsel').hidden=!m.length;
 html('mapsel',m.map((v,j)=>`<option value="${j}">S${v.s} · ${v.m==='box'?'провал':'волна'}</option>`).join(''));
 map();catalog()
}
function decode(s){
 let b=bytes(s),q=new DataView(b.buffer),a=q.getFloat32(0,true);
 return Array.from(new Int8Array(b.buffer,4),v=>v===-128?null:v*a/10)
}
const line=(x,y,u,v,col,dash='')=>`<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${col}" stroke-dasharray="${dash}"/>`;
const tag=(x,y,s,align='middle',c='#9eafc5')=>`<text x="${x}" y="${y}" font-size="11.5" text-anchor="${align}" fill="${c}">${s}</text>`;
function phase(){
 if(cursor<0)return;
 const i=cursor,tid=id(i),a=D.other[tid],host=$('phase'),W=Math.max(270,host.clientWidth),H=host.clientHeight;
 const L=57,U=16,R=W-12,B=H-41,m=mode===1;
 let j=(i%1000)*272+136*m,base=decode(folds.slice(j,j+136)),q=a?decode(a[3]):[];
 const colors=['#73dece','#ffb77d'],series=mode===3?[base,q]:[mode===2?q:base];
 const data=series.flat().filter(Number.isFinite),lo=Math.min(0,...data),hi=Math.max(0,...data),span=(hi-lo)||1;
 const x=k=>L+(R-L)*(k+.25),y=v=>B-(B-U)*(.09+.82*(v-lo)/span),idx=k=>(k+(m?0:24))%96;
 let svg=tag(3,12,'ΔF, %','start')+tag((L+R)/2,H-2,'Фаза');
 for(let n=0;n<5;n++){
    const v=lo+n*(hi-lo)/4;
    svg+=line(L,y(v),R,y(v),'#2c3c4d')+tag(L-7,y(v)+4,fmt(v,span<.1?3:span<5?2:1),'end')
 }
 if(hi>0&&lo<0)svg+=line(L,y(0),R,y(0),'#566777','4 4');
 for(let f of [-.25,0,.25,.5,.75]){
    let z=x(f);svg+=line(z,U,z,B,f===0?'#74919c':'#26384c','3 5')+tag(z,B+17,fmt(f+(m?.25:0),2))
 }
 const lines=[];
 series.forEach((v,n)=>{
    const col=mode===2?colors[1]:colors[n],radius=W>550?2.45:1.75;
    let path='',dots='',start=true;
    for(let k=0;k<96;k++){
      const value=v[idx(k)];if(value===null){start=true;continue}
      const u=x((k+.5)/96-.25),b=y(value);
      path+=(start?'M':'L')+u+','+b;start=false;
      dots+=`<circle cx="${u}" cy="${b}" r="${radius}" fill="${col}"/>`
    }
    lines.push(`<path d="${path}" fill="none" stroke="${col}" stroke-width="1.4" opacity=".66"/>`+dots)
 });
 html('phase',`<svg role="img" aria-label="Изменение блеска по фазе" width="100%" height="100%" viewBox="0 0 ${W} ${H}">${svg}${lines.join('')}</svg>`);
 let other=mode>=2?`<span style="color:#ffb77d">S${a[0]} · ${fmt(a[1],6)} сут.</span>${a[2]!==''?' · Δt '+fmt(a[2],2)+' ч':''}${rep(i)?' · Строгий повтор':' · Нет строгого повтора'}`:'';
 let primary=`<span style="color:#76e0cc">S${sector(i)} · ${fmt(p(i),6)} сут.</span>`;
 html('legend',m?`Пик Ломба — Скаргла · R² ${fmt(power(i),3)} · ${flag(i)&4?'Устойчивый сигнал':'Не прошёл проверку устойчивости'}`:mode===0?primary+' · '+(flag(i)&16?'Период близок к оценке по SAP':'По SAP найден другой период'):mode===2?other:primary+' &nbsp; / &nbsp; '+other);
 for(let b of $('tabs').children)b.classList.toggle('active',+b.dataset.mode===mode);
 $('tip').hidden=true;chart={L,R,series,idx,m}
}
$('tabs').onclick=e=>{if(e.target.dataset.mode!=null){mode=+e.target.dataset.mode;phase()}};
$('phase').onpointermove=e=>{
 const {L,R,series,idx,m}=chart,b=$('phase').getBoundingClientRect(),xx=e.clientX-b.left,tip=$('tip');
 let k=Math.floor((xx-L)/(R-L)*96);
 if(k<0||k>=96){tip.hidden=true;return}
 tip.hidden=false;
 txt('tip',`φ ${fmt((k+.5)/96-(m?0:.25),3)} · ${series.map(a=>fmt(a[idx(k)],3)+' %').join(' / ')}`);
 tip.style.left=Math.max(0,Math.min(xx+5,b.width-tip.offsetWidth))+'px'
};
$('phase').onpointerleave=()=>$('tip').hidden=true;
function heat(arr,m,field){
 let a=arr.flat(),low=Math.min(...a),high=Math.max(...a),col=(x)=>{
 let t=Math.pow(Math.max(0,(x-low)/(high-low||1)),field?.55:.83),colors=field?[[15,26,43],[45,85,145],[101,205,202],[250,248,207]]:[[15,26,43],[77,65,123],[208,94,105],[255,223,135]],n=Math.min(2,Math.floor(t*3));
 return 'rgb('+colors[n].map((x,i)=>Math.round(x+(colors[n+1][i]-x)*(3*t-n))).join(',')+')'};
 let s='',cx=x=>10+20*x,cy=y=>170-20*y;
 for(let j=0;j<81;j++)s+=`<rect x="${20*(j%9)}" y="${20*(8-Math.floor(j/9))}" width="19.65" height="19.65" rx="1.1" fill="${col(a[j])}"/>`;
 let x=cx(m.tx),y=cy(m.ty),u=cx(m.x),v=cy(m.y);
 s+=`<circle cx="${x}" cy="${y}" r="9" stroke="#101c2a" stroke-width="3.1" fill="none"/><circle cx="${x}" cy="${y}" r="9" stroke="#fff" stroke-width="1.5" fill="none"/>`;
 for(let [c,w] of [['#091523',3.3],['#6dffdb',1.8]])s+=`<path d="M${u-6} ${v}h12 M${u} ${v-6}v12" fill="none" stroke="${c}" stroke-width="${w}"/>`;
 return `<div><p>${field?'Поле':'Переменность'}</p><svg role="img" aria-label="Карта 9 на 9" viewBox="0 0 180 180">${s}</svg></div>`
}
function map(){
 let m=(D.maps[id(cursor)]||[])[+$('mapsel').value||0];
 $('pixels').hidden=!m;
 if(!m){html('images','');txt('mapText',rep(cursor)?'Карта не прошла проверку качества или файл недоступен. Источник сигнала не определён.':'Для этой цели нет пиксельной карты. На графике может присутствовать свет соседей.');return}
 html('images',heat(m.b,m,true)+heat(m.a,m,false));
 const text={near:'У цели',offset:'Смещение от цели',border:'Пограничная локализация',uncertain:'Ненадёжная локализация'};
 html('mapText',`○ TIC &nbsp; <span style="color:#6dffdb">＋</span> центр сигнала &nbsp; · &nbsp; ${fmt(m.d,3)} пикс.<br>${text[m.q]} · 9 × 9 пикселей`);
 $('pixels').href=m.u
}
$('mapsel').onchange=map;
function catalog(){
 const i=cursor,t=id(i),g=D.ga[t],rows=D.cats[t]||[],n=flag(i)&32?18:13;
 let v='';
 if(g){
    let [sid,klass,period,type,orb,err,sep,known,comp,rotation]=g;
    let sel="SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id="+sid;
    v=`<p>Gaia DR4 ${esc(sid)} ${sep!==''?' · '+fmt(sep,2)+'″':''}</p>`;
    if(klass||period)v+=`<p>Класс ${esc(klass||'—')} ${period?' · затмения '+fmt(period,5)+' сут.':''}</p>`;
    if(type)v+=`<p><b>${esc(type)}</b>${orb?' · '+num(orb,3)+(err?' ± '+num(err,2):'')+' сут.':''}</p><a target="_blank" rel="noopener" href="https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=${encodeURIComponent(sel)}">Решение Gaia · CSV ↗</a>`;
    if(inReview(i))v+='<p>Два минимума повторяются в обоих секторах. Кандидат на проверку кратности.</p>';
    if(+known||+comp)v+='<p>Есть в подборке кандидатов на кратные системы.</p>';
    if(rotation)v+=`<p>Вращение · ${fmt(rotation,5)} сут.</p>`; if(!klass&&!period&&!type&&!rotation&&flag(i)&128)v+='<p>В проверенных таблицах Gaia класса и орбиты нет.</p>'
 }else v='<p>В выборке нет отдельного сопоставления с Gaia DR4 для этой цели.</p>';
 html('gaia',v);
 html('near',`<div class="little muted">${n} таблиц · TIC или в радиусе 21″</div>`+(rows.length?rows.slice(0,6).map(([k,name,per,type,d,r])=>`<p><b>${esc(k)}</b> · ${esc(r==='tic'?'тот же TIC':fmt(d,1)+'″')}${Number(per)>0?' · '+num(per,5)+' сут.':''}</p>`).join('')+(rows.length>6?'Ещё '+(rows.length-6):''):'<p>Совпадений нет. Это не устанавливает новизну.</p>'))
}
if(cursor<0||!near(cursor))$('filter').value='all';
filters(true);collapse(true);
let timer;window.addEventListener('resize',()=>{clearTimeout(timer);timer=setTimeout(phase,100)});
