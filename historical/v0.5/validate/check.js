try{
 function check(a,b){if(!a)throw Error(b)}
 check(id(cursor)===355307957,'selected');
 check(document.documentElement.scrollWidth<=innerWidth+2,'horizontal width');
 check($('phase').querySelectorAll('circle').length>65,'data');
 check($('images').querySelectorAll('rect').length===162,'pixels');
 check(near(cursor)&&front(cursor),'orbit');
 for(let b of $('tabs').children){b.click();check($('phase').querySelectorAll('circle').length>60,'all folds')}
 for(let a of ['review','free','open','orbit','rep','off','all','wave','strong','near']){
    reset(a);
    check(a!=='all'||all.length===N,'count');
    check(a!=='rep'||all.length===C.strict,'strict');
    check(a!=='near'||all.length===C.near,'near');
    check(a!=='review'||(all.length===20&&all.every(inReview)),'review');
    check(a!=='free'||all.length===C.near_open,'free');
    check(a!=='open'||all.length===C.near_clear,'open');
    check(a!=='orbit'||all.length===C.near_long,'long');
    if(all.length>size){$('next').click();$('list').children[0].click();$('prev').click()}
 }
 check(new Set(Array.from({length:N},(_,i)=>id(i))).size===N,'ids');
 for(let i of [0,999,1000,9999,10000,99999,100000,N-1]){
    choose(i,false);check($('phase').querySelectorAll('circle').length>0,'profile '+i);
    check($('raw').href.includes(String(id(i))),'link')
 }
 $('filter').value='all';$('search').value='355307957';filters();check(id(cursor)===355307957,'search');
 reset('near');collapse(true);$('phase').querySelector('svg').setAttribute('data-state','ready');
 document.querySelector('.kicker').textContent='QA · OK';
}catch(e){document.body.innerText='FAIL '+e+' '+e.stack}
