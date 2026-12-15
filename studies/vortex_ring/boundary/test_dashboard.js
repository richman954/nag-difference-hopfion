// JavaScript smoke test for the local HTML. Supply a path or pipe the viewer into Node.
'use strict';
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(process.argv[2] || 0,'utf8');
const script=html.split('<script>')[1].split('</script>')[0];
class Element{
 constructor(value=''){this.value=value;this.dataset={};this.style={};this.textContent='';this.markup=''}
 set innerHTML(s){
   assert.doesNotMatch(s,/\b(undefined|NaN|Infinity)\b/);
   this.markup=s;
   this.buttons=[...s.matchAll(/data-mode="([^"]+)"/g)].map(v=>{const e=new Element();e.dataset.mode=v[1];return e});
   this.options=[...s.matchAll(/<option value="([^"]+)"/g)].map(v=>v[1]);
   this.cursors=[...s.matchAll(/class="cursor"/g)].map(()=>new Element());
   this.bars=[...s.matchAll(/class="bar"/g)].map(()=>new Element());
 }
 get innerHTML(){return this.markup}
 querySelectorAll(q){return {'button':this.buttons,'.cursor':this.cursors,'.bar':this.bars}[q]||[]}
 querySelector(q){return this.markup.includes('<'+q)}
 setAttribute(k,v){this[k]=v}
 setPointerCapture(){}
 getBoundingClientRect(){return {left:0,width:500}}
}
const dom={};
for(const match of html.split('<script>')[0].matchAll(/<[^>]+\bid="([^"]+)"[^>]*>/g)){
  const [element,key]=match;
  assert.equal(dom[key],undefined);
  dom[key]=new Element(element.match(/value="([^"]+)"/)?.[1]||'');
  dom[key].checked=element.includes('checked');
}
const document={getElementById(id){assert.ok(dom[id],id);return dom[id]}};
vm.runInNewContext(script+String.raw`
let seen=new Set(),comparisons=0,views=0,absent=0;
const testNumber=(x,y)=>assert.ok(Math.abs(x-y)<1e-8);
function set(k,v){
 assert.ok(el(k).options.includes(v),k+'='+v);
 el(k).value=v;
 (el(k).onchange||el(k).oninput)();
}
for(const button of el('modes').buttons){
 button.onclick();
 for(const family of el('family').options){
  set('family',family);
  for(const source of el('series').options){
   set('series',source);
   assert.ok(selection.every(d=>d.source===source));
   if(mode==='B')assert.ok(selection.every(d=>d.code==='X40'||d.code.startsWith('B')));
   for(const d of selection){
    seen.add(d.name);
    let ticks=0;
    for(const r of d.runs){
      ticks+=Math.round((r[2]-r[1])*5)+1;
      for(const t of [r[1],r[2]]){
        el('tick').value=String(Math.round(t*5));el('tick').oninput();
        assert.ok(el('tickdetail').innerHTML.includes(runText(r)));
      }
    }
    assert.equal(ticks,981);
   }
   el('timeline').bars[0].onclick({clientX:250});
   assert.equal(el('tickv').textContent,'202.0');
   if(selection.length<2)continue;
   const codes=selection.map(d=>d.code);
   for(let i=0;i<codes.length;i++)for(let j=i+1;j<codes.length;j++){
    set('left',codes[i]);set('right',codes[j]);comparisons++;
    assert.equal(el('nameA').textContent,selection[i].name);
    assert.equal(el('nameB').textContent,selection[j].name);
    for(const label of el('frame').options){
     set('frame',label);
     for(const [az,elv,z] of [[-25,18,false],[90,0,true],[180,90,false]]){
      el('az').value=String(az);el('elev').value=String(elv);
      el('zoom').checked=z;el('zoom').oninput();
      for(const [key,d] of [['A',selection[i]],['B',selection[j]]]){
       const svg=el('geo'+key).innerHTML,f=d.frames[label];
       if(f){
        assert.ok(svg.includes('<svg'));
        assert.ok(svg.includes('#036960')&&svg.includes('#b54224'));
        assert.ok(el('facts'+key).innerHTML.includes(fmt(f.length,2)));
        assert.ok(el('time'+key).textContent.includes(fmt(f.t)));
        views++;
       }else{
        assert.ok(svg.includes('No loop-and-line snapshot'));
        assert.ok(!svg.includes('<svg'));
        assert.equal(el('facts'+key).innerHTML,'');
        absent++;
       }
      }
     }
    }
   }
   set('frame','returning');
   el('home').onclick();
   el('geoA').onpointerdown({button:0,clientX:20,clientY:20,pointerId:1});
   el('geoA').onpointermove({clientX:60,clientY:20});
   el('geoA').onpointerup();
   if(selection.find(d=>d.code===el('left').value).frames.returning)assert.equal(+el('az').value,-1);
   el('home').onclick();
  }
 }
}
assert.equal(seen.size,paths.length);
console.log('Dashboard controls passed.',paths.length,'paths,',comparisons,'ordered-by-size comparisons,',views,'geometry views,',absent,'missing views checked.');
`,{document,console,assert});
