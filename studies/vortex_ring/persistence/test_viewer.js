const vm=require('vm'),fs=require('fs');
class Elem {
 constructor(){this.dataset={};this.style={};this.parentNode={};this.value="all";this.classList={toggle:()=>null}}
 set innerHTML(x){this.h=x;this.buttons=[...x.matchAll(/data-(index|key)="([^"]+)"/g)].map(x=>{let b=new Elem();b.dataset[x[1]]=x[2];return b});}
 get innerHTML(){return this.h}
 querySelectorAll(){return this.buttons}
 setAttribute(k,v){this[k]=v}
 scrollIntoView(){}
 focus(){}
}
const dom={};["which","az","elev","ghost","zoom"].forEach(id=>dom[id]=new Elem());dom.which.value="V2a0c";dom.az.value="20";dom.elev.value="25";dom.ghost.checked=dom.zoom.checked=true;let document={getElementById:id=>id==='switch'&&!dom.detail?.h?.includes('id="switch"')?null:(dom[id]??=new Elem())};let window={matchMedia:()=>({matches:false})};const code=fs.readFileSync('results/Persistence_explorer.html','utf8').split('<script>')[1].split('</script>')[0];
vm.runInNewContext(code+`
let calls=0;
for(const key of Object.keys(shape))for(const z of [true,false])for(const angle of [20,-180,90,0]){el("which").value=key;el("az").value=angle;el("zoom").checked=z;el("which").oninput();if(/undefined|NaN/.test(el("views").h)||el("views").h.split("<svg").length!==4)throw Error("shapes")};console.log("geometry",Object.keys(shape))
if(el('tracks').buttons.length!==24)throw Error('initial paths')
el('switch').onclick()
if(!el('detail').h.includes('V1a0f'))throw Error('switch')
for(const b of el('tabs').buttons){
 b.onclick()
 for(const key of Object.keys(tests)){
 el('filter').value=key;el('filter').onchange()
 for(const z of el('tracks').buttons){
  z.onclick()
  if(/undefined|NaN/.test(el('detail').h+el('tracks').h))throw Error('data')
  calls++;
 }
 }
 el('reset').onclick()
}
console.log('detail checks',calls,'panels',available.length)
`,{document,window,console})
