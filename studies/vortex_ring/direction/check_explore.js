// Offline control test for this study’s own generated viewer. Run with Node 18+.
// This is a minimal document, not a rendering engine. Only use trusted study HTML.
'use strict';
const assert = require('node:assert/strict');
const vm = require('node:vm');
const fs = require('node:fs');
const html = fs.readFileSync(process.argv[2] || 0, 'utf8');
const [base, rest] = html.split('<script>');
const code = rest.split('</script>')[0];
assert.doesNotMatch(base, /<script\s+src=|<link\s+rel=/);

class Element {
  constructor(tag = '', raw = '') {
    this.tag = tag;
    this.style = {};
    this.dataset = {value: raw.match(/data-value="([^"]*)"/)?.[1]};
    this.value = raw.match(/\svalue="([^"]*)"/)?.[1] || '';
    this.textContent = '';
    this.open = false;
    this.hidden = false;
    this.children = [];
    this.selectors = {};
  }
  setAttribute(key, val) { this[key] = String(val); }
  set innerHTML(value) {
    this.markup = value;
    assert.doesNotMatch(value, /\b(Infinity|NaN|undefined|null)\b/);
    const select = (pattern, tag) => [...value.matchAll(pattern)].map(m => new Element(tag, m[0]));
    this.children = select(/<button [^>]*>/g, 'button');
    this.selectors = {
      'svg': select(/<svg [^>]*>/g, 'svg'),
      '.track': select(/class="track"/g, 'div'),
      '.cursor': select(/class="tick cursor"/g, 'i'),
      'option': select(/<option>[^<]*<\/option>/g, 'option')
    };
  }
  get innerHTML() {return this.markup;}
  querySelectorAll(q) {return this.selectors[q];}
  querySelector(q) {return this.selectors[q][0];}
  click(x=0, y=0) {this.onclick({currentTarget:this,clientX:x,clientY:y});}
  getScreenCTM() {return {inverse: () => ({})};}
  getBoundingClientRect() {return {left:0, width:680};}
}
class DOMPoint {
  constructor(x, y) {this.x=x; this.y=y;}
  matrixTransform() {return this;}
}
const ids = {};
for (const el of base.matchAll(/<(\w+)[^>]*\sid="([^"]+)"[^>]*>/g)) {
  const [tagText, tag, id] = el;
  assert(!ids[id],id);
  ids[id] = new Element(tag,tagText);
}
const document = {getElementById(id) {assert.ok(ids[id],id);return ids[id];}};

vm.runInNewContext(code + String.raw`
  const click = (key,i) => {
    const list=$(key).children;
    list[i].click();
    assert.equal(list[i]['aria-pressed'],'true');
    assert.equal(list.filter(b=>b['aria-pressed']==='true').length,1);
  };
  let charts=0, samples=0, tables=0, periods=0;
  assert.equal($('family').querySelectorAll('option').length, Object.keys(DATA).length);
  for(const family of Object.keys(DATA)){
    $('family').value=family;
    $('family').onchange({target:$('family')});
    for(const mesh of [0,1]){
      click('mesh',mesh);
      assert.equal(ui.mesh,['c','f'][mesh]);
      assert.equal(ui.family,family);
      for(const j of [0,1]){
        click('sign',j);
        for(let i=0;i<5;i++){
          click('time',i);
          assert.equal(ui.sign,arms[j]);
          assert.equal(ui.time,i);
          assert.equal($('cards').querySelectorAll('svg').length,3);
          assert.equal($('contrast').innerHTML.match(/<tr>/g).length,5);
          assert.ok($('contrastintro').textContent.includes(String(ticks[i])));
          assert.ok($('contrast').innerHTML.includes(Math.log(current().mean.A).toFixed(5)));
          assert.equal($('tracks').querySelectorAll('svg').length,4);
          assert.ok(!$('outcome').open);
          assert.ok($('caseinfo').textContent.includes(pair()[ui.sign].name));
          assert.ok($('spatialtime').textContent.includes(String(ticks[i])));
          assert.equal(ui.point,(current().start+15)%240);
          assert.ok(inArc(ui.point));
          for(const m of ['J','A','s2']){
            assert.ok($('cards').innerHTML.includes(current().mean[m].toFixed(5)));
          }
          charts++;
        }
        $('cards').querySelector('svg').click(116,80);
        assert.equal(ui.time,1);
        $('tracks').querySelector('svg').click(285,25);
        assert.equal(ui.point,120);
        $('loop').querySelector('svg').click(140,8);
        assert(ui.point>=0 && ui.point<240);
        $('point').value=239;
        $('point').oninput();
        assert.equal(ui.point,239);
        $('pinBtn').click();
        assert.equal(ui.point,(current().start+15)%240);
      }
      if(!pair().p.outcome){
        assert.ok($('pairdetail').hidden);
        continue;
      }
      assert(!$('pairdetail').hidden);
      $('outcome').open=true;
      for(const j of [0,1]){
        click('horizon',j);
        assert.equal(ui.horizon,[180,240][j]);
        const tbl=$('summary').innerHTML;
        assert.equal(tbl.match(/<tr>/g).length,9);
        for(const k of arms){
          const r=pair()[k].outcome[ui.horizon];
          assert.ok(tbl.includes('<td>'+num(r.joined)+'</td>'));
          if(r.join===1)assert.ok(tbl.includes('<td>'+num(r.first)+'</td>'));
        }
        tables++;
      }
      const bars=$('timelines').querySelectorAll('.track');
      assert.equal(bars.length,2);
      bars[0].click(380);
      assert.equal(Number($('when').textContent),180);
      bars[1].click(680);
      assert.equal(Number($('when').textContent),240);
      for(let t=520;t<=1200;t++){
        $('late').value=t;
        $('late').oninput();
        assert.equal(Number($('when').textContent),t/5);
        const expected=arms.map(k=>{
          const runs=pair()[k].outcome.runs.filter(r=>r.start<=t/5 && t/5<=r.last);
          assert.equal(runs.length,1);
          samples++;
          return labels[k]+'   ·   '+stateNames[runs[0].state];
        }).join('       /       ');
        assert.equal($('moment').textContent,expected);
      }
      for(const k of arms)periods+=pair()[k].outcome.runs.length;
    }
  }
  console.log('Offline explorer controls passed in a mock document.',{charts,samples,tables,periods});
`, {document,assert,console,DOMPoint});
