"""Generate an offline paired, whole-ring explorer from the recorded measurements.

Example: python explore.py results/Direction_explorer.html
Use --early-only during development to skip *all* post-cutoff trace access.
Use --smoke to exercise the controls and timing data with a Node.js mock document.
No browser is required to generate the file or to perform the numerical checks.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

from events import evaluate


RAW = Path(__file__).resolve().parent / 'raw'
TIMES = np.arange(88, 105, 4)
WINDOWS = (np.arange(240)[:, None] + np.arange(30)) % 240


def records(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def read_early(name, raw):
    with np.load(raw / (name + '_ring.npz'), allow_pickle=False) as source:
        arrays = {k: source[k] for k in ['xyz', 'gap', 'J', 's1', 's2', 'A']}
        if not np.array_equal(source['t'], TIMES):
            raise ValueError('Incorrect early times for ' + name)
    for key, a in arrays.items():
        shape = (5, 240, 3) if key == 'xyz' else (5, 240)
        if a.shape != shape or not np.isfinite(a).all():
            raise ValueError('Check early data for ' + name + ', ' + key)
        if key != 'xyz' and a.min() <= 0:
            raise ValueError('Expected positive values for ' + key)
    if np.any(arrays['s1'] < arrays['s2']):
        raise ValueError('Singular values out of order')
    np.testing.assert_allclose(arrays['J'], arrays['s1'] * arrays['s2'], rtol=1e-10)
    np.testing.assert_allclose(arrays['A'], arrays['s1'] / arrays['s2'], rtol=1e-10)
    frames = []
    for i, (r, t) in enumerate(zip(records(raw / (name + '_obs.csv')), TIMES, strict=True)):
        if r['case'] != name or float(r['t']) != t:
            raise ValueError('Case or snapshot mismatch')
        start = int(r['start'])
        if start != int(arrays['gap'][i][WINDOWS].mean(1).argmin()):
            raise ValueError('Arc selection mismatch for ' + name)
        ix = WINDOWS[start]
        mean = {}
        for k, column in [('J', 'logJ'), ('A', 'logA'), ('s2', 'logsv')]:
            z = float(r[column])
            if not math.isclose(np.log(arrays[k][i][ix]).mean(), z, abs_tol=1e-10):
                raise ValueError('Arc geometric mean mismatch for ' + k)
            mean[k] = math.exp(z)
        # Presentation precision only. Keep the arc statistics at full precision.
        frame = {k: a[i].round(8).tolist() for k, a in arrays.items()}
        frames.append(dict(t=int(t), start=start, mean=mean, **frame))
    return frames


def observe(name, trace):
    short, _ = evaluate(name, trace, stop=180, step=2)
    long, runs = evaluate(name, trace, stop=240, step=2)
    if long['state_at_start'] != 'separate':
        raise ValueError('The accepted prefix must end with a loop and line')
    for state in ('joined', 'separate', 'unknown', 'open_multi'):
        budget = sum(r['mid_duration'] for r in runs if r['state'] == state)
        if not math.isclose(budget, long[state], abs_tol=1e-8):
            raise ValueError('Inconsistent occupation time')
    return {'180': short, '240': long, 'runs': runs}


def collect(raw=RAW, early_only=False):
    groups = {}
    for row in records(raw / 'accepted.csv'):
        n, g, m = row['case'], row['family'], row['mesh']
        level = int(row['level'])
        if not re.fullmatch(r'N[0-9]+', g) or m not in ('c', 'f') or level not in (0, 1, 2):
            raise ValueError('Invalid accepted record')
        if n not in [g + s + str(level) + m for s in 'pm']:
            raise ValueError('Preparation key mismatch')
        sign = n[len(g)]
        pair = groups.setdefault(g, {}).setdefault(m, {})
        if sign in pair:
            raise ValueError('Duplicate sign ' + n)
        frames = read_early(n, raw)
        outcome = None
        if not early_only:
            outcome = observe(n, records(raw / (n + '_trace.csv')))
        pair[sign] = dict(name=n, level=level, frames=frames, outcome=outcome)
    if not groups:
        raise ValueError('No accepted cases')
    for family, group in groups.items():
        if set(group) != {'c', 'f'} or any(set(pair) != {'m', 'p'} for pair in group.values()):
            raise ValueError('Expected matched pairs on both meshes for ' + family)
        if len({arm['level'] for pair in group.values() for arm in pair.values()}) != 1:
            raise ValueError('Different pulse levels within a family')
        for pair in group.values():
            if pair['p']['frames'][0] != pair['m']['frames'][0]:
                raise ValueError('Different starting measurements within a pair')
    return groups


def build(raw=RAW, early_only=False):
    return template(collect(raw, early_only))


def template(groups):
    data = json.dumps(groups, allow_nan=False, ensure_ascii=True, separators=(',', ':'))
    return PAGE.replace('/*EMBED*/', data.replace('<', r'\u003c'))


PAGE = r"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data:">
<title>Directional weakening · Vortex field explorer</title>
<style>
:root{--ink:#102f40;--slate:#466171;--paper:#f3f6f5;--line:#d4e0df;--teal:#026d65;--orange:#ab431e;--blue:#345f9b;--sea:#e8f5f0}
*{box-sizing:border-box}
body{background:var(--paper);color:var(--ink);font:15px/1.5 system-ui,-apple-system,sans-serif;margin:0;font-variant-numeric:tabular-nums}
header{background:var(--ink);color:white;border-top:5px solid #6dd4bd}
main,footer,.title{max-width:1190px;margin:auto;padding:0 clamp(12px,3vw,40px)}
.title{padding-top:25px;padding-bottom:28px}
h1,h2,h3,p{margin:0}
h1,h2{font-family:Georgia,serif;font-weight:normal;line-height:1.14;letter-spacing:-.025em}
h1{font-size:clamp(30px,4.4vw,49px);margin:8px 0}
h2{font-size:clamp(25px,3vw,32px);margin:4px 0 8px}
h3{font-size:15px;line-height:1.25}
p{max-width:85ch;font-size:14px;color:var(--slate)}
header p{color:#e0efee;font-size:16px}
.bar,.inline,.field,.seg,.legend,.switches{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
.bar{justify-content:space-between}
.eyebrow,.label{font-size:11px;letter-spacing:.11em;text-transform:uppercase;font-weight:700;color:var(--teal)}
header .eyebrow{color:#9fe1d5}
section{background:white;border:1px solid var(--line);padding:clamp(14px,2vw,24px);border-radius:13px;margin-top:17px}
fieldset{border:0;margin:0;padding:0;min-width:0}
button,input,select{accent-color:var(--teal);cursor:pointer;font:inherit;color:var(--ink)}
select,button{background:white;border:1px solid #b6c9cc;border-radius:7px;font-size:14px;min-height:37px;padding:6px 12px;font-weight:600}
button:hover,select:hover{background:#f1f7f7}
button[aria-pressed=true]{background:var(--ink);color:white;border-color:var(--ink)}
:focus-visible{outline:3px solid #2a8bc6;outline-offset:2px}
.label{display:block;color:var(--slate);padding-bottom:6px}
.switches{align-items:flex-end;gap:13px 28px}
.seg{gap:4px}
.seg button{flex:1;white-space:nowrap}
#caseinfo{padding-top:13px;font-size:13px}
#family{min-width:95px}
.controls{display:flex;justify-content:space-between;align-items:flex-end;gap:10px 24px;flex-wrap:wrap}
#time button{min-width:45px}
.legend{font-size:13px;gap:7px 18px;color:var(--slate)}
.legend span,.key{display:flex;gap:7px;align-items:center}
.line{display:inline-block;width:23px;height:0;border-top:3px solid var(--ink)}
.line.dash{border-top:2px dashed #748691}
.cards{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:13px;margin-top:17px}
.card,.probe{padding:15px;border:1px solid var(--line);border-radius:9px;min-width:0}
.card{border-top:3px solid var(--color)}
.num{font-size:clamp(24px,3vw,31px);font-weight:650;line-height:1.2;letter-spacing:-.025em;color:var(--color)}
.reading{font-size:14px;font-weight:620}
.card .bar{margin:8px 0 4px}
small,.small{font-size:12px;color:var(--slate)}
svg{overflow:visible;display:block;width:100%;height:auto}
svg text{font-family:system-ui,sans-serif;font-variant-numeric:tabular-nums}
svg.click{cursor:crosshair}
#keycompare{font-size:13px;margin:14px 0 6px}
.context{background:var(--sea);color:#114b49;border-left:3px solid var(--teal);padding:10px 14px;font-size:14px;max-width:none;margin-top:14px}
.two{display:grid;grid-template-columns:minmax(235px,1fr) minmax(380px,1.83fr);gap:clamp(17px,3vw,38px);margin-top:17px;align-items:center}
.loop{max-width:380px;margin:auto;width:100%;text-align:center}
#loop{max-width:315px;margin:0 auto}
#scale{display:flex;align-items:center;gap:9px;justify-content:center;font-size:12px;font-weight:650;margin:3px 0}
#scale i{display:inline-block;background:linear-gradient(to right,#2a6c91,#73beba,#f1d88b,#b23720);height:9px;flex:1;border-radius:4px;max-width:180px}
.probe{padding:15px 20px}
#tracks svg{margin-top:4px}
#tracks{margin-top:12px}
.metric{display:flex;align-items:baseline;justify-content:space-between;font-weight:620;font-size:14px}
.metric+svg{background:#f7f9f9;margin-bottom:8px}
.metric output{font-weight:700}
.pin{color:var(--teal);white-space:nowrap}
.scrub{display:flex;align-items:center;gap:8px;flex-wrap:wrap;font-size:13px}
.scrub input{flex:1;min-width:80px;margin:0}
.scrub output{min-width:32px;font-weight:700}
#pinBtn{padding:4px 8px;font-size:12px;min-height:30px}
#pointinfo{margin:10px 0 0;max-width:none}
.focuskey{display:inline-block;background:#fae6c0;width:16px;height:11px;vertical-align:middle;margin-right:5px;border-radius:2px}
details{margin-top:14px;font-size:14px}
summary{cursor:pointer;color:var(--teal);font-weight:650}
details p{margin-top:9px}
#pairdetail{padding:10px 0}
#timelines{margin:27px 0 8px}
.row{display:grid;grid-template-columns:75px 1fr;gap:8px;align-items:center;margin:8px 0;font-size:13px;font-weight:650}
.track,.axis{position:relative;height:28px}
.axis{height:20px;font-weight:500;color:var(--slate);font-size:12px}
.track,.track span,.axis i{display:block}
.axis i,.track span,.track .tick{position:absolute;font-style:normal}
.axis i{transform:translateX(-50%);top:0;white-space:nowrap}
.track{cursor:crosshair;outline:1px solid #a4b4b8;outline-offset:1px}
.track span{top:0;height:100%;min-width:.7px}
.tick{top:-3px;bottom:-3px;border-left:2px solid var(--ink);pointer-events:none}
.tick.cut{border-left:2px dashed white;box-shadow:1px 0 0 #163648}
.swatch{width:17px;height:12px;border-radius:2px}
.separate{background:#8bcec0}
.joined{background:repeating-linear-gradient(132deg,#ad401e 0 5px,#ca5e3c 5px 8px)}
.unknown{background:repeating-linear-gradient(45deg,#e3e9ec 0 3px,#465e71 3px 5px)}
.open_multi{background:#355d9d}
#moment{margin:12px 0 15px;font-size:14px;color:var(--slate)}
#clock{padding:5px 0}
#when{min-width:48px}
.scroll{overflow-x:auto}
table{width:100%;border-collapse:collapse;font-size:14px;text-align:right}
td,th{padding:8px;border-bottom:1px solid var(--line);white-space:nowrap}
th{font-weight:600;color:var(--slate);font-size:12px}
th:first-child,td:first-child{text-align:left;padding-left:0}
.right{margin-left:auto}
#summary td:first-child{white-space:normal}
#summary tr:hover{background:var(--paper)}
#summary th{font-size:13px}
#summary td{width:31%}
#summary small{display:block}
.warning{background:#fff2e4;border-color:#bd5329;color:#863d13}
footer{padding-top:19px;padding-bottom:36px;font-size:13px;color:var(--slate)}
@media(max-width:880px){.cards{grid-template-columns:1fr}.card{display:grid;grid-template-columns:1fr 1.8fr;gap:14px;align-items:center}.two{grid-template-columns:1fr}.probe{padding:12px}.card svg{max-width:380px;margin:auto}.loop{max-width:310px}.card .bar{display:block}.reading{margin-top:4px}}
@media(max-width:520px){.card{display:block;padding:12px}.card .bar{display:flex}.switches{gap:12px}.switches label{flex:1}.seg button{font-size:13px;padding:6px 8px}#family{min-width:70px;width:100%}.row{grid-template-columns:49px 1fr;font-size:11px}.axis{font-size:11px}.scrub input{min-width:95px}#summary th,#summary td{font-size:12px;padding:8px 4px;white-space:normal}#summary td{width:29%}.legend{font-size:12px}#time{width:100%}.probe{padding:12px 9px}.two>.probe{min-width:0}}
@media print{body{background:white}section,.card,.track{break-inside:avoid}header,.track,.swatch,.focuskey,button,.seg{-webkit-print-color-adjust:exact;print-color-adjust:exact}.scroll{overflow:visible}.cards{display:grid;grid-template-columns:repeat(3,1fr)}.card{display:block}}
</style>
</head>
<body>
<header><div class="title">
<div class="eyebrow">Vortex dynamics &nbsp; / &nbsp; Synthetic Gross–Pitaevskii study</div>
<h1>Can a rising <i>J</i> conceal a weaker direction?</h1>
<p>Compare opposite phase pulses on the same starting field. Inspect the geometry through time 104, then reveal how long each loop stayed joined and whether it separated again.</p>
</div></header>
<main>
<noscript>Enable JavaScript to use this offline explorer.</noscript>
<section aria-label="Paired preparations">
<div class="switches">
<label><span class="label">Background</span><select id="family"></select></label>
<fieldset><legend class="label">Spatial grid</legend><div id="mesh" class="seg"></div></fieldset>
<fieldset><legend class="label">Pulse in focus</legend><div id="sign" class="seg"></div></fieldset>
<fieldset class="right"><legend class="label">Early measurement time</legend><div id="time" class="seg"></div></fieldset>
</div>
<p id="caseinfo"></p>
</section>
<section>
<div class="eyebrow">01 &nbsp; / &nbsp; Early measurements</div>
<h2>The arc nearest the open line</h2>
<p>Each value is the geometric mean over the 30 consecutive ring points closest on average to the open line. The arc can move between readings. Changes are relative to that pulse’s pre-intervention baseline at 88.</p>
<div id="keycompare" class="legend"></div>
<div class="cards" id="cards"></div>
<p class="context" id="context" aria-live="polite"></p>
<details><summary>Compare signed and absolute changes on both grids</summary>
<p id="contrastintro"></p>
<div class="scroll"><table id="contrast"></table></div>
<p>Signed change subtracts the time-88 reading from the selected reading. Total variation sums the absolute changes between readings. Reversals can leave a small signed difference despite considerable variation. These calculations use natural logs of the moving arc means, while the charts show percentages.</p>
<p id="direction"></p>
</details>
<details><summary>How to interpret the three readings</summary>
<p>The two rows of the field Jacobian describe the real and imaginary parts of the complex field near the vortex core. Their singular values are ordered σ₁ ≥ σ₂. The product J = σ₁σ₂ can increase even when the smaller scale σ₂ falls. The ratio A = σ₁/σ₂ describes imbalance. Larger A alone cannot tell us which scale changed. Their geometric means preserve the identity σ₂ = √(J/A).</p>
<p>Every point on the chart is a saved observation. Lines guide the eye. Each chart uses its own vertical range, shared by the two signs. Select a point or change the early time above to inspect the full ring.</p>
</details>
</section>
<section>
<div class="bar"><div class="eyebrow">02 &nbsp; / &nbsp; Spatial profile</div><strong class="pin" id="spatialtime"></strong></div>
<h2 id="profiletitle">Across the whole ring</h2>
<p>The left and right edges of each strip meet at the same seam. Use the point slider or select a location on a strip or the ring. Point numbers follow the sampled curve at this time. They can move relative to the fluid.</p>
<div class="two">
<div class="loop">
<div id="loop"></div>
<div id="scale"></div>
<p class="small">Imbalance A in a projection onto the y–z plane. The color range covers both pulses over all five times on this mesh.</p>
</div>
<div class="probe">
<div class="scrub"><label for="point">Ring point</label><input id="point" type="range" min="0" max="239" step="1"><output for="point" id="pointout"></output><button id="pinBtn">Arc center</button></div>
<div id="tracks"></div>
<p class="small"><span class="focuskey"></span>Nearest arc &nbsp; • &nbsp; Each strip has its own range across both pulses and all snapshots.</p>
<p id="pointinfo" class="small"></p>
</div>
</div>
</section>
<section>
<div class="eyebrow">03 &nbsp; / &nbsp; From 104 to 240</div>
<h2>Did the loop return?</h2>
<p>Connectivity was measured independently of the gradient scales. Time 180 ends the primary window. Additional observation through 240 helps distinguish a delayed return from an ongoing join.</p>
<details id="outcome"><summary id="show">Reveal both outcomes for this background and grid</summary>
<div id="pairdetail">
<div class="legend" id="legend"></div>
<div id="timelines"></div>
<div class="scrub" id="clock"><label for="late">Inspect time</label><input id="late" type="range" min="520" max="1200" step="1" value="900"><output for="late" id="when"></output></div>
<div id="moment" aria-live="polite"></div>
<div class="bar"><h3>Observed by the selected horizon</h3><div id="horizon" class="seg" role="group" aria-label="Outcome horizon"></div></div>
<table id="summary"></table>
<p id="wallnote" class="context"></p>
<details><summary>Inspect all intervals through 240</summary>
<div class="scroll"><table id="episodes"></table></div></details>
<details><summary>What qualifies as a return?</summary>
<p>The bars show raw component counts at 0.2 intervals on both grids. Each change divides the intervening time equally between the adjacent samples. Total joined time includes brief line-only intervals. An unresolved reading stays separate from either known state.</p>
<p>A confirmed join or return requires a direct change between a loop plus an open line and one open line. The change in open-line length must account for at least half the ring length, the gap must be at most two and wall clearance must exceed three. The new state must span at least one time unit.</p>
<p>Recurrence counts a confirmed new join after a confirmed return. Sustained recovery means any confirmed return that spans at least 20 units and reaches a gap of two or more for at least one unit. A later relapse can coexist with a recovery. Both outcomes apply only to verified joiners.</p>
<p>A dash indicates an inapplicable measurement. An unresolved event has insufficient evidence to classify the edge. The end of the observation window cannot establish permanence or the material identity of a returning loop.</p>
</details>
</div></details>
</section>
</main>
<footer id="foot"></footer>
<script>
'use strict';
const DATA=/*EMBED*/;
const $=id=>document.getElementById(id), n=240, ticks=[88,92,96,100,104], arms=['p','m'];
const labels={p:'Positive',m:'Negative'}, stateNames={separate:'Loop + line',joined:'Line only',open_multi:'Multiple lines',unknown:'Unresolved'};
const terms={J:'Product J',A:'Imbalance A',s1:'Larger scale σ₁',s2:'Smaller scale σ₂'};
const colors={J:'#006e63',A:'#ad411f',s1:'#61528b',s2:'#315c9a'};
const ui={family:Object.keys(DATA)[0],mesh:'c',sign:'p',time:4,point:0,horizon:180,pin:true};
const pair=()=>DATA[ui.family][ui.mesh], current=()=>pair()[ui.sign].frames[ui.time], other=()=>ui.sign==='p'?'m':'p';
const num=(x,p=1)=>x===''?'—':Number(x).toFixed(p);
const pct=x=>(Math.abs(x)<.005?'0.00':(x<0?'−':'+')+num(Math.abs(x),2))+'%';
const change=(a,b)=>100*(a/b-1);
const txt=(x,y,s,anchor='start',size=12,col='#466171')=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" fill="'+col+'" text-anchor="'+anchor+'">'+s+'</text>';
const line=(a,b,c,d,col='#d7e1e1',w=1)=>'<line x1="'+a+'" y1="'+b+'" x2="'+c+'" y2="'+d+'" stroke="'+col+'" stroke-width="'+w+'"/>';
const circle=(x,y,r,fill,stroke,w)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+w+'"/>';
const svg=(w,h,desc,inside)=>'<svg role="img" aria-label="'+desc+'" viewBox="0 0 '+w+' '+h+'" class="click">'+inside+'</svg>';
const dot=(x,y)=>circle(x,y,6.5,'white','#102f40',2.5)+circle(x,y,2.5,'#102f40','none',0);
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
function buttons(key,entries,handler){
 $(key).innerHTML=entries.map(([k,label])=>'<button type="button" data-value="'+k+'">'+label+'</button>').join('');
 for(const [i,btn] of [...$(key).children].entries()){
  btn.onclick=()=>{ui[key]=entries[i][0];select(key);handler()};
 }
 select(key);
}
function select(key){
 for(const b of $(key).children)b.setAttribute('aria-pressed',String(ui[key])===b.dataset.value);
}
function xy(e){
 const a=e.currentTarget;
 return new DOMPoint(e.clientX,e.clientY).matrixTransform(a.getScreenCTM().inverse());
}
function historyChart(metric){
 const f=k=>pair()[k].frames, values=k=>f(k).map(z=>change(z.mean[metric],f(k)[0].mean[metric]));
 const a=values(ui.sign),b=values(other()),lo=Math.min(...a,...b,0),hi=Math.max(...a,...b,0);
 const pad=Math.max((hi-lo)*.1,.03);
 const low=lo-pad,high=hi+pad, x=i=>56+60*i,y=v=>17+108*(high-v)/(high-low);
 const color=colors[metric], name=terms[metric], chosen=a[ui.time];
 let g='<rect x="'+(x(ui.time)-10)+'" y="10" width="20" height="120" fill="#eef4f4" rx="5"/>';
 for(const val of [high,0,low]){
   if(val!==0 && Math.abs(y(val)-y(0))<15)continue;
   g+=line(46,y(val),303,y(val),val===0?'#8faaa9':'#d7e1e1');
   g+=txt(42,y(val)+4,val===0?'0%':num(val,1)+'%','end',11);
 }
 for(let i=0;i<5;i++)g+=txt(x(i),145,ticks[i],'middle',12,i===ui.time?'#102f40':'#536b74');
 for(const [arr,col,dash] of [[b,'#73858d',true],[a,color,false]]){
   const pts=arr.map((v,i)=>x(i)+','+y(v)).join(' ');
   g+='<polyline stroke="'+col+'" stroke-width="'+(dash?1.9:2.5)+'" '+(dash?'stroke-dasharray="5 4"':'')+' fill="none" points="'+pts+'"/>';
   arr.forEach((v,i)=>{g+=circle(x(i),y(v),i===ui.time?4.8:3,dash?'white':col,dash?col:'white',dash?1.7:1.2)});
 }
 const stats='<div><h3>'+name+'</h3><div class="bar"><div class="num">'+pct(chosen)+'</div><span class="reading">'+num(current().mean[metric],5)+'</span></div><small>'+labels[other()]+' pulse &nbsp; '+pct(b[ui.time])+'</small></div>';
 const desc=name+' change on the selected arc from time 88, '+pct(chosen)+' at '+ticks[ui.time];
 return '<div class="card" style="--color:'+color+'">'+stats+svg(314,153,desc,g)+'</div>';
}
function contrast(){
 const delta=(m,k,f)=>{
   const z=DATA[ui.family][m][k].frames.slice(0,ui.time+1).map(v=>Math.log(v.mean[f]));
   const raw=z.at(-1)-z[0],variation=z.slice(1).reduce((total,v,i)=>total+Math.abs(v-z[i]),0);
   const show=x=>num(Math.abs(x)<.000005?0:x,5).replace('-','−');
   return [show(z.at(-1)),show(raw),show(variation)];
 };
 const each=[];
 for(const m of ['c','f']){
   for(const k of arms){
     each.push([m==='c'?'Primary':'Finer',labels[k],...delta(m,k,'J'),...delta(m,k,'A')]);
   }
 }
 $('contrastintro').textContent=ui.family+'  ·  From 88 through '+ticks[ui.time]+' on the nearest arc';
 $('contrast').innerHTML=table(['Grid','Pulse','ln J','Signed ln J','Variation ln J','ln A','Signed ln A','Variation ln A'],each);
 const leaders=['c','f'].map(m=>{
   const d=DATA[ui.family][m];
   const diff=d.p.frames[ui.time].mean.A-d.m.frames[ui.time].mean.A;
   return Math.abs(diff)<1e-12?'A is tied':diff>0?'positive pulse has higher A':'negative pulse has higher A';
 });
 $('direction').textContent='Primary grid · '+leaders[0]+'. Finer grid · '+leaders[1]+'. Ordering uses unrounded values. Tiny gaps may be numerically unresolved.';
}
function early(){
 contrast();
 const focus=pair()[ui.sign];
 $('caseinfo').textContent=focus.name+'  ·  Matched signs on both grids  ·  Target energy added at 88 per pulse  '+(.4/4**focus.level);
 $('keycompare').innerHTML='<span><i class="line"></i>'+labels[ui.sign]+' pulse in focus</span><span><i class="line dash"></i>'+labels[other()]+' pulse</span><strong>At time '+ticks[ui.time]+'</strong>';
 $('cards').innerHTML=['J','A','s2'].map(historyChart).join('');
 for(const chart of $('cards').querySelectorAll('svg')){
   chart.onclick=e=>{ui.time=clamp(Math.round((xy(e).x-56)/60),0,4);select('time');early()};
 }
 const a=current(), end=(a.start+29)%n;
 let msg='The nearest arc starts at point '+a.start+' and ends at '+end+(end<a.start?' across the seam. ':'. ');
 if(!ui.time)msg+='This is the common field immediately before the two pulses.';
 else{
   const now=a.mean,prior=focus.frames[ui.time-1].mean,base=focus.frames[0].mean;
   if(now.J>base.J && now.s2<base.s2)msg+='J is above its initial value while the smaller scale is still below its initial value.';
   else if(now.J>prior.J && now.s2<prior.s2)msg+='Since the previous reading J rose while the smaller scale fell.';
   else msg+='Since time '+ticks[ui.time-1]+', J changed by '+pct(change(now.J,prior.J))+' and σ₂ by '+pct(change(now.s2,prior.s2))+'.';
 }
 $('context').textContent=msg;
 $('spatialtime').textContent=labels[ui.sign]+' pulse  /  t = '+ticks[ui.time];
 probe();
}
function limits(metric){
 const values=arms.flatMap(k=>pair()[k].frames.flatMap(a=>a[metric]));
 const lo=Math.min(...values),hi=Math.max(...values);
 return [lo,Math.max(lo+1e-8,hi)]
}
const inArc=i=>(i-current().start+n)%n<30;
function ramp(x){
 const palette=[[42,108,145],[115,190,186],[241,216,139],[178,55,32]];
 const z=clamp(x,0,1)*3,i=Math.min(2,Math.floor(z));
 const rgb=palette[i].map((v,j)=>Math.round(v+(z-i)*(palette[i+1][j]-v)));
 return 'rgb('+rgb.join(',')+')';
}
function projection(){
 const a=current(),[lo,hi]=limits('A'),ys=a.xyz.map(x=>x[1]),zs=a.xyz.map(x=>x[2]);
 const yl=Math.min(...ys),yh=Math.max(...ys),zl=Math.min(...zs),zh=Math.max(...zs);
 const scale=239/Math.max(yh-yl,zh-zl);
 const pts=a.xyz.map(([x,y,z])=>[145+scale*(y-(yh+yl)/2),145-scale*(z-(zh+zl)/2)]);
 let g='';
 const seg=(i,col,w)=>line(...pts[i],...pts[(i+1)%n],col,w).replace('<line ','<line stroke-linecap="round" ');
 for(let i=0;i<n;i++)if(inArc(i)&&inArc((i+1)%n))g+=seg(i,'#fae6c0',26);
 for(let i=0;i<n;i++)g+=seg(i,ramp((a.A[i]-lo)/(hi-lo)),10);
 const j=ui.point;
 g+=dot(...pts[j])+txt(145,135,'Point '+j,'middle',15,'#102f40')+txt(145,155,'A = '+num(a.A[j],4),'middle',15,'#923615');
 g+=txt(145,173,inArc(j)?'On nearest arc':'Outside nearest arc','middle',11);
 g+=line(16,270,37,270,'#466171')+line(16,270,16,249,'#466171')+txt(40,274,'y')+txt(16,245,'z','middle');
 $('loop').innerHTML=svg(290,290,'Projection of the measured ring. Colors encode the ratio of gradient scales.',g);
 $('scale').innerHTML='<span>'+num(lo,3)+'</span><i></i><span>'+num(hi,3)+'</span>';
 $('loop').querySelector('svg').onclick=e=>{
   const p=xy(e),dist=pts.map(([x,y])=>(p.x-x)**2+(p.y-y)**2);
   setPoint(dist.indexOf(Math.min(...dist)));
 };
}
function profile(metric){
 const a=current(), [lo,hi]=limits(metric), series=a[metric],j=ui.point;
 const color=colors[metric], x=i=>66+438*i/n, y=v=>7+42*(hi-v)/(hi-lo);
 let g='';
 for(let i=0;i<n;i++){
   if(inArc(i))g+='<rect x="'+x(i)+'" width="'+(438/n+.1)+'" height="56" fill="#fae6c0"/>';
 }
 for(let k=0;k<=n;k+=60){
   g+=line(x(k),5,x(k),52);
   if(metric==='s2')g+=txt(x(k),70,k===240?'0':k,'middle',13);
 }
 const path=series.concat(series[0]).map((v,i)=>x(i)+','+y(v)).join(' ');
 g+=txt(56,14,num(hi,3),'end',13)+txt(56,50,num(lo,3),'end',13);
 g+='<polyline stroke="'+color+'" stroke-width="1.8" vector-effect="non-scaling-stroke" fill="none" points="'+path+'"/>';
 g+=line(x(j),1,x(j),55,'#102f40')+dot(x(j),y(series[j]));
 const label=terms[metric];
 return '<div class="metric" style="color:'+color+'"><span>'+label+'</span><output>'+num(series[j],5)+'</output></div>'+svg(520,metric==='s2'?79:57,label+' at each ring point',g);
}
function setPoint(i){ui.pin=false;ui.point=i;probe()}
function probe(){
 const frame=current();
 if(ui.pin)ui.point=(frame.start+15)%n;
 $('point').value=ui.point;$('pointout').textContent=ui.point;
 $('tracks').innerHTML=['J','A','s1','s2'].map(profile).join('');
 for(const strip of $('tracks').querySelectorAll('svg')){
  strip.onclick=e=>setPoint(clamp(Math.round((xy(e).x-66)*n/438),0,n)%n);
 }
 $('pointinfo').textContent='Point '+ui.point+'   ·   (x, y, z) = ('+frame.xyz[ui.point].map(v=>num(v,2)).join(', ')+')   ·   Gap to line '+num(frame.gap[ui.point],3);
 projection();
}
const position=t=>(t-104)*100/136;
const runTag=r=>stateNames[r.state]+' from '+num(r.start)+' to '+num(r.last);
function segments(k){
 const trace=pair()[k].outcome.runs;
 return trace.map(r=>{
  const a=r.start===104?104:r.start-.1;
  return '<span class="'+r.state+'" title="'+runTag(r)+'" style="left:'+position(a)+'%;width:'+r.mid_duration*100/136+'%"></span>';
 }).join('')+'<i class="tick cut" style="left:'+position(180)+'%"></i><i class="tick cursor"></i>';
}
function inspect(){
 const t=Number($('late').value)/5;
 $('when').textContent=num(t);
 for(const marker of $('timelines').querySelectorAll('.cursor'))marker.style.left=position(t)+'%';
 $('moment').textContent=arms.map(k=>{
  const r=pair()[k].outcome.runs.find(r=>r.start<=t && r.last>=t);
  return labels[k]+'   ·   '+stateNames[r.state];
 }).join('       /       ');
}
function table(titles,rows){
 return '<thead><tr>'+titles.map(e=>'<th scope="col">'+e+'</th>').join('')+'</tr></thead><tbody>'+rows.map(cells=>'<tr>'+cells.map(e=>'<td>'+e+'</td>').join('')+'</tr>').join('')+'</tbody>';
}
function result(r,k){
 if(k==='first')return r.join===''?'Unresolved':r.join===0?'No join':num(r.first);
 if(k==='joined')return num(r.joined);
 if(k==='min_wall')return num(r.min_wall,2);
 if(k==='end_state')return stateNames[r.end_state];
 if(r.join!==1)return '—';
 if(k==='duration')return r.duration===''?'Unresolved':num(r.duration)+(r.first_censored?'<small>Ongoing</small>':'');
 if(k==='first_return')return r.first_return!==''?num(r.first_return):r.first_censored?'None yet':'Unresolved';
 if(r[k]==='')return 'Unresolved';
 return r[k]===1?'Yes at '+num(r[k+'_t']):'No';
}
function outcomes(){
 const records=arms.map(k=>pair()[k].outcome[ui.horizon]);
 const items={first:'First join',joined:'Total joined time',duration:'First joined duration',first_return:'First direct return',recurrence:'Joined again',recovery:'Sustained recovery',end_state:'State at '+ui.horizon,min_wall:'Minimum loop clearance to wall'};
 $('summary').innerHTML=table(['Through '+ui.horizon,'Positive','Negative'],Object.entries(items).map(([k,title])=>[title,...records.map(r=>result(r,k))]));
 const issues=[];
 records.forEach((r,i)=>{
  const k=labels[arms[i]];
  if(r.wall)issues.push(k+' pulse triggered the boundary or multiple-line screen.');
  if(r.unknown>0)issues.push(k+' pulse has '+num(r.unknown)+' unresolved time units.');
 });
 $('wallnote').className=issues.length?'context warning':'context';
 $('wallnote').textContent=issues.join(' ') || 'Loop clearance exceeded three units whenever the loop was observed. This check cannot exclude influences from reflected waves.';
}
function timeline(){
 const ready=arms.every(k=>pair()[k].outcome);
 $('pairdetail').hidden=!ready;
 $('show').textContent=ready?'Reveal both outcomes for this background and grid':'Early measurements only. No outcomes loaded.';
 if(!ready){$('outcome').open=false;return}
 $('legend').innerHTML=Object.entries(stateNames).map(([s,v])=>'<span><i class="swatch '+s+'"></i>'+v+'</span>').join('');
 const ticks=[104,140,180,210,240].map(t=>'<i style="left:'+position(t)+'%;'+(t===104?'transform:none':t===240?'transform:translateX(-100%)':'')+'">'+(t===180?'180 · primary':t)+'</i>').join('');
 $('timelines').innerHTML='<div class="row"><span>Time</span><div class="axis">'+ticks+'</div></div>'+arms.map(k=>'<div class="row"><span>'+labels[k]+'</span><div class="track">'+segments(k)+'</div></div>').join('');
 for(const el of $('timelines').querySelectorAll('.track'))el.onclick=e=>{
  const rect=el.getBoundingClientRect();$('late').value=Math.round(520+680*(e.clientX-rect.left)/rect.width);inspect()
 };
 $('episodes').innerHTML=table(['Pulse','Measured state','First sample','Last sample','Time in block','Entry verified'],arms.flatMap(k=>pair()[k].outcome.runs.map(r=>[labels[k],stateNames[r.state],num(r.start),num(r.last),num(r.mid_duration),!r.sequence?'—':r.confirmed?'Yes':'No'])));
 inspect();outcomes();
}
function refresh(){
 $('outcome').open=false;
 ui.pin=true;early();timeline();
}
$('family').innerHTML=Object.keys(DATA).map(f=>'<option>'+f+'</option>').join('');
$('family').onchange=e=>{ui.family=e.target.value;refresh()};
buttons('mesh',[['c','Primary · 5/7'],['f','Finer · 0.625']],refresh);
buttons('sign',[['p','+ Positive'],['m','− Negative']],early);
buttons('time',ticks.map((t,i)=>[i,t]),early);
buttons('horizon',[[180,'180'],[240,'240']],outcomes);
$('pinBtn').onclick=()=>{ui.pin=true;probe()};
$('point').oninput=()=>setPoint(Number($('point').value));
$('late').oninput=inspect;
$('foot').textContent=Object.keys(DATA).length+' matched backgrounds  /  Each mesh repeats the same preparation. All times and distances are dimensionless. The curves describe synthetic fields and cannot establish a mechanism in a magnetic material.';
refresh();
</script></body></html>"""


def smoke(html):
    """Run the offline Node mock document test. No rendering engine is invoked."""
    import subprocess
    subprocess.run(['node', str(Path(__file__).with_name('check_explore.js'))],
                   input=html.encode('utf-8'), check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--early-only', action='store_true')
    parser.add_argument('--smoke', action='store_true')
    options = parser.parse_args()
    rendered = build(early_only=options.early_only)
    if options.smoke:
        smoke(rendered)
    options.output.write_text(rendered, encoding='utf-8')
