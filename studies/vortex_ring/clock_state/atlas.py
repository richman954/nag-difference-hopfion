"""Render an offline interactive clock versus state study from results/cases.csv."""
import argparse
import csv
import json
import math
from pathlib import Path

COLUMNS = """key case family mesh axial0 t lead panel gap closing logJ variation_logJ
variation_curvature gradnet arrival natural join shift verdict effect clock B field
signed variation both warn work""".split()
MODELS = ('clock', 'B', 'field', 'signed', 'variation', 'both')
EXTRA = ['join_span','confirmed_before','pilot','travel','timeB','timeboth','long_variation_curvature','long_variation_logJ','long_excess_logJ','long_excess_curvature','signed_logJ','signed_curvature','curvature','center_distance','clearance','speed','radius','point_gap','logsv']
TEXT = {'key','case','family','mesh','panel','verdict','effect'}
NULL = {'','na','nan','none','unresolved','unknown','n/a'}


def records(path):
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        missing = set(COLUMNS).difference(reader.fieldnames or ())
        if missing:
            raise ValueError('Missing columns ' + ', '.join(sorted(missing)))
        rows = []
        for r in reader:
            row = {}
            for name in COLUMNS + [k for k in EXTRA if k in reader.fieldnames]:
                val = r[name].strip()
                if name in TEXT:
                    row[name] = val
                elif val.lower() in NULL:
                    row[name] = None
                else:
                    x = float(val)
                    if not math.isfinite(x):
                        raise ValueError((r['key'], name))
                    row[name] = int(x) if x.is_integer() else x
            if row['panel'] not in {'balanced','extra','refinement'}:
                raise ValueError(row['panel'])
            if row['effect'] not in {'harm','help','neutral','unresolved'}:
                raise ValueError(row['effect'])
            for m in MODELS:
                if row[m] is None or not 0 <= row[m] <= 1:
                    raise ValueError((row['key'], m, row[m]))
            if row['warn'] not in {0,1}:
                raise ValueError((row['key'], 'warn'))
            rows.append(row)
    cells = set((r['panel'], r['case'], r['axial0'], r['t'], r['lead']) for r in rows)
    if (not rows or len(cells) != len(rows)
            or len(set(r['key'] for r in rows)) != len(rows)
            or not any(r['panel'] == 'balanced' for r in rows)):
        raise ValueError('Expected distinct pulse trials and a nonempty balanced panel')
    return rows


def build(folder):
    data = json.dumps(records(folder / 'cases.csv'), ensure_ascii=True, allow_nan=False,
                      separators=(',', ':')).replace('<', r'\u003c')
    return PAGE.replace('/*RECORDS*/', data)


PAGE = r'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Clock or state? • Vortex response atlas</title>
<style>
:root{--ink:#102e3d;--muted:#475e69;--green:#086762;--paper:#faf9f5;--line:#ced9d8;--soft:#edf3f1;--warn:#8d331e}
*{box-sizing:border-box}
body{background:var(--paper);color:var(--ink);font:15px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif;margin:0;font-variant-numeric:tabular-nums}
main,header>div,footer{width:min(calc(100% - 50px),1220px);margin:auto}
header{background:#112f3d;color:#f0f6f5;border-bottom:4px solid #6cc0ac}
header>div{padding:24px 0 26px;position:relative}
.label,th,.inked,.metric b{font-size:11px;letter-spacing:.09em;font-weight:700;text-transform:uppercase}
.label{display:flex;gap:10px;align-items:center;color:#b8e1d5}
.label svg{flex-shrink:0}
h1,h2,h3,p{margin:0}h1,h2{font-family:Georgia,"Times New Roman",serif;font-weight:400;letter-spacing:-.025em;line-height:1.13}
h1{font-size:clamp(32px,4.6vw,55px);margin:13px 0 9px}
header p{color:#e4efee;line-height:1.5;max-width:790px}
h2{font-size:clamp(23px,2.7vw,31px)}
h3{font-size:16px}
a{color:var(--green)}
button,select{font:inherit;color:inherit;cursor:pointer;touch-action:manipulation}
button:focus-visible,a:focus-visible,select:focus-visible,summary:focus-visible{outline:3px solid #85610f;outline-offset:3px}
button{background:transparent;border:0;border-radius:6px;font-size:13px;font-weight:600;padding:8px 12px}
button:not(.cell):hover{background:#e2ece9}button[hidden]{display:none}
button:disabled{cursor:default;opacity:.5}
.tools,.tabs,.segments,.flex,.legend,.ruler,.modelselect{display:flex;flex-wrap:wrap;gap:10px;align-items:center}
.flex,.tools{justify-content:space-between}
.tools{padding:18px 0 12px}
.tabs,.segments{background:#e4ece9;gap:2px;padding:4px;border-radius:9px}
.tabs button[aria-pressed=true],.segments button[aria-pressed=true]{color:white;background:#165060}
.muted,.intro,.caption,small,footer{color:var(--muted)}
.caption,small,footer{font-size:13px}
.intro{font-size:14px;max-width:840px;margin-top:6px}
.metrics{margin-top:15px;display:grid;grid-template-columns:repeat(4,1fr);gap:1px;overflow:hidden;background:var(--line);border:1px solid var(--line);border-radius:11px}
.metric{background:white;padding:13px 17px}
.metric span{font-size:28px;letter-spacing:-.04em;display:block;font-weight:650;line-height:1.26}
.metric b,.inked,th{color:var(--muted)}
.metric .harmtext{color:var(--warn)}
.metric .oktext{color:var(--green)}
.layout{display:grid;grid-template-columns:minmax(0,1.83fr) minmax(340px,1fr);gap:17px;margin-top:17px;align-items:start}
.panel{background:white;border:1px solid var(--line);border-radius:12px;padding:20px;min-width:0}
.panel+section{margin-top:18px}
.head{margin-bottom:12px}
.segments button{font-size:12px;padding:7px 10px}
.legend{font-size:12px;line-height:1.3;color:#324d5a;column-gap:14px;margin:14px 0 17px}
.legend span{display:inline-flex;align-items:center;gap:5px}
.dot{width:13px;height:13px;display:inline-block;border:1px solid #102e3d24;border-radius:3px}
.hit,.help{background-color:#d7efe5;color:#075349}
.rebound{background-color:#17746a;color:white}
.harm,.miss{background-color:#ab4229;color:white}
.alarm{background-color:#f8e1ae;color:#613d0f}
.neutral,.clear{background-color:#e9eef2;color:#365261}
.open{background:repeating-linear-gradient(135deg,#f0efeb 0,#f0efeb 5px,#e3e1d9 6px,#f0efeb 7px);color:#534f49}
.scroll{overflow-x:auto;max-width:100%;padding:4px 3px 7px}
.map{display:grid;gap:4px 5px;align-items:stretch;font-size:12px}
.map span{display:flex;align-items:center;justify-content:center}
.map .left{justify-content:flex-start;font-weight:600}
.map .group{font-size:13px;grid-column:span var(--leads,2);border-bottom:1px solid var(--line);padding:0 0 5px}
.map .pos{font-weight:600;color:var(--muted);padding-bottom:2px}
.map .pair{font-size:13px;font-weight:700;background:var(--soft);border-radius:5px}
.map .family{border-top:1px solid #dde3e2;margin:3px 0 1px;grid-column:1/-1}
.cell{display:flex;flex-direction:column;justify-content:center;align-items:center;font-size:14px;font-weight:700;padding:7px 1px;line-height:1.2;min-height:49px;position:relative}
.cell:hover{filter:brightness(.94);outline:2px solid #7d9a9b}
.cell[aria-pressed=true]{outline:2px solid var(--ink);outline-offset:0;box-shadow:inset 0 0 0 2px white}
.cell em{font-size:10px;letter-spacing:.01em;opacity:.94;font-style:normal;margin-top:3px;font-weight:500}
.cell.marked:before{content:"";position:absolute;top:3px;left:3px;clip-path:polygon(0 0,100% 0,0 100%);width:10px;height:10px;background:#f1a237}
.cell.inactive{color:#7d9198;font-weight:400}
#detail{border-top:4px solid #267a74;scroll-margin-top:12px}
.inked{color:var(--green)}
#detail h2{margin:6px 0;font-size:25px}
#detail h3{margin-top:18px}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:right;padding:8px 7px;vertical-align:middle;border-bottom:1px solid #e1e8e7}
th{text-transform:none;letter-spacing:.012em;font-size:12px;background:var(--soft)}
td:first-child,th:first-child{text-align:left}
#detail td,#detail th{padding:6px 4px}
#detail .current{background:#e6f1ee;font-weight:650}
#detail td.current{border-bottom-color:#c6d9d4}
#detail p,.panel>p.caption{margin:9px 0 0}
#detail table{margin-top:10px}
#detail .pin{border:1px solid #98b1b2;color:#154c56;padding:5px 8px}
.flag{display:inline-block;border-radius:5px;font-size:12px;font-weight:650;padding:3px 6px}
.modelselect{font-size:13px;justify-content:flex-end}
select{background:white;border:1px solid var(--line);padding:8px 10px;border-radius:6px;max-width:100%}
#scores table{min-width:640px}
#scores{margin:17px 0}
#scores button{font-size:13px;text-align:left;padding:4px 0;text-decoration:underline;text-decoration-color:#819f9e;text-underline-offset:3px}
#scores tr.active td{background:#e6f2ed}
#scores td:nth-last-child(3){width:22%}
.track{background:#e4ebe9;border-radius:3px;overflow:hidden;min-width:80px;height:11px}
.track i{display:block;height:100%;background:#34787b}
.active .track i{background:#115260}
#scores p{margin-top:9px}
.mobile{display:none}
details{padding:11px 0 14px;border-top:1px solid var(--line);margin:10px 0}
summary{font-weight:650;color:var(--green);cursor:pointer}
details p{margin:8px 0;font-size:14px}
footer{padding:2px 0 30px}
.dim{color:#70878d}
noscript{display:block;padding:24px;color:var(--warn)}
@media(max-width:1020px){
 .layout{grid-template-columns:1fr}.mobile{display:inline}
 #detail>.subgrid{display:grid;grid-template-columns:1fr 1fr;gap:19px}
}
@media(max-width:680px){
 main,header>div,footer{width:calc(100% - 24px)}
 header>div{padding:17px 0 20px}header p,body{font-size:14px}.label{font-size:10px}
 .metrics{grid-template-columns:repeat(2,1fr)}.metric{padding:10px}.metric span{font-size:24px}
 .metric b{font-size:10px}.tools{align-items:stretch;gap:9px}
 .tabs{width:100%}.tabs button{flex:1;padding:8px 3px;font-size:12px;white-space:nowrap}
 .modelselect{width:100%;justify-content:space-between}
 .panel{padding:13px 10px}
 #detail>.subgrid{display:block}
 .map{gap:4px 3px;font-size:11px}.map .group{font-size:12px}
 .cell{font-size:12px;min-height:45px}.cell em{font-size:9px}
 .map .pair{font-size:11px}
 .legend{font-size:11px;column-gap:9px}
}
@media print{body{background:white}header{background:white;color:var(--ink)}header p,.label{color:var(--muted)}
 .layout{display:block}#detail,#scores{break-before:page}.tools,.segments,.pin,.mobile{display:none}*{print-color-adjust:exact}.scroll{overflow:visible}}
</style>
</head>
<body>
<header><div>
<div class="label"><svg width="38" height="22" viewBox="0 0 38 22" fill="none" stroke="currentColor" stroke-width="1.8" aria-hidden="true"><ellipse cx="14" cy="11" rx="13" ry="7" transform="rotate(-22 14 11)"/><path d="M16 1C17 11 32 9 36 21"/></svg>Vortex dynamics &nbsp; / &nbsp; Synthetic experiment</div>
<h1>Clock or physical state?</h1>
<p>Explore how pulses of equal energy change the first reconnection of a vortex ring and a line. Compare launch times, starting separations and the distance from the pulse to the ring.</p>
</div></header>
<main id="top">
<noscript>Enable JavaScript to use the interactive comparisons. The recorded observations are in results/cases.csv.</noscript>
<div class="tools">
<nav class="tabs" aria-label="Study panel">
<button data-panel="balanced" aria-pressed="true">Primary grid</button>
<button data-panel="refinement" aria-pressed="false">Finer grid</button>
<button data-panel="extra" aria-pressed="false">Additional</button>
</nav>
<label class="modelselect">Warning model <select id="model"></select></label>
</div>
<p id="description" class="caption"></p>
<div class="metrics" id="metrics" aria-live="polite"></div>
<div class="layout">
<section class="panel" id="matrix">
<div class="flex head"><h2>Paired pulse trials</h2>
<div class="segments" role="group" aria-label="Map display">
<button data-mode="shift" aria-pressed="true">Join shift</button><button data-mode="risk" aria-pressed="false">Warnings</button><button data-mode="lag" aria-pressed="false">Detection lag</button>
</div></div>
<p class="intro" id="hint"></p>
<div id="legend" class="legend"></div>
<div class="scroll" role="region" tabindex="0" aria-label="Pulse responses by initial axial separation, time and distance"><div id="map" class="map"></div></div>
<p class="caption">Each column pair shares a launch time. The numbers below the time give the pulse center’s axial lead. Select a cell to compare the two leads. <a href="#detail">Inspect selection ↓</a></p>
<p class="caption">Pin a trial and select a second cell to compare histories. A pin remains available across grids.</p>
</section>
<aside class="panel" id="detail" aria-label="Pulse comparison" aria-live="polite"></aside>
</div>
<section id="scores" class="panel">
<div class="flex"><h2>What did the warnings cost?</h2><a href="#top">Back to map ↑</a></div>
<p class="intro" id="scoreNote"></p>
<div class="scroll" role="region" tabindex="0" aria-label="Warning scores"><table><thead><tr><th>Choose model</th><th>Warned</th><th>Harm caught</th><th>Missed</th><th>False alarms</th><th colspan="2">Penalty &nbsp; · &nbsp; lower is better</th><th>Mean</th></tr></thead><tbody id="scoreTable"></tbody></table></div>
<p class="caption">The learned models use only earlier experiments for training. B uses present geometry, velocity and placement. Field adds current core and surrounding field readings to B. The two reference policies always issue a warning or never do. The penalty is a count across scored pulses. The mean is the average penalty per scored pulse, calculated within each background and then averaged across backgrounds. Trials from the same background share their initial field and do not count as independent replications.</p>
</section>
<details><summary>Reading the measurements and limits</summary>
<p><b>Setup.</b> Each launch starts from a fresh copy of the unforced field. Receiver distance measures the straight line from the pulse center to the fixed observer at launch. Core clearance measures the gap between the pulse edge and the nearest sampled core. Initial axial separation in the balanced panel is 8.8 or 9.8. Phase pulses add 35 units of energy using a radius of 7.5. Their centers are <span id="distances"></span> units ahead along the axis. The nearer lead was increased from the planned 9.5 to maintain clearance from both cores. All quantities are dimensionless.</p>
<p><b>Outcome.</b> A verified join requires at least one time unit of joined topology. The first span is the time between the first and last joined samples in that episode. Both P2ar launches at 112 become unresolved under a stricter two-unit persistence check. All scores here use the primary rule. A first join may be followed by separation. An intact rebound is a finite-window classification through time 180. A new join after pulsing a rebounding reference or a join accelerated by at least two units counts as harm. A delay of at least two units or a rebound after a reference join counts as help. Smaller shifts and two intact rebounds count as neutral. A dash means missing or inapplicable.</p>
<p><b>Reading the field.</b> Each reading uses the 30 consecutive locations with the smallest mean gap among 240 locations around the ring. J measures the size of the cross product of the real and imaginary field gradients at the core. Variation adds the absolute changes over eight units unless otherwise marked. Excess variation subtracts the magnitude of the net change from total variation. Differences can include movement of the measured region.</p>
<p><b>Receiver.</b> The detection lag is the time until the first of two successive integer observations with RMS density difference of at least 0.01 in a fixed sphere by the original target, compared with the unforced field. The search lasts 16 time units. This reading depends on the threshold and does not measure propagation speed. The pre-event flag requires the second reading to precede either branch’s first observed contact. The forecast excludes all post-launch observations.</p>
<p><b>Scope.</b> These synthetic Gross–Pitaevskii runs compare partial measurements of the field. Even a gain from history could reflect missing information about the present state. The study does not establish memory in the full dynamics or a magnetic hopfion mechanism.</p>
</details>
</main><footer>Local study viewer &nbsp; / &nbsp; All observations are embedded. No connection is needed.</footer>
<script>
'use strict';
const rows=/*RECORDS*/;
const el=id=>document.getElementById(id);
const esc=x=>String(x).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const menu={pilot:'Pilot timing rule',clock:'Clock',travel:'Clock + placement',B:'B · Geometry, velocity and placement',field:'B + current field',signed:'Field + signed change',variation:'Field + total variation',both:'Field + both changes',timeB:'Clock + B',timeboth:'Clock + full model'};
const labels=Object.fromEntries(Object.entries(menu).filter(([m])=>rows.every(r=>Number.isFinite(r[m]))));
const names={balanced:'Primary grid',refinement:'Finer grid',extra:'Additional observations'};
const about={balanced:'Eight starting configurations in four independently seeded backgrounds. Each geometry has three launch times and two pulse distances.',
refinement:'P1 repeats the planned launches. The P2a, M311 and M411 checks were added after finding interesting primary-grid outcomes. Pin a cell and switch grids to compare.',
extra:'Each M state at 104 is paired with the corresponding P state ending in a at 96 on the primary grid. Pin a trial and switch panels. The M launches at 96 were added later.'};
const none='—';
const fmt=(v,n=1,sign=false)=>v===null||!Number.isFinite(v)?none:(sign&&v>0?'+':'')+v.toFixed(n).replace('-','−');
const pct=v=>v===null?none:(100*v).toFixed(1)+'%';
const distinct=a=>[...new Set(a)];
const ascending=(a,b)=>a-b;
const leadNames=distinct(rows.map(r=>r.lead)).sort(ascending);
el('distances').textContent=leadNames.join(' or ');
let panel='balanced',mode='shift',model='both',pinned=null,pick=null,active=[];
const cellName=r=>r.case+' / '+r.axial0+' / '+r.t+' / '+r.lead;
const qualified=r=>r.effect!=='unresolved';
const call=(r,m)=>m==='always'?true:m==='never'?false:m==='both'?r.warn===1:r[m]>=.2;
function status(r,m){
 if(!qualified(r))return 'open';
 return r.effect==='harm'?(call(r,m)?'hit':'miss'):(call(r,m)?'alarm':'clear');
}
function outcome(r){
 if(!qualified(r))return 'open';
 if(r.verdict==='no_gap'&&r.effect==='help')return 'rebound';
 return r.effect;
}
const caption={open:'Unresolved',hit:'Caught',miss:'Missed',alarm:'False alarm',clear:'Correct silence',help:'Delayed',neutral:'Neutral',harm:'Harm',rebound:'Rebound'};
function count(a,m){
 const n={open:0,hit:0,miss:0,alarm:0,clear:0};
 for(const r of a)n[status(r,m)]++;
 n.cost=4*n.miss+n.alarm;n.scored=a.length-n.open;
 return n;
}
function writeMetrics(){
 const n=count(active,model);
 const card=(name,value,cls,desc)=>'<div class="metric"><b>'+name+'</b><span class="'+cls+'">'+value+'</span><small>'+desc+'</small></div>';
 el('metrics').innerHTML=card('Scored pulses',n.scored+' / '+active.length,'',n.open+' unresolved')+
 card('Harm caught',n.hit+' / '+(n.hit+n.miss),'oktext',n.miss+' missed')+
 card('False warnings',n.alarm,'harmtext','1 point each')+
 card('Total penalty',n.cost,'','4 points per missed harm');
}
function entry(r){
 if(mode==='lag'){
  if(r.arrival===null)return ['open',none,'No signal','No lag recorded'];
  const t=r.arrival;
  return ['lag',String(t),'units','Detection lag '+t];
 }
 if(mode==='risk'){
   const k=status(r,model);
   return [k,model==='pilot'?(call(r,model)?'Warn':'Silent'):pct(r[model]),k==='open'?'Unscored':caption[k],caption[k]+' with score '+pct(r[model])];
 }
 const k=outcome(r);
 let v=fmt(r.shift,1,true);
 if(r.shift===null)v=k==='open'?'?':k==='rebound'?'Intact':k==='harm'?'New join':'Intact';
 return [k,v,caption[k],caption[k]+' '+v];
}
const shade=t=>'hsl(192 48% '+(95-54*Math.min(t/16,1))+'%)';
function legend(){
 const hint={shift:'Time shift equals pulsed minus unforced join time. Positive values mean later reconnection. A rebound has no finite shift.',
 risk:model==='pilot'?'The pilot rule warns from launch time 104. This rule produces an action without estimating a probability.':'Each cell shows the selected model’s harm score. A warning starts at 20%. A missed harm costs four times one false warning.',
 lag:'Time from launch to a detectable density change near the ring. A darker cell indicates a longer wait.'};
 const groups=mode==='shift'?['rebound','help','neutral','harm','open']:['hit','miss','alarm','clear','open'];
 el('hint').textContent=hint[mode];
 el('legend').innerHTML=mode==='lag'?[0,4,8,12,16].map(t=>'<span><i class="dot" style="background:'+shade(t)+'"></i>'+t+'</span>').join('')+'<span>time units</span>':
 groups.map(k=>'<span><i class="dot '+k+'"></i>'+caption[k]+'</span>').join('');
}
function map(){
 const families=distinct(active.map(r=>r.family)).sort();
 const times=distinct(active.map(r=>r.t)).sort(ascending);
 const block=el('map');
 block.style.setProperty('--leads',String(leadNames.length));
 block.style.gridTemplateColumns='53px 51px repeat('+times.length*leadNames.length+',minmax(60px,1fr))';
 block.style.minWidth=(110+times.length*leadNames.length*65)+'px';
 let grid='<span class="left">Case</span><span>Start</span>'+times.map(t=>'<span class="group">t = '+t+'</span>').join('');
 grid+='<span></span><span class="pos">Axial</span>'+times.map(t=>leadNames.map(x=>'<span class="pos">'+x+'</span>').join('')).join('');
 for(const f of families){
   const family=active.filter(x=>x.family===f);
   const axis=distinct(family.map(r=>r.case)).sort();
   if(f!==families[0])grid+='<span class="family"></span>';
   for(const a of axis){
    const chosen=family.find(z=>z.case===a);
    grid+='<span class="pair">'+esc(a)+'</span><span>'+fmt(chosen.axial0,chosen.panel==='extra'?3:1)+'</span>';
    for(const t of times)for(const lead of leadNames){
     const r=family.find(z=>z.case===a&&z.t===t&&z.lead===lead);
     if(!r){grid+='<span class="cell inactive">—</span>';continue;}
     const [k,v,detail,full]=entry(r);
     const style=k==='lag'?' style="background:'+shade(r.arrival)+';color:'+(r.arrival>11?'white':'#102e3d')+'"':'';
     grid+='<button class="cell '+k+'" data-i="'+rows.indexOf(r)+'" aria-pressed="'+(r===pick)+'" aria-label="'+esc(cellName(r)+' '+full)+'"'+style+'>'+esc(v)+'<em>'+detail+'</em></button>';
    }
   }
 }
 block.innerHTML=grid;
 block.querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>choose(rows[Number(b.dataset.i)],true)));
}
function choose(r,manual=false){
 pick=r;
 el('map').querySelectorAll('button').forEach(b=>{
   const m=rows[Number(b.dataset.i)];
   b.setAttribute('aria-pressed',String(m===pick));b.classList.toggle('marked',m===pinned);
 });
 const pair=active.filter(x=>x.case===r.case&&x.t===r.t).sort((a,b)=>a.lead-b.lead);
 const item=(x,tag,s)=>'<'+tag+(r===x?' class="current"':'')+'>'+s+'</'+tag+'>';
 function compare(list,heading,cols){
   let s='<table><thead><tr><th>'+heading+'</th>'+list.map(x=>item(x,'th',cols(x))).join('')+'</tr></thead><tbody>';
   return {add:(name,fn)=>{s+='<tr><td>'+name+'</td>'+list.map(x=>item(x,'td',fn(x))).join('')+'</tr>'},html:()=>s+'</tbody></table>'};
 }
 const lead=compare(pair,'Pulse lead',x=>x.lead);
 if(pair.some(x=>Number.isFinite(x.center_distance)))lead.add('Receiver distance',x=>fmt(x.center_distance,2));
 if(pair.some(x=>Number.isFinite(x.clearance)))lead.add('Core clearance',x=>fmt(x.clearance,2));
 lead.add('Free join',x=>x.natural===null&&qualified(x)?'Intact':fmt(x.natural));
 lead.add('Pulsed join',x=>x.verdict==='no_gap'?'Intact':x.verdict==='unresolved'?'Unclear':fmt(x.join));
 lead.add('Shift',x=>fmt(x.shift,1,true));
 lead.add('First join span',x=>fmt(x.join_span));
 lead.add('Response',x=>'<span class="flag '+outcome(x)+'">'+caption[outcome(x)]+'</span>');
 lead.add('Detection lag',x=>fmt(x.arrival,0));
 lead.add('Before both events',x=>x.confirmed_before?'Yes':'No');
 if(model!=='pilot')lead.add('Harm score',x=>pct(x[model]));
 lead.add('Warning',x=>call(x,model)?'Yes':'No');
 lead.add('Assessment',x=>'<span class="flag '+status(x,model)+'">'+caption[status(x,model)]+'</span>');
 const use=pinned&&pinned!==r?[r,pinned]:[r];
 const state=compare(use,'Before launch',x=>x===r?'Selected':'Pinned');
 for(const [col,name,d] of [['t','Time',0],['axial0','Initial axial gap',3],['gap','Mean gap',3],['point_gap','Minimum gap',3],['radius','Radius',3],['speed','Speed',4],['closing','Closing speed',4],['logJ','Mean log J',4],['logsv','Mean log σₘᵢₙ',4],['curvature','Curvature',5],['signed_logJ','Log J change',4],['variation_logJ','Log J variation',4],['signed_curvature','Curvature change',5],['variation_curvature','Curvature variation',5],['gradnet','Radial gradient',6]]){
   if(use.some(x=>Number.isFinite(x[col])))state.add(name,x=>fmt(x[col],d));
 }
 if(use.length===2){
   for(const [col,name,d] of [['long_variation_logJ','Log J variation · 16',4],['long_excess_logJ','Log J excess · 16',4],['long_variation_curvature','Curv. variation · 16',5],['long_excess_curvature','Curv. excess · 16',5]]){
      if(use.some(x=>Number.isFinite(x[col])))state.add(name,x=>fmt(x[col],d));
   }
   state.add('First join shift',x=>fmt(x.shift,1,true));
   if(model!=='pilot')state.add('Harm score',x=>pct(x[model]));
 }
 const pinLabel=!pinned?'Pin trial':pinned===r?'Unpin trial':'Replace pin';
 const pinNote=pinned?'<p class="caption">Pinned · '+esc(names[pinned.panel])+' · '+esc(cellName(pinned))+'</p>':'';
 el('detail').innerHTML='<div class="flex"><span class="inked">Selected pulse</span><button id="pin" class="pin">'+pinLabel+'</button>'+(pinned&&pinned!==r?'<button id="clear" class="pin">Clear</button>':'')+'</div>'+
 '<h2>'+esc(r.case)+' &nbsp;·&nbsp; t = '+r.t+'</h2><p class="caption">Axial start '+r.axial0+' &nbsp; / &nbsp; lead '+r.lead+' &nbsp; / &nbsp; work '+fmt(r.work,1)+'</p>'+
 '<div class="subgrid"><div>'+lead.html()+'<p class="caption">'+esc(labels[model])+(model==='pilot'?' &nbsp; / &nbsp; warn from 104':' &nbsp; / &nbsp; warning at 20%')+'</p></div><div>'+state.html()+pinNote+'</div></div>'+
 '<p class="caption">The selected arc can move between observations. Pins allow a visual comparison only.</p><p class="mobile"><a href="#matrix">Return to map ↑</a></p>';
 el('pin').addEventListener('click',()=>{pinned=pinned===r?null:r;choose(r);el('pin').focus()});
 if(pinned&&pinned!==r)el('clear').addEventListener('click',()=>{pinned=null;choose(r);el('pin').focus()});
 if(manual&&window.matchMedia('(max-width:1020px)').matches)el('detail').scrollIntoView({block:'start'});
}
function scores(){
 const all={...labels,always:'Always warn',never:'Never warn'};
 const stats=Object.keys(all).map(m=>[m,count(active,m)]);
 const max=Math.max(1,...stats.map(s=>s[1].cost));
 el('scoreNote').textContent='One missed harm costs 4 points. A warning on any other resolved outcome costs 1. The table uses '+names[panel].toLowerCase()+' observations and omits unresolved cases.';
 el('scoreTable').innerHTML=stats.map(([m,v])=>{
   const parts=distinct(active.map(r=>r.family)).map(f=>count(active.filter(r=>r.family===f),m)).filter(n=>n.scored>0);
   const avg=parts.length?parts.reduce((s,n)=>s+n.cost/n.scored,0)/parts.length:null;
   const name=labels[m]?'<button data-model="'+m+'">'+esc(all[m])+'</button>':esc(all[m]);
   return '<tr'+(model===m?' class="active"':'')+'><td>'+name+'</td><td>'+(v.hit+v.alarm)+'</td><td>'+v.hit+' / '+(v.hit+v.miss)+'</td><td>'+v.miss+'</td><td>'+v.alarm+'</td><td><div class="track" aria-hidden="true"><i style="width:'+100*v.cost/max+'%"></i></div></td><td>'+v.cost+'</td><td>'+fmt(avg,3)+'</td></tr>';
 }).join('');
 el('scoreTable').querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>{model=b.dataset.model;mode='risk';render();el('top').scrollIntoView({block:'start'})}));
}
function render(){
 active=rows.filter(r=>r.panel===panel);
 const previous=pick;
 pick=(previous&&active.find(r=>cellName(r)===cellName(previous)))||
   (previous&&active.find(r=>r.family===previous.family&&r.axial0===previous.axial0&&r.t===previous.t&&r.lead===previous.lead))||
   active.find(r=>r.t===104&&r.lead===leadNames[0])||active[0];
 for(const s of ['panel','mode'])document.querySelectorAll('[data-'+s+']').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset[s]===(s==='panel'?panel:mode))));
 el('description').textContent=about[panel];el('model').value=model;
 writeMetrics();legend();map();choose(pick);scores();
}
el('model').innerHTML=Object.entries(labels).map(([k,v])=>'<option value="'+k+'">'+esc(v)+'</option>').join('');
el('model').addEventListener('change',e=>{model=e.target.value;mode='risk';render()});
document.querySelectorAll('[data-panel]').forEach(b=>{
 b.hidden=!rows.some(r=>r.panel===b.dataset.panel);
 b.addEventListener('click',()=>{panel=b.dataset.panel;render()});
});
document.querySelectorAll('[data-mode]').forEach(b=>b.addEventListener('click',()=>{mode=b.dataset.mode;render()}));
render();
</script></body></html>
'''


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(build(args.results), encoding='utf-8')
