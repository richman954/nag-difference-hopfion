"""Make an offline response atlas. Use python visual.py [results_directory] [destination.html]."""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = {
    "B": "Geometry and velocity (B)",
    "both": "B + field and both changes",
    "field": "B + present field",
    "signed": "B + field and signed change",
    "variation": "B + field and total variation",
    "time_B": "Time + B",
    "time_both": "Time + B, field and both changes",
    "clock": "Fitted time alone",
    "pilot": "Pilot timing rule",
}


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def build(folder):
    cases = read_csv(folder / "cases.csv")
    scores = read_csv(folder / "test_scores.csv")
    refinement = read_csv(folder / "refinement.csv")
    if not cases or not scores:
        raise ValueError("Missing comparison data")
    if any(c["stage"] not in {"test", "fine", "dev"} for c in cases):
        raise ValueError("Unknown study stage")
    if any(c["effect"] not in {"help", "harm", "neutral", "unresolved"} for c in cases):
        raise ValueError("Unknown intervention effect")
    if any(c["policy"] not in {"shared", "moving", "fixed"} for c in cases):
        raise ValueError("Unknown placement")
    if len({c["key"] for c in cases}) != len(cases):
        raise ValueError("Repeated intervention key")
    if {s["model"] for s in scores} != set(MODELS):
        raise ValueError("Unexpected score columns")
    if len(refinement) != sum(c["stage"] == "fine" for c in cases):
        raise ValueError("Fine-grid results and paired comparisons differ")
    data = dict(cases=cases, scores=scores, finer=refinement, models=MODELS)
    payload = json.dumps(data, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    return PAGE.replace("/*DATA*/", payload.replace("<", r"\u003c"))


PAGE = r'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>When does a pulse help? · Vortex response atlas</title>
<style>
:root{--ink:#132f42;--muted:#476376;--line:#d4e1e3;--teal:#00675e;--ocean:#285484;--bg:#f6f8f7;--paper:#fff;--edge:16px}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.48 system-ui,sans-serif;font-variant-numeric:tabular-nums}
main,header>div,footer{max-width:1200px;margin:auto;padding:0 clamp(12px,3.4vw,42px)}
header{background:#103447;color:white;border-bottom:5px solid #58b7a7}
header>div{padding-top:30px;padding-bottom:28px}
header p{margin:0;max-width:75ch;color:#e0eeee;line-height:1.55}
h1,h2,h3,p{margin:0}h1{font:normal clamp(29px,4.6vw,49px)/1.12 Georgia,serif;margin:12px 0}
h2{font:normal 27px/1.22 Georgia,serif;letter-spacing:-.25px}h3{font-size:15px;margin:16px 0 6px}
small,footer{color:var(--muted)}.kicker{letter-spacing:1.7px;font-size:11px;font-weight:750;color:var(--teal);text-transform:uppercase}
header .kicker{color:#93dcca}.bar{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
.tabs{display:flex;align-items:center;gap:4px;padding:4px;background:#e5ecec;border-radius:11px}
button{font:inherit;color:inherit;cursor:pointer}
.tabs button{font-size:13px;font-weight:650;border:0;background:none;padding:9px 14px;border-radius:8px}
.tabs button[aria-pressed=true]{background:var(--paper);box-shadow:0 1px 4px #152b3b1c;color:var(--teal)}
button:focus-visible,a:focus-visible{outline:3px solid #8648a0;outline-offset:3px}
button:hover{filter:brightness(.95)}
nav{margin:24px 0 8px}a{color:var(--teal);font-weight:650}
#count{margin:5px 0 15px;font-size:14px;color:var(--muted)}
section,aside{background:var(--paper);border:1px solid var(--line);border-radius:var(--edge);padding:clamp(15px,2.2vw,26px);min-width:0}
.grid{display:grid;grid-template-columns:1.33fr 1fr;gap:15px;align-items:start}
section>p,aside>p{margin-top:9px}section>h2,aside>h2{margin-top:6px}
.map{display:grid;grid-template-columns:68px repeat(5,minmax(0,1fr));gap:5px;font-size:13px;margin-top:12px}
.map>span{align-self:center;text-align:center;font-weight:650}.map .left{text-align:left;font-size:12px;color:var(--muted)}
.map .tag{grid-column:1/-1;display:flex;justify-content:space-between;gap:6px;align-items:center;border-top:1px solid var(--line);margin:7px 0 1px;padding-top:7px}
.tag small{font-size:12px;font-weight:450}.cell{border:0;border-radius:6px;text-align:center;line-height:1.2;display:flex;flex-direction:column;align-items:center;justify-content:center;min-height:46px;position:relative;padding:4px 0}
.cell[aria-pressed=true]{box-shadow:inset 0 0 0 2px var(--ink),inset 0 0 0 4px white}
.cell b{font-weight:750;font-size:14px}.cell em{font-size:11px;font-style:normal;display:block;margin-top:2px}
.rebound{background:#056961;color:white}.delay{color:#095346;background:#beeadb}.neutral{background:#edf1f4;color:#385260}
.harm{background:#ffdbc8;color:#843713}.unresolved{background:repeating-linear-gradient(-45deg,#f3edf9,#f3edf9 4px,#e9dff4 4px,#e9dff4 7px);color:#5d4477}
.missing{background:#f7f7f6;color:var(--muted);border:1px dashed var(--line)}
.legend{margin:18px 0 10px;display:flex;gap:8px 12px;flex-wrap:wrap;font-size:12px;color:#385364}
.legend>span{display:flex;align-items:center;gap:6px}.key{width:13px;height:13px;border-radius:3px;display:inline-block}
.caption{font-size:13px;color:var(--muted);line-height:1.52}#hint{margin:2px 0 6px}
#detail{scroll-margin-top:12px}#detail h2{font-size:24px}.flag{padding:7px 11px;display:inline-block;border-radius:7px;font-weight:650;font-size:14px}
.figures{display:grid;grid-template-columns:repeat(3,1fr);margin:14px 0;gap:6px;line-height:1.2}
.figures b{display:block;font-size:21px;line-height:1.5}.figures small{font-size:12px}
.forecast{display:grid;grid-template-columns:1fr auto;align-items:center;gap:4px 12px;font-size:13px;margin:10px 0}
.forecast>span{padding:3px 0}.forecast .primary{font-weight:bold}.call{font-weight:650;font-size:13px;text-align:right}
.call i{font-style:normal;color:var(--muted);font-size:12px}
.details,.matrix{width:100%;border-collapse:collapse;text-align:right;font-size:13px}
td,th{padding:7px 3px;border-bottom:1px solid var(--line)}td:first-child,th:first-child{text-align:left}
th{font-size:12px;color:var(--muted);font-weight:620}td{line-height:1.3}
#scores,#resolution{margin-top:16px}.summary{color:var(--teal);font-weight:600;margin:12px 0}
.scoregrid{display:grid;grid-template-columns:minmax(200px,1.25fr) minmax(95px,2fr) 69px 72px;gap:7px 12px;font-size:14px;align-items:center}
.scoregrid>span{text-align:right}.scoregrid>.focus{font-weight:700}.scoregrid .track{height:12px;background:#f0f3f4;border-radius:3px;overflow:hidden}
.track div{height:100%;background:#94adb9}.track .base{background:var(--ocean)}.track .full{background:var(--teal)}
.scoregrid .tick{font-size:12px;color:var(--muted);display:flex;justify-content:space-between}
.scoregrid>.top{font-size:12px;color:var(--muted)}.scoregrid>.divider{grid-column:1/-1;border-bottom:1px solid var(--line)}
footer{font-size:13px;margin:18px auto 28px}.method{margin-top:16px;border-top:1px solid var(--line);padding-top:14px}
details>summary{cursor:pointer;color:var(--teal);font-size:14px;font-weight:650}details p{font-size:13px;margin:8px 0}
@media(min-width:901px){.return{display:none}}
@media(max-width:900px){.grid{grid-template-columns:1fr}.return{font-size:13px}#detail{scroll-margin-top:6px}}
@media(max-width:540px){
 body{font-size:14px}.map{grid-template-columns:50px repeat(5,minmax(0,1fr));gap:3px}.cell b{font-size:12px}.cell em{font-size:10px}.map .left{font-size:11px}
 .tabs{width:100%;justify-content:space-around}.tabs button{padding:8px 6px;font-size:12px}.scoregrid{grid-template-columns:minmax(104px,1.75fr) 1fr 47px 45px;font-size:12px;gap:6px 5px}
 .scoregrid>.top,.scoregrid .tick{font-size:11px}.matrix,.details{font-size:11px}.matrix th,.details th{font-size:10px}
 .details td,.matrix td{padding:7px 2px}.figures b{font-size:18px}h2{font-size:23px}.tag small{font-size:11px}.figures small{font-size:11px}
}
@media(max-width:370px){
 .tabs{gap:1px}.tabs button{padding:8px 4px;font-size:11px}.map{grid-template-columns:44px repeat(5,minmax(0,1fr))}
 .cell b{font-size:11px}.cell em{font-size:9px}.details td{font-size:10px}
 .scoregrid{grid-template-columns:minmax(100px,1.75fr) 1fr 44px 42px}.scoregrid .tick{font-size:10px}
}
@media print{body{background:white}header{background:white;color:var(--ink)}header p,header .kicker{color:var(--muted)}.grid{grid-template-columns:1fr 1fr}button,section,aside{print-color-adjust:exact}section,aside{break-inside:avoid}.return{display:none}}
</style>
</head>
<body>
<header><div>
<div class="kicker">Vortex ring &nbsp; / &nbsp; Numerical experiment</div>
<h1>When does a pulse help?</h1>
<p>Compare the first reconnection after a single pulse with what happened in the same unforced encounter. A later join and an intact rebound are different responses.</p>
</div></header>
<main>
<noscript>Enable JavaScript to explore this offline chart. The same measurements are available in the study’s results folder.</noscript>
<nav class="bar" id="controls" aria-label="Experiment panels">
<div class="tabs" role="group" aria-label="Select a set of backgrounds">
<button data-stage="test" aria-pressed="true">Held-out test</button>
<button data-stage="dev" aria-pressed="false">Development</button>
<button data-stage="fine" aria-pressed="false">Finer grid</button>
</div><a href="#scores">Compare forecasts ↓</a></nav>
<p id="count" aria-live="polite"></p>
<div class="grid">
<section aria-labelledby="atlas">
<div class="kicker">01 &nbsp; / &nbsp; Pulse placement</div>
<h2 id="atlas">Effect on the first join</h2>
<p class="caption">Each cell starts again from the unforced field. The fixed source stays at its time-80 position. The moving source is recentered before its pulse. They share one trial at 80.</p>
<div class="legend">
<span><i class="key rebound"></i>Intact rebound</span><span><i class="key delay"></i>Later join</span>
<span><i class="key neutral"></i>Small shift</span><span><i class="key harm"></i>Earlier join</span>
<span><i class="key unresolved"></i>Unresolved</span></div>
<p id="hint" class="caption">Select a cell to inspect its forecasts and pre-pulse measurements.</p>
<div class="map" id="map" aria-label="Pulse times and placements"></div>
<p class="caption method">Numbers are changes in join time. A positive value means a delay. A shift smaller than two time units in either direction counts as neutral. No value is inferred between trials.</p>
</section>
<aside id="detail" aria-label="Selected intervention" aria-live="polite"></aside>
</div>
<section id="scores" aria-labelledby="comp">
<div class="kicker">02 &nbsp; / &nbsp; Frozen predictions</div>
<h2 id="comp">How well did the models transfer?</h2>
<p id="sample"></p>
<p class="summary" id="comparison"></p>
<div class="scoregrid" id="chart"></div>
<p class="caption method">All scores here are for the held-out test. Lower three-class Brier loss is better. Squared errors for help, neutral and harm are added for each pulse, then averaged within each background and across backgrounds. Each background has equal weight. Correct calls are raw counts. The pilot supplies a single class with full weight. Learned models supply numerical scores.</p>
<details><summary>What do the models measure?</summary>
<p>Model B uses nine summaries of separation, ring geometry and motion, along with the proposed pulse’s displacement from the current target. The field block adds local regularity, acceleration and radial transport. Acceleration is the magnitude of the second time derivative of the complex field at fixed positions on the instantaneous core. The radial gradient is the difference between moving-frame net currents at radii 2.5 and 1.5, one unit apart. Signed change measures the net difference over eight time units. Total variation sums both absolute increments over the same window.</p>
<p>The pilot calls help through 96 and harm after 96. The fitted clock uses time alone. The two time-augmented models can also use geometry and the intervention position. Only the two development backgrounds were used to fit the models. Small score differences are exploratory.</p>
</details>
</section>
<section id="resolution" aria-labelledby="mesh">
<div class="kicker">03 &nbsp; / &nbsp; Numerical sensitivity</div>
<h2 id="mesh">Does the response survive refinement?</h2>
<p id="gridtext"></p>
<table class="matrix"><thead><tr><th>Time</th><th>Source</th><th>113³ mesh</th><th>129³ mesh</th></tr></thead><tbody id="pairs"></tbody></table>
<p class="caption method">The finer calculation changes grid spacing from 5/7 to 0.625 and time step from 0.2 to 0.1. Each shift uses the unforced run on the corresponding grid. This repeats one background and adds no independent cases.</p>
</section>
</main>
<footer>Dimensionless Gross–Pitaevskii simulation · Each pulse adds 35 energy units. Backgrounds were selected for delayed unforced reconnection. This study tests one pulse family through time 180. It cannot establish an irreversible threshold or a magnetic material mechanism.</footer>
<script>
'use strict';
const {cases, scores, finer, models} = /*DATA*/;
const el=id=>document.getElementById(id);
const html=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(s,n=1,sign=false)=>s===''||!Number.isFinite(Number(s))?'—':(sign&&Number(s)>0?'+':'')+Number(s).toFixed(n).replace('-','−');
const label=s=>({help:'Help',neutral:'Neutral',harm:'Harm',unresolved:'Unresolved',shared:'Shared',fixed:'Fixed',moving:'Moving'}[s]||'—');
const kind=r=>r.verdict==='no_gap'?'rebound':r.effect==='help'?'delay':r.effect;
const shortName=k=>({delay:'Later',rebound:'Intact',neutral:'Small',harm:'Earlier',unresolved:'Open'}[k]||'—');
const detailName={delay:'Help · delayed join',rebound:'Help · intact rebound',neutral:'Neutral · small shift',harm:'Harm · earlier join',unresolved:'Unresolved · unscored'};
const fullName=(verdict,shift)=>verdict==='no_gap'?'Rebound':verdict==='unresolved'?'Unresolved':fmt(shift,1,true);
const idCase=stage=>[...new Set(cases.filter(r=>r.stage===stage).map(r=>r.case))];
const times=[80,88,96,104,112];
function select(key,manual=false){
 const r=cases.find(d=>d.key===key);
 const k=kind(r);
 for(const c of document.querySelectorAll('.cell[data-key]'))c.setAttribute('aria-pressed',String(c.dataset.key===key));
 const qualified=r.effect!=='unresolved';
 const note=k==='rebound'?'The ring rebounded intact through time 180. No finite delay is assigned.':k==='unresolved'?'The trajectory did not meet either endpoint rule. It is excluded from the score.':'The first join determines this label, even if the ring later separates.';
 const modelRows=Object.keys(models).filter(m=>r[m]).map(m=>{
    const primary=['B','both'].includes(m)?'primary':'';
    const hit=qualified?(r[m]===r.effect?'✓':'×'):'·';
    return '<span class="'+primary+'">'+html(models[m])+'</span><span class="call">'+label(r[m])+' <i aria-label="'+(hit==='✓'?'correct':hit==='×'?'incorrect':'unscored')+'">'+hit+'</i></span>';
 }).join('');
 const measures=[['Mean log J','logJ',4],['Field acceleration','accel',5],['Radial net gradient','gradnet',6]].map(([title,col,n])=>
    '<tr><td>'+title+'</td><td>'+fmt(r[col],n)+'</td><td>'+fmt(r['signed_'+col],n,true)+'</td><td>'+fmt(r['variation_'+col],n)+'</td></tr>').join('');
 el('detail').innerHTML='<div class="bar"><div class="kicker">Selected pulse</div><a class="return" href="#controls">Back to map ↑</a></div>'+
 '<h2>'+html(r.case)+' · '+label(r.policy)+' · t = '+html(r.t)+'</h2>'+
 '<p class="flag '+k+'">'+detailName[k]+'</p>'+
 '<div class="figures"><div><small>Free join</small><b>'+fmt(r.natural)+'</b></div><div><small>Pulsed join</small><b>'+fmt(r.join)+'</b></div><div><small>Time shift</small><b>'+fmt(r.shift,1,true)+'</b></div></div>'+
 '<p class="caption">'+note+' Closed loops at 180&nbsp; <b>'+html(r.final_loops)+'</b>.</p>'+
 '<h3>Predictions before the pulse</h3><div class="forecast">'+modelRows+'</div>'+
 '<p class="caption">'+(r.stage==='dev'?'The pilot was the only forecast in development. ':'')+'✓ Correct &nbsp; × Incorrect &nbsp; · Unscored</p>'+
 '<h3>Nearby field before the pulse</h3><table class="details"><thead><tr><th>Measure</th><th>Now</th><th>Signed</th><th>Variation</th></tr></thead><tbody>'+measures+'</tbody></table>'+
 '<p class="caption">Mean gap '+fmt(r.gap,3)+' · Closing speed '+fmt(r.closing,4)+' · Clearance '+fmt(r.clearance,2)+'</p>'+
 '<p class="caption">The closest arc is located again every four time units. Signed change spans eight time units. Variation adds the absolute steps. A dash marks a missing or inapplicable measurement.</p>';
 if(manual && window.matchMedia('(max-width:900px)').matches) el('detail').scrollIntoView({block:'start'});
}
function panel(stage){
 document.querySelectorAll('[data-stage]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.stage===stage)));
 const rows=cases.filter(r=>r.stage===stage),ids=idCase(stage);
 el('count').textContent=ids.length+(stage==='fine'?' repeated background':' independent backgrounds')+'  ·  '+rows.length+' pulses  ·  '+rows.filter(r=>r.effect==='unresolved').length+' unresolved  ·  '+rows.filter(r=>kind(r)==='rebound').length+' intact rebounds';
 let grid='<span class="left">Time</span>'+times.map(t=>'<span>'+t+'</span>').join('');
 function cell(c,t,p){
   const a=rows.find(q=>q.case===c&&Number(q.t)===t&&q.policy===p);
   const style=p==='shared'?' style="grid-row:span 2"':'';
   if(!a)return '<span class="cell missing"'+style+' title="No recorded trial">—</span>';
   const k=kind(a), shift=fmt(a.shift,1,true);
   const aria=html(c)+' '+label(p)+' pulse at '+t+', '+detailName[k]+(a.shift?', shift '+shift:'');
   return '<button type="button" class="cell '+k+'"'+style+' data-key="'+html(a.key)+'" aria-label="'+aria+'" aria-pressed="false"><b>'+(a.shift?shift:shortName(k))+'</b><em>'+(a.shift?shortName(k):k==='rebound'?'rebound':'unscored')+'</em></button>';
 }
 for (const c of ids) {
    grid+='<div class="tag"><b>'+html(c)+'</b><small>Unforced join at '+fmt(rows.find(r=>r.case===c).natural)+'</small></div>';
    for(const p of ['fixed','moving']){
      grid+='<span class="left">'+label(p)+'</span>';
      if(p==='fixed')grid+=cell(c,80,'shared');
      grid+=times.slice(1).map(t=>cell(c,t,p)).join('');
    }
 }
 el('map').innerHTML=grid;
 el('map').querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>select(b.dataset.key,true)));
 const first=rows.find(q=>q.t==='96'&&q.policy==='fixed')||rows[0];
 if(first)select(first.key);else el('detail').textContent='No recorded trials.';
}
function comparison(){
 const lookup=m=>scores.find(q=>q.model===m);
 const base=lookup('B'), both=lookup('both'),diff=Number(base.loss)-Number(both.loss);
 el('sample').textContent=base.n+' scored pulses from '+base.parents+' held-out backgrounds. Multiple pulses on one background share the same natural trajectory.';
 el('comparison').textContent='Adding the field and both change summaries '+(Math.abs(diff)<.00005?'left the baseline loss nearly unchanged.':(diff>0?'lowered':'raised')+' the baseline loss by '+fmt(Math.abs(diff),4)+'.');
 const scale=Math.max(0.25,Math.ceil(Math.max(...scores.map(r=>Number(r.loss)))*4)/4);
 let lines='<div class="top">Inputs</div><div class="tick"><span>0</span><span>'+fmt(scale,2)+'</span></div><span class="top">Loss</span><span class="top">Correct</span>';
 for(const m of Object.keys(models)){
    const r=lookup(m);
    if(m==='field')lines+='<div class="divider"></div>';
    const css=m==='B'?'base':m==='both'?'full':'';
    lines+='<div class="'+(css?'focus':'')+'">'+html(models[m])+'</div><div class="track" aria-hidden="true"><div class="'+css+'" style="width:'+(100*Number(r.loss)/scale)+'%"></div></div><span>'+fmt(r.loss,4)+'</span><span>'+html(r.correct)+'/'+html(r.n)+'</span>';
 }
 el('chart').innerHTML=lines;
 const n=finer.filter(q=>q.coarse!=='unresolved'&&q.fine!=='unresolved');
 const agree=n.filter(q=>q.coarse===q.fine).length;
 el('gridtext').textContent='The finer grid repeats '+idCase('fine').join(', ')+'. Of '+finer.length+' paired trials, '+n.length+' resolved on both grids. The help, neutral or harm classification agreed in '+agree+' of those '+n.length+'.';
 el('pairs').innerHTML=finer.map(q=>'<tr><td>'+html(q.t)+'</td><td>'+label(q.policy)+'</td><td>'+fullName(q.coarse_verdict,q.coarse_shift)+'</td><td>'+fullName(q.fine_verdict,q.fine_shift)+'</td></tr>').join('');
}
document.querySelectorAll('[data-stage]').forEach(b=>b.addEventListener('click',()=>panel(b.dataset.stage)));
panel('test');comparison();
</script>
</body>
</html>
'''


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=HERE / "results")
    parser.add_argument("destination", type=Path, nargs="?", default=HERE / "atlas.html")
    args = parser.parse_args()
    args.destination.write_text(build(args.folder), encoding="utf-8")
