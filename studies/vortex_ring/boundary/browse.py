"""Build an offline comparison from native connectivity tables and measured polygons.

Usage: python browse.py output.html
Partial runs without traces are skipped. The component display is independent
of the stricter event classification used for the scientific comparisons.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

RAW = Path(__file__).resolve().parent / "raw"


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def counts(row):
    agree, bad, amb, n, m, a, b = (int(row[k]) for k in
        "agree bad ambiguous nloops cycles nopen wopen".split())
    if not agree or bad or amb or n != m or a != b:
        return "unknown", None, None
    if n == 1 and a == 1:
        return "separate", n, a
    if n == 0 and a == 1:
        return "joined", n, a
    if a >= 2:
        return "open", n, a
    return "unknown", n, a


def number(x):
    if x == "":
        return None
    y = float(x)
    if not math.isfinite(y):
        raise ValueError("Nonfinite measurement")
    return y


def timeline(rows):
    if [float(r["t"]) for r in rows] != [x/5 for x in range(520, 1501)]:
        raise ValueError("Expected every sample from t=104 through t=300")
    out = []
    for (kind, loops, lines), run in itertools.groupby(rows, counts):
        group = list(run)
        out.append([kind, float(group[0]["t"]), float(group[-1]["t"]), loops, lines])
    # Assign the half-intervals on either side of each sampled change.
    total = sum((b-a) + .1 * ((b < 300) + (a > 104)) for _, a, b, _, _ in out)
    if not math.isclose(total, 196, abs_tol=1.e-9):
        raise ValueError("Time budget mismatch")
    return out


def geometry(name, rows, base):
    sp, cp = (base / (name + "_" + tag + ".csv") for tag in ["shapes", "curves"])
    if not sp.exists() and not cp.exists():
        return {}
    frames = {}
    lookup = {float(r["t"]): r for r in rows}
    for r in records(sp):
        snap = r["snapshot"]
        if r["case"] != name or snap in frames:
            raise ValueError("Snapshot identifier mismatch")
        frame = {k: number(r[k]) for k in "t length fraction_before vertex_gap wall_margin".split()}
        tr = lookup[frame["t"]]
        if counts(tr)[0] != "separate":
            raise ValueError("Unexpected loop in " + name)
        frames[snap] = dict(**frame, open_length=number(tr["open_length"]), ring=[], line=[])
    for r in records(cp):
        pts = frames[r["snapshot"]][r["component"]]
        if r["case"] != name or int(r["i"]) != len(pts):
            raise ValueError("Vertex ordering mismatch")
        pts.append([number(r[axis]) for axis in "xyz"])
    for f in frames.values():
        for part, key in [("line", "open_length"), ("ring", "length")]:
            pts = f[part]
            pairs = pts + (pts[:1] if part == "ring" else [])
            size = sum(math.dist(a, b) for a, b in zip(pairs, pairs[1:]))
            if len(pts) < 2 or abs(size - f[key]) > 1e-6:
                raise ValueError("Curve length mismatch in " + name)
    return frames


def collect(base=RAW):
    paths = []
    for row in records(base / "design.csv"):
        name = row["name"]
        file = base / (name + "_trace.csv")
        if not file.exists():
            continue
        rows = list(records(file))
        runs = timeline(rows)
        shapes = geometry(name, rows, base)
        lo = [x - int(row["pad"]) for x in (-40, -30, -55)]
        hi = [int(row["front"]), 50 + int(row["pad"]), 25 + int(row["pad"])]
        if any(not a-.00001 <= x <= b+.00001 for f in shapes.values()
               for v in f["ring"]+f["line"] for x, a, b in zip(v, lo, hi)):
            raise ValueError("Vertex outside box in " + name)
        data = {k: row[k] for k in ("name", "source", "grid", "family", "prep")}
        data.update(lo=lo, hi=hi, code=name.split("_")[-1], h=number(row["h"]),
                    dt=number(row["dt"]), runs=runs, frames=shapes)
        paths.append(data)
    if not paths:
        raise ValueError("No complete traces")
    return paths


def last_wall(base):
    lines=[]
    for g,label in (("c","Primary"),("f","Finer")):
        path=base/("V2a0"+g+"_exit.csv")
        if not path.exists():continue
        for r in records(path):
            trace=list(records(base/(r["case"]+"_trace.csv")))
            first=next((a["t"] for a in trace if counts(a)[0]=="open"),"—")
            last=next(a for a in reversed(trace) if counts(a)[0]=="separate")
            assert last["t"]==r["last_t"]
            vals=[label,{"same":"Original","flat":"Flat","mirror":"Mirror"}[r["fill"]],r["face"],first,r["last_t"],f'{float(r["maximum_z"]):.2f}',f'{float(r["clearance"]):.2f}']
            lines.append("<tr>"+"".join("<td>"+x+"</td>" for x in vals)+"</tr>")
    if not lines:return ""
    return """<section class="sheet"><div class="eyebrow">Follow-up at 220 &nbsp; / &nbsp; V2a only</div>
    <h2>What happened at the upper wall?</h2>
    <p>Here the original field was held fixed through 220. We changed only the upper z boundary and the field in the added space. Each row gives the maximum height and clearance of the last separate loop. A dash indicates no multiple open lines through 300.</p>
    <div class="scroll"><table><thead><tr><th>Mesh</th><th>Extension</th><th>Wall z</th><th>First multiple lines</th><th>Last loop time</th><th>Top of loop</th><th>Clearance</th></tr></thead><tbody>"""+''.join(lines)+"""</tbody></table></div>
    <p class="info">The original runs ended with multiple open lines. With both extensions the loop passed beyond the old face and remained intact at 300. Later behavior is unknown.</p></section>"""


def build(base=RAW):
    encoded = json.dumps(collect(base), separators=(",", ":"), allow_nan=False)
    return PAGE.replace("<!--WALL-->",last_wall(base)).replace("/*DATA*/", encoded.replace("<", r"\u003c"))


PAGE = r'''<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Vortex boundaries · Where the loop returns</title>
<style>
:root{color-scheme:light;--rule:#cedadd;--ink:#132e40;--muted:#486174;--teal:#036960;--wash:#eaf5f2;--line:#b54224;--accent:#325893}
*{box-sizing:border-box}
body{margin:0;background:#f3f6f5;border-top:5px solid var(--teal);font:15px/1.47 system-ui,Arial,sans-serif;color:var(--ink);font-variant-numeric:tabular-nums}
main,header,footer{max-width:1280px;margin:auto;padding:0 clamp(13px,3.5vw,46px)}
header{padding-top:25px}
h1,h2,p,h3,dl{margin:0}
h1,h2{font:400 clamp(31px,4vw,47px)/1.16 Georgia,serif;letter-spacing:-.022em}
h1{margin:8px 0}
h2{font-size:clamp(23px,3vw,28px);letter-spacing:-.015em}
h3{font-size:16px}
p{color:var(--muted);font-size:13px}
header p{font-size:16px;max-width:870px}
.eyebrow,.badge{font-size:11px;letter-spacing:.105em;font-weight:740;text-transform:uppercase;color:var(--teal);display:flex;gap:10px;align-items:center;flex-wrap:wrap}
.sheet{margin:16px 0;background:white;border:1px solid var(--rule);border-radius:12px;padding:clamp(13px,2.1vw,23px);min-width:0}
.top,.tools,.key,.mode,.bounds{display:flex;align-items:center;gap:8px 14px;flex-wrap:wrap}
.top{justify-content:space-between}
.tools{align-items:end;margin:14px 0 12px}
.mode{gap:4px;border:1px solid var(--rule);border-radius:9px;padding:4px;background:white}
input,button,select{font:inherit;color:inherit;cursor:pointer;accent-color:var(--teal)}
select,button{background:white;color:var(--ink);border:1px solid #afc3c9;border-radius:6px;font-weight:600;min-height:36px;padding:6px 11px;font-size:13px;max-width:100%}
button:hover{background:#eef5f5}
.mode button{border:0}
button[aria-pressed=true]{background:var(--ink);color:white}
:focus-visible{outline:3px solid #075cb8;outline-offset:3px}
label{display:flex;flex-direction:column;gap:4px;font-size:12px;font-weight:650;color:var(--muted)}
input[type=range]{height:22px;margin:1px 0;width:145px;max-width:100%}
label.check{flex-direction:row;align-items:center;min-height:36px}
input[type=checkbox]{height:16px;width:16px}
#scope{margin-top:4px}
#scope b{color:var(--ink)}
.info{background:var(--wash);border-left:3px solid var(--teal);padding:9px 12px;font-size:13px;margin-top:12px;color:var(--ink)}
#curveinfo{margin-top:7px}
.key{font-size:12px;margin:17px 0 13px;gap:6px 16px}
.key span{display:flex;align-items:center;gap:5px}
i{border-radius:2px;display:inline-block;width:20px;height:11px}
.separate{background:#71bfb1}
.joined{background:repeating-linear-gradient(125deg,#c54a25 0 5px,#a43619 5px 7px)}
.open{background:repeating-linear-gradient(90deg,#5476af 0 3px,#2e508d 3px 5px)}
.unknown{background:repeating-linear-gradient(45deg,#ebeff2 0 2px,#6d7983 2px 4px)}
.scroll{overflow-x:auto;padding:5px 0}
#timeline{min-width:655px}
.track{display:grid;grid-template-columns:minmax(74px,.7fr) minmax(265px,4fr) .69fr .73fr .75fr .76fr;gap:6px 10px;align-items:center;padding:9px 5px 9px 8px;font-size:13px;text-align:right;border-bottom:1px solid #dee6e8}
.track>:first-child{text-align:left}
.track.active{background:#f0f8f6}
.track strong{font-weight:650}
.track.axis{font-size:11px;line-height:1.22;font-weight:650;color:var(--muted);padding-top:0}
.track sub{font-weight:600;color:var(--teal);margin-left:5px;font-size:10px;vertical-align:baseline}
.bar,.times{display:block;position:relative;height:21px}
.bar{border-radius:3px;overflow:hidden;cursor:crosshair}
.bar .seg{position:absolute;height:100%;top:0;min-width:1px}
.bar .cursor{position:absolute;top:0;height:100%;border-left:2px solid #122b40;z-index:3;pointer-events:none;box-shadow:1px 0 0 white}
.times i{position:absolute;transform:translateX(-50%);font-style:normal;text-align:center;width:25px;top:6px}
.end{font-size:12px}
.clock{display:flex;flex-wrap:wrap;align-items:center;gap:4px 15px;margin:12px 0 7px;font-size:13px}
.clock label{display:flex;flex-direction:row;align-items:center;gap:8px}
.clock output{font-size:16px;color:var(--ink)}
#tick{flex:1;width:auto;min-width:138px}
#tickdetail{display:flex;gap:6px 18px;align-items:center;flex-wrap:wrap;margin-bottom:11px;font-size:13px}
#tickdetail span{display:inline-flex;gap:6px;align-items:center}
#change{margin:10px 0 4px;color:var(--teal);font-weight:630}
.pair{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}
.view{border:1px solid var(--rule);border-radius:8px;overflow:hidden;min-width:0}
.view header{padding:12px 15px 10px}
.view .name{font-size:12px;color:var(--muted);font-weight:550}
.view select{padding:3px 6px;min-height:30px;font-size:13px}
.view .geo{background:#f2f7f7;aspect-ratio:480 / 325;overflow:hidden;display:flex;align-items:center;justify-content:center;position:relative}
.geo svg{width:100%;display:block;touch-action:pan-y;cursor:grab}
.geo svg:active{cursor:grabbing}
.empty{max-width:340px;padding:16px;text-align:center}
.empty h3{margin-bottom:8px}
dl{padding:9px 14px 13px;display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px}
dt{font-size:12px;color:var(--muted)}
dd{margin:2px 0 0;font-size:17px;font-weight:630}
.range{display:grid;grid-template-columns:1fr auto}
.range input{grid-column:span 2}
#frame{font-size:13px}
.guide{display:grid;grid-template-columns:repeat(3,1fr);gap:22px}
.guide h3{font-size:14px;color:var(--teal);margin-bottom:5px}
footer{font-size:12px;padding-bottom:30px;color:var(--muted)}
table{width:100%;text-align:right;border-collapse:collapse;font-size:14px;white-space:nowrap}th,td{padding:8px 12px;border-bottom:1px solid var(--rule)}th:first-child,td:first-child{text-align:left}th{color:var(--teal);font-size:12px}tr:nth-child(3n+1) td{background:#f0f7f6}
details{margin-top:12px;font-size:13px}
summary{cursor:pointer;font-weight:650;color:var(--teal)}
#intervals{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;padding-top:10px}
#intervals h3{font-size:13px;margin-bottom:4px}
#intervals div div{display:flex;flex-wrap:wrap;gap:4px 7px;align-items:center;padding:4px 0;color:var(--muted)}
@media(max-width:740px){.pair,.guide{grid-template-columns:1fr}header p{font-size:14px}.guide{gap:14px}.view header{padding:9px 12px}dt{font-size:11px}dd{font-size:16px}.track>:first-child{position:sticky;left:0;z-index:4;background:white}.track.active>:first-child{background:#f0f8f6}.mode button{padding:6px 8px;font-size:12px}.tools{gap:10px}.sheet{margin:12px 0}}
@media print{body{background:white}.sheet,.view{break-inside:avoid}.key i,.seg{print-color-adjust:exact}#timeline{min-width:0}.scroll{overflow:visible}.pair{grid-template-columns:1fr 1fr}.range,#home,#tick{display:none}.track{font-size:11px}header{padding-top:7px}}
</style></head>
<body>
<header>
<div class="eyebrow"><svg width="42" height="24" viewBox="0 0 42 24" aria-hidden="true"><path d="M39 1V23" stroke="#325893" stroke-width="3"/><ellipse cx="17" cy="13" rx="15" ry="5.5" fill="none" stroke="currentColor" stroke-width="2.2" transform="rotate(-18 17 13)"/><path d="M6 1L30 22" stroke="#b54224" stroke-width="2"/></svg>Vortex dynamics &nbsp; / &nbsp; Reflecting boundaries</div>
<h1>Does a more distant wall change the return?</h1>
<p>Compare the same preparation in different boxes. The timelines show which curves the detectors found. The views below show the reconstructed shapes at selected moments.</p>
</header>
<main>
<noscript>Enable JavaScript to use this offline explorer. The replay package includes the underlying measurements.</noscript>
<section class="sheet" aria-label="Observed connectivity over time">
<div class="top"><h2>Observed connectivity</h2><nav id="modes" class="mode" aria-label="Walls moved"></nav></div>
<div class="tools">
<label>Background<select id="family"></select></label>
<label>Preparation and mesh<select id="series"></select></label>
<span id="mesh" class="eyebrow"></span>
</div>
<p id="scope"></p>
<div class="key"><span><i class="separate"></i>Loop and line</span><span><i class="joined"></i>Joined · line only</span><span><i class="open"></i>Multiple open lines</span><span><i class="unknown"></i>Unresolved</span></div>
<div class="scroll" tabindex="0" role="region" aria-label="State timelines and first sampled changes"><div id="timeline"></div></div>
<div class="clock"><label for="tick">Inspect time <output id="tickv"></output></label><input id="tick" type="range" min="520" max="1500" value="1100" step="1"><span>Use arrow keys for 0.2 steps</span></div>
<div id="tickdetail"></div>
<p>Click a bar to inspect the same instant in every row. Join and return times mark the first direct changes in the sampled component counts. Total joined time divides each change halfway between adjacent samples. A dash marks a missing direct transition. The V6 loop in the 90-unit cube was already joined at 104. A separate earlier recording checks its onset.</p>
<details><summary>See every sampled interval</summary><div id="intervals"></div></details>
</section>
<section class="sheet" aria-label="Paired reconstructions">
<h2>How did the loop change?</h2>
<p id="curveinfo">Choose two domains and one observation. Snapshots at reappearance can have different clock times. The projection uses the same viewing angle, scale and origin in both panels.</p>
<div class="tools">
<label>Observation<select id="frame"></select></label>
<label class="range">Azimuth<output id="av"></output><input type="range" id="az" min="-180" max="180" value="-25"></label>
<label class="range">Elevation<output id="ev"></output><input type="range" id="elev" min="-90" max="90" value="18"></label>
<button id="home">Reset angles</button>
<label class="check"><input type="checkbox" id="zoom">Loop focus</label>
<label class="check"><input type="checkbox" id="ghost" checked>Trace earlier loop</label>
</div>
<div class="key"><span><i style="background:var(--teal);height:4px"></i>Closed loop</span><span><i style="background:var(--line);height:4px"></i>Open line</span><span><i style="height:4px;border-top:2px dashed #617786"></i>Before first loss</span><span><i style="background:#b9cff1;border:1px solid #4f75af"></i>Forward face (+x)</span></div>
<div class="pair">
<article class="view"><header><div class="top"><label>A<select id="left"></select></label><div><h3 id="timeA"></h3><div class="name" id="nameA"></div></div></div></header><div class="geo" id="geoA"></div><div id="factsA"></div></article>
<article class="view"><header><div class="top"><label>B<select id="right"></select></label><div><h3 id="timeB"></h3><div class="name" id="nameB"></div></div></div></header><div class="geo" id="geoB"></div><div id="factsB"></div></article>
</div>
<p id="change" aria-live="polite"></p>
<p id="framing"></p>
<p class="info">The same number of curves can return with a different size or shape. These samples cannot identify a material loop. A visual crossing in the projection can also conceal separation in three dimensions.</p>
</section>
<!--WALL-->
<section class="sheet guide">
<div><h3>What the colors mean</h3><p>Two algorithms read one sampled complex field. A line alone marks the joined state. Multiple open lines form a separate category, even when a closed ring is absent. Unresolved readings include disagreements and unclassified combinations.</p></div>
<div><h3>What the clock measures</h3><p>All rows span 104 through 300 at intervals of 0.2. The bars show raw counts. The study separately checks transfer of length, a sustained gap and event duration. State at the cutoff cannot establish permanence.</p></div>
<div><h3>What moving walls changes</h3><p>The initial field in the shared volume stays fixed. Additional volume changes the surrounding field. Moving the side walls can also move the open line’s endpoints. A timing shift alone cannot establish that a reflected wave caused a loop to return.</p></div>
</section>
</main>
<footer id="foot"></footer>
<script>
'use strict';
const paths=/*DATA*/;
const el=id=>document.getElementById(id);
const safe=x=>String(x).replace(/[<>"'&]/g,c=>({'<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;','&':'&amp;'}[c]));
const uniq=xs=>[...new Set(xs)];
const fmt=(n,p=1)=>n==null?'—':n.toFixed(p);
function sign(n,p=1){return (n>1e-7?'+':n< -1e-7?'−':'')+fmt(Math.abs(n),p)}
const labels={separate:'Loop + line',joined:'Line only',open:'Open lines',unknown:'Unresolved'};
const runText=r=>r[3]===null?'Unresolved':r[3]+' loop'+(r[3]===1?'':'s')+' · '+r[4]+' open line'+(r[4]===1?'':'s');
const frameLabels={pre:'Before first join',returning:'First reappearance',plus10:'10 after return',t220:'Time 220',final:'Time 300'};
function frameName(k){
 if(frameLabels[k])return frameLabels[k];
 if(k.startsWith('pre'))return 'Before join '+k.slice(3);
 if(k.startsWith('returning'))return 'Reappearance '+k.slice(9);
 if(k.startsWith('plus10_'))return '10 after return '+k.slice(7);
 return k;
}
function edge(d,a,b){
 const r=d.runs.find((r,i)=>i>0&&r[0]===b&&d.runs[i-1][0]===a);
 return r?r[1]:null
}
function total(d){
 return d.runs.reduce((sum,[k,s,e])=>sum+(k==='joined'?e-s+(s>104 ? .1 : 0)+(e<300 ? .1 : 0):0),0);
}
for(const d of paths){
 d.first=edge(d,'separate','joined');
 d.back=edge(d,'joined','separate');
 d.residence=total(d);
}
const modes={X:'Forward wall',B:'All six walls'};
const available=Object.keys(modes).filter(k=>paths.some(v=>v.code.startsWith(k)));
let mode=available[0], selection=[];
function eligible(){
 const sources=new Set(paths.filter(d=>d.code.startsWith(mode)).map(d=>d.source));
 return paths.filter(d=>sources.has(d.source)&&(d.code.startsWith(mode)||d.code==='X40'));
}
function select(id,keys,label,initial,defaultValue){
 const x=el(id);
 x.innerHTML=keys.map(k=>'<option value="'+safe(k)+'">'+safe(label(k))+'</option>').join('');
 x.value=keys.includes(initial)?initial:keys.includes(defaultValue)?defaultValue:keys[0];
}
function wall(d){return mode==='B'?'Side '+(d.hi[0]-d.lo[0]):'x = '+d.hi[0]}
function modeSet(next){
 mode=next;
 for(const b of el('modes').querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.mode===mode));
 select('family',uniq(eligible().map(d=>d.family)),s=>s,el('family').value);
 changeFamily()
}
function changeFamily(){
 let group=eligible().filter(d=>d.family===el('family').value);
 let prev=paths.find(d=>d.source===el('series').value);
 let preferred=prev&&group.find(d=>d.prep===prev.prep&&d.grid===prev.grid);
 select('series',uniq(group.map(d=>d.source)),s=>{
   const d=group.find(d=>d.source===s);
   return d.prep+' · '+(d.grid==='f'?'Finer':'Primary');
 },preferred?.source);
 choose()
}
function choose(){
 const source=el('series').value;
 selection=eligible().filter(d=>d.source===source).sort((a,b)=>a.hi[0]-b.hi[0]);
 let d=selection[0];
 el('mesh').textContent='h = '+(d.grid==='c'?'5/7':'0.625')+'   /   Δt = '+d.dt;
 el('scope').innerHTML=mode==='X'?
 '<b>Only the +x face moves.</b> Each run keeps the other five faces fixed. The initial open line ends at the same positions.':
 '<b>Each face moves the same distance.</b> The original 80-unit cube is the forward-wall reference at x = 40. Wider cubes also change the initial open line. Only preparation a on the primary mesh is available.';
 const code=selection.map(d=>d.code), label=c=>wall(selection.find(d=>d.code===c));
 select('left',code,label,el('left').value,code[0]);
 select('right',code,label,el('right').value,code.at(-1));
 const keys=uniq([...Object.keys(frameLabels),...selection.flatMap(d=>Object.keys(d.frames))]);
 select('frame',keys,frameName,el('frame').value,'returning');
 pair('left')
}
function pair(which){
 const other=which==='left'?'right':'left';
 if(selection.length>1&&el(other).value===el(which).value){
  const codes=selection.map(d=>d.code).filter(c=>c!==el(which).value);
  el(other).value=other==='left'?codes[0]:codes.at(-1)
 }
 drawTracks();
 paint()
}
const pct=t=>100*(t-104)/196;
function segments(d){
 return d.runs.map(r=>{
   const [k,a,b]=r;
   const x=pct(a-(a===104 ? 0 : .1)),w=pct(b+(b===300 ? 0 : .1))-x;
   const title=fmt(a)+'–'+fmt(b)+' · '+runText(r);
   return '<span class="seg '+k+'" title="'+title+'" style="left:'+x+'%;width:'+w+'%"></span>'
 }).join('')+'<span class="cursor"></span>';
}
function drawTracks(){
 const ticks=[104,140,180,220,260,300].map(x=>'<i style="left:'+pct(x)+'%">'+x+'</i>').join('');
 const head='<div class="track axis"><span>Domain</span><span class="times">'+ticks+'</span><span>First<br>join</span><span>First<br>return</span><span>Total<br>joined</span><span>State<br>at 300</span></div>';
 el('timeline').innerHTML=head+selection.map(d=>{
  const tag=d.code===el('left').value?'A':d.code===el('right').value?'B':'';
  return '<div class="track '+(tag?'active':'')+'"><strong>'+wall(d)+'<sub>'+tag+'</sub></strong><div class="bar">'+segments(d)+'</div><span>'+fmt(d.first)+'</span><span>'+fmt(d.back)+'</span><span>'+fmt(d.residence)+'</span><span class="end">'+labels[d.runs.at(-1)[0]]+'</span></div>'
 }).join('');
 for(const b of el('timeline').querySelectorAll('.bar')){
  b.onclick=e=>{const z=b.getBoundingClientRect();el('tick').value=Math.min(1500,Math.max(520,Math.round(520+980*(e.clientX-z.left)/z.width))); inspect()}
 }
 el('intervals').innerHTML=selection.map(d=>'<div><h3>'+wall(d)+'</h3>'+d.runs.map(r=>'<div><i class="'+r[0]+'"></i>'+fmt(r[1])+'–'+fmt(r[2])+' · '+runText(r)+'</div>').join('')+'</div>').join('');
 inspect();
}
function inspect(){
 const t=Number(el('tick').value)/5;
 el('tickv').textContent=fmt(t);
 el('tick').setAttribute('aria-valuetext','Time '+fmt(t));
 for(const c of el('timeline').querySelectorAll('.cursor'))c.style.left='min('+pct(t)+'%, calc(100% - 2px))';
 el('tickdetail').innerHTML=selection.map(d=>{
   const r=d.runs.find(r=>r[1]<=t&&r[2]>=t);
   return '<span><strong>'+wall(d)+'</strong><i class="'+r[0]+'"></i>'+runText(r)+'</span>'
 }).join('')
}
function corners(d){
 return [...Array(8).keys()].map(i=>d.lo.map((u,k)=>i&(1<<k)?d.hi[k]:u))
}
const allCorners=paths.flatMap(d=>corners(d));
function projection(az,elev,focus){
 const a=az*Math.PI/180,b=elev*Math.PI/180;
 const rotate=([x,y,z])=>[x*Math.cos(a)-y*Math.sin(a),
    (y*Math.cos(a)+x*Math.sin(a))*Math.sin(b)-z*Math.cos(b)];
 let pts=focus?selection.flatMap(d=>Object.values(d.frames).flatMap(f=>f.ring)):allCorners;
 if(!pts.length)pts=allCorners;
 const bounds=pts.map(rotate),xx=bounds.map(p=>p[0]),yy=bounds.map(p=>p[1]);
 const x1=Math.min(...xx),x2=Math.max(...xx),y1=Math.min(...yy),y2=Math.max(...yy);
 const scale=Math.min(416/Math.max(x2-x1,1),265/Math.max(y2-y1,1));
 function project(p){let [x,y]=rotate(p);return [240+scale*(x-(x1+x2)/2),152+scale*(y-(y1+y2)/2)]}
 return {project,rotate,scale};
}
function plot(d,s,view){
 const f=d.frames[s],{project,rotate,scale}=view;
 if(!f){
   let msg='There is no saved polygon for this observation.';
   if(s==='final'||s==='t220'){
     const t=s==='final'?300:220,run=d.runs.find(r=>r[1]<=t&&t<=r[2]);
     msg='At '+t+' the detectors recorded '+runText(run).toLowerCase()+'.';
   }
   return '<div class="empty"><h3>No loop-and-line snapshot</h3><p>'+msg+' Choose another observation to inspect geometry.</p></div>'
 }
 const pts=corners(d);
 const label=wall(d)+', '+frameName(s)+' at time '+fmt(f.t);
 const path=a=>'M'+a.map(pt=>project(pt).map(n=>n.toFixed(2)).join(',')).join(' L');
 let svg='<svg role="img" aria-label="'+safe(label)+'" viewBox="0 0 480 325"><title>'+safe(label)+'</title>';
 svg+='<path d="'+path([1,3,7,5].map(i=>pts[i]))+' Z" fill="#b9cff1" stroke="#5078b4" stroke-width="1.5" fill-opacity=".48"/>';
 for(let i=0;i<8;i++)for(let j of [1,2,4])if(!(i&j)&&(!(i&1)||j===1)){
    svg+='<path d="'+path([pts[i],pts[i|j]])+'" stroke="#89a3ad" stroke-width=".95" fill="none"/>'
 }
 function curve(points,closed,stroke,width,dash=''){
   return '<path d="'+path(points)+(closed?' Z':'')+'" stroke="'+stroke+'" fill="none" stroke-width="'+width+'" '+dash+' stroke-linejoin="round" stroke-linecap="round"/>'
 }
 if(el('ghost').checked&&s!=='pre'&&d.frames.pre)svg+=curve(d.frames.pre.ring,true,'#617786',1.8,'stroke-dasharray="4 4"');
 svg+=curve(f.line,false,'#b54224',2.5)+curve(f.ring,true,'#036960',3.2);
 svg+='<g transform="translate(42 42)"><circle r="38" fill="#fff" fill-opacity=".84"/>';
 for(const [i,label] of ['x','y','z'].entries()){
   const [x,y]=rotate([+(i===0),+(i===1),+(i===2)]),color=['#27529c','#175e58','#693c68'][i];
   if(Math.hypot(x,y)<.32)continue;
   svg+='<path d="M0 0 L'+(x*21)+' '+(y*21)+'" stroke="'+color+'" stroke-width="1.5"/><text x="'+(x*30)+'" y="'+(y*30+4)+'" font-size="14" font-weight="600" text-anchor="middle" fill="'+color+'">'+label+'</text>';
 }
 svg+='</g><g transform="translate(16 305)"><path d="M0 0 h'+scale*10+' M0 -4 v8 M'+scale*10+' -4 v8" stroke="#142d3f" stroke-width="1.5"/><text x="'+(scale*10+8)+'" y="4" font-size="13" fill="#142d3f">10 units</text></g></svg>';
 return svg
}
function paint(){
 const [d,e]=['left','right'].map(k=>selection.find(v=>v.code===el(k).value));
 const s=el('frame').value,focus=el('zoom').checked;
 const view=projection(+el('az').value,+el('elev').value,focus);
 el('av').textContent=el('az').value+'°';el('ev').textContent=el('elev').value+'°';
 const metric=(k,v)=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>';
 for(const [id,v] of [['A',d],['B',e]]){
   let f=v.frames[s];
   el('time'+id).textContent=f?'t = '+fmt(f.t):frameName(s);
   el('name'+id).textContent=v.name;
   el('geo'+id).innerHTML=plot(v,s,view);
   el('facts'+id).innerHTML=f?'<dl>'+metric('Loop length',fmt(f.length,2))+metric('Open length',fmt(f.open_length,2))+metric('Loop–line gap',fmt(f.vertex_gap,2))+metric('Length ratio¹',f.fraction_before==null?'—':fmt(f.fraction_before*100)+'%')+metric('Wall margin',fmt(f.wall_margin,2))+metric('Forward face','x = '+v.hi[0])+'</dl>':''
 }
 let f=d.frames[s],g=e.frames[s];
 el('change').textContent=f&&g?'B minus A   ·   Time '+sign(g.t-f.t)+'   ·   Loop length '+sign(g.length-f.length,2)+'   ·   Wall margin '+sign(g.wall_margin-f.wall_margin,2):'Direct geometry comparison needs a separate loop and an open line in both panels.';
 el('framing').textContent=(focus?'Loop focus can crop the box and the open line. ':'Full boxes share a common coordinate frame. ')+'Drag horizontally or use the sliders to rotate. Wall margin is the closest loop vertex to any face. The loop–line gap uses sampled vertices. ¹ Length as a percentage of that domain’s loop length immediately before first loss.';
}
function inputDrag(box){
 let drag=null;
 box.onpointerdown=e=>{
   if(e.button!==0||!box.querySelector('svg'))return;
   drag={x:e.clientX,y:e.clientY,a:+el('az').value,b:+el('elev').value};box.setPointerCapture(e.pointerId)
 };
 box.onpointermove=e=>{
   if(!drag)return;
   const next=Math.round(drag.a+(e.clientX-drag.x)*.6);
   el('az').value=((next+180)%360+360)%360-180;
   el('elev').value=Math.max(-90,Math.min(90,Math.round(drag.b-(e.clientY-drag.y)*.5)));
   paint()
 };
 box.onpointerup=box.onpointercancel=box.onlostpointercapture=()=>{drag=null};
}
el('modes').innerHTML=available.map(k=>'<button data-mode="'+k+'">'+modes[k]+'</button>').join('');
for(const b of el('modes').querySelectorAll('button'))b.onclick=()=>modeSet(b.dataset.mode);
el('family').onchange=changeFamily;el('series').onchange=choose;
el('tick').oninput=inspect;
for(const k of ['left','right'])el(k).onchange=()=>pair(k);
for(const k of ['az','elev','zoom','ghost','frame'])el(k).oninput=paint;
el('home').onclick=()=>{el('az').value='-25';el('elev').value='18';paint()};
for(const k of ['geoA','geoB'])inputDrag(el(k));
el('foot').textContent=paths.length+' domain runs plus the upper wall check   /   Dimensionless Gross–Pitaevskii model   /   Repeated preparations and meshes share two selected backgrounds. These simulations do not establish magnetic hopfion behavior.';
modeSet(mode);
</script>
</body>
</html>
'''


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    options.output.write_text(build(), encoding="utf-8")
