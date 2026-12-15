"""Build a deterministic local timeline viewer from the analysis tables and optional geometry."""
import argparse
import csv
import json
import math
from pathlib import Path

PATH = "case panel family mesh start stop first joined separate returns clear verified long10 end_state strictreturn".split()
RUN = "case sequence state start last span mid_duration censored confirmed max_gap clear".split()
TEXT = {"case", "panel", "family", "mesh", "state", "end_state", "snapshot", "component"}
PANELS = {"old_free", "old_pulse", "old_other", "new_coarse", "new_fine"}


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if missing := set(fields).difference(reader.fieldnames or []):
            raise ValueError((str(path), sorted(missing)))
        optional = (["end_ratio", "timing_halfwidth", "unknown"] if "panel" in fields 
                    else ["duration_min", "duration_upper", "clear_t", "transfer"])
        fields = fields + [k for k in optional if k in reader.fieldnames]
        for r in reader:
            row = {}
            for field in fields:
                val = r[field].strip()
                if field in TEXT:
                    row[field] = val
                elif val.lower() in {"", "nan", "unknown", "none", "na", "unresolved"}:
                    row[field] = None
                else:
                    x = float(val)
                    if not math.isfinite(x):
                        raise ValueError((field, val))
                    row[field] = int(x) if x.is_integer() else x
            yield row


def geometry():
    """Load optional native-step geometry relative to the program, including for temporary replay."""
    raw = Path(__file__).resolve().parent / "raw"
    curves, shape = raw / "curves.csv", raw / "shape.csv"
    if not curves.exists() or not shape.exists():
        return {}
    out = {}
    for item in rows(shape, "case snapshot t length fraction_before vertex_gap center_displacement acute_axis_deg".split()):
        case, snap = item.pop("case"), item.pop("snapshot")
        out.setdefault(case, {})[snap] = dict(**item, ring=[], line=[])
    for item in rows(curves, "case snapshot component i x y z".split()):
        pts = out[item["case"]][item["snapshot"]][item["component"]]
        if len(pts) != item["i"]:
            raise ValueError("Out-of-order curve vertices")
        pts.append([item[k] for k in "xyz"])
    for snapshots in out.values():
        if set(snapshots) != {"pre", "returning", "final"}:
            raise ValueError("Incomplete geometry")
        for s in snapshots.values():
            if len(s["ring"]) < 3 or len(s["line"]) < 2:
                raise ValueError("Missing curve")
            ring = s["ring"]
            length = sum(math.dist(a,b) for a,b in zip(ring,ring[1:]+ring[:1]))
            if abs(length - s["length"]) > 1.e-5:
                raise ValueError("Ring length disagrees with curve")
    return out


def build(folder):
    paths = {}
    for p in rows(folder / "paths.csv", PATH):
        if p["case"] in paths or p["panel"] not in PANELS or p["stop"] <= p["start"]:
            raise ValueError(p)
        paths[p["case"]] = dict(**p, runs=[])
    if not paths:
        raise ValueError("No cases")
    for r in rows(folder / "runs.csv", RUN):
        if r["state"] not in ("ring", "line", "unknown") or r["last"] < r["start"]:
            raise ValueError(r)
        paths[r.pop("case")]["runs"].append(r)
    for p in paths.values():
        r = p["runs"]
        r.sort(key=lambda z: z["start"])
        if (not r or r[0]["start"] != p["start"] or r[-1]["last"] != p["stop"]
                or any(a["last"] >= b["start"] for a, b in zip(r, r[1:]))):
            raise ValueError("Check timeline coverage for " + p["case"])
    data = json.dumps(list(paths.values()), ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    shapes = json.dumps(geometry(), ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    return PAGE.replace("/*SHAPES*/",shapes.replace("<", r"\u003c")).replace("/*DATA*/", data.replace("<", r"\u003c"))


PAGE = r'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<title>When does a loop return? · Vortex timelines</title>
<style>
:root{--ink:#102d40;--sub:#456073;--green:#036960;--soft:#e9f5f1;--ring:#78c4b9;--rust:#a3381f;--line:#c54a25;--rule:#ccdadc;--paper:#fff;--base:#f4f6f4;--serif:Georgia,'Times New Roman',serif}
*{box-sizing:border-box}
body{margin:0;background:var(--base);font:15px/1.5 system-ui,-apple-system,Arial,sans-serif;color:var(--ink);font-variant-numeric:tabular-nums}
main,header,footer{max-width:1520px;margin:auto;padding:0 clamp(14px,3vw,42px)}
body:before{content:'';display:block;height:5px;background:var(--green)}
header{padding-top:26px;padding-bottom:20px}
h1,h2,h3,p{margin:0}
h1{font:normal clamp(31px,4vw,48px)/1.2 var(--serif);letter-spacing:-.025em;margin:8px 0}
h2{font:normal 25px/1.24 var(--serif)}
h3{font-size:14px}
p{color:var(--sub)}
.eyebrow{display:flex;align-items:center;gap:10px;text-transform:uppercase;font-size:11px;font-weight:750;letter-spacing:.125em;color:var(--green)}
header p{max-width:880px;font-size:16px}
button,select{font:inherit;color:var(--ink);cursor:pointer}
button{background:white;border:1px solid var(--rule);border-radius:7px}
button:hover{background:var(--soft)}
button:focus-visible,summary:focus-visible,a:focus-visible,select:focus-visible,[tabindex]:focus-visible{outline:3px solid #075bb4;outline-offset:2px}
#tabs{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px}
#tabs button{font-weight:650;padding:8px 15px;font-size:14px}
#tabs button[aria-pressed=true]{background:var(--ink);border-color:var(--ink);color:white}
#scope{font-size:14px;max-width:1050px}
.sheet{background:var(--paper);border:1px solid var(--rule);border-radius:12px;min-width:0}
.overview{display:flex;align-items:stretch;flex-wrap:wrap;gap:12px;margin:16px 0}
.tally{flex:1 1 400px;padding:13px 16px}
.totals{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));margin-top:8px}
.totals div{padding:0 11px;border-left:1px solid var(--rule);display:flex;flex-direction:column}
.totals div:first-child{padding-left:0;border:0}
.totals strong{font-size:24px;font-weight:600;line-height:1.2}
.totals span{font-size:12px;color:var(--sub)}
.tally h3{color:var(--green)}
.tally p{font-size:12px;margin-top:8px}
.workspace{display:grid;grid-template-columns:minmax(0,1.92fr) minmax(320px,1fr);gap:15px;align-items:start}
.left{padding:18px 13px 12px;overflow:hidden}
.top{display:flex;align-items:center;gap:10px;justify-content:space-between;flex-wrap:wrap}
.small,.filters,.foot,.guide p,.note{font-size:13px}
.filters{display:flex;gap:12px;flex-wrap:wrap;margin:14px 0 8px;align-items:end}
.filters label{color:var(--sub);font-weight:600;display:flex;flex-direction:column;gap:4px}
select,.small{font-size:13px;border-radius:6px;background:#fff;border:1px solid #b5c8cd;min-height:35px;padding:5px 8px;font-weight:550}
.legend{display:flex;gap:6px 15px;align-items:center;flex-wrap:wrap;margin:13px 0;font-size:12px}
.legend span{display:inline-flex;align-items:center;gap:5px}
i{display:inline-block;width:20px;height:10px;border-radius:2px}
.ring{background-color:var(--ring)}
.line{background-color:var(--line);background-image:repeating-linear-gradient(125deg,transparent 0 5px,#7d240c55 5px 7px)}
.unknown{background:repeating-linear-gradient(45deg,#eef1f4 0 3px,#536b7a 3px 5px)}
.dash{border-left:2px dashed var(--ink);width:4px;height:14px}
.scroll{overflow:auto;padding:3px;max-height:72vh}
#tracks{min-width:510px}
.track{position:relative;display:grid;grid-template-columns:98px minmax(230px,1fr) 54px 54px 52px;align-items:center;gap:9px;width:100%;text-align:right;padding:7px 6px;line-height:1.25;font-size:12px;border:1px solid transparent;border-bottom:1px solid #e3e9e8;border-radius:3px}
.track>:first-child{text-align:left}
.track b{display:block;font-size:12px}
.track small{font-size:11px;color:var(--sub)}
.track[aria-pressed=true]{background:#e4f3f0;border-color:var(--green);box-shadow:inset 3px 0 0 var(--green)}
.track.mate{background:#eef3f8;border-left:3px solid #7d95a5}
.track.grid{color:var(--sub);font-size:11px;position:sticky;top:0;background:white;z-index:2;font-weight:650;padding-top:8px;padding-bottom:12px;border-bottom:1px solid var(--rule)}
.axis{position:relative;height:15px}
.axis span{position:absolute;top:0;transform:translateX(-50%)}
.bar{position:relative;display:block;height:19px;border-radius:4px;overflow:hidden;background:#e0e7e8}
.bar span{position:absolute;top:0;bottom:0}
.bar .mark{border-left:1.5px dashed var(--ink);z-index:1}
.bar .line,.bar .unknown{min-width:1px}
.group{font-size:11px;color:var(--green);font-weight:700;letter-spacing:.05em;text-transform:uppercase;padding:11px 6px 4px}
.foot{line-height:1.45;padding-top:10px}
#detail{padding:18px;position:sticky;top:12px;max-height:95vh;overflow:auto;scroll-margin:10px}
#detail h2{overflow-wrap:anywhere}
#detail h3{margin:16px 0 6px}
#detail .eyebrow{display:block;margin-bottom:7px;font-size:10px}
#detail .bar{height:23px}
.smalltext{font-size:12px}
.note{padding:11px 12px;border-left:3px solid var(--green);background:var(--soft);margin:12px 0;color:var(--ink)}
dl{margin:12px 0;line-height:1.4;font-size:13px}
dl div{display:flex;gap:10px;justify-content:space-between;border-bottom:1px solid #e2e8e8;padding:5px 0}
dt{color:var(--sub)}
dd{margin:0;text-align:right;font-weight:650}
.episode{border-left:4px solid var(--ring);padding:5px 0 5px 11px;margin:11px 0;font-size:13px}
.episode.joined{border-color:var(--line)}
.episode.doubt{border-color:#657d88}
.episode b{font-size:13px}
.episode p{margin-top:2px}
a{color:var(--green)}
.guide{display:grid;grid-template-columns:repeat(3,1fr);gap:24px;padding:20px;margin:16px 0}
.guide h3{margin-bottom:5px;color:var(--green)}
footer{padding-bottom:25px;font-size:12px;color:var(--sub)}
#back{display:none}
@media(max-width:1020px){.workspace{grid-template-columns:1fr}#detail{position:static;max-height:none}#back{display:inline} .scroll{max-height:62vh}}
@media(max-width:620px){header{padding-top:18px}header p{font-size:14px}.guide{grid-template-columns:1fr;gap:14px}.tally{padding:12px}.totals span{font-size:11px}.totals strong{font-size:21px}.totals div{padding:0 6px}#tabs button{font-size:13px;padding:8px 10px}.left{padding:13px 9px}.track{grid-template-columns:86px minmax(225px,1fr) 46px 52px 45px;gap:7px}#tracks{min-width:500px}.track>:first-child{position:sticky;left:0;z-index:1;background:inherit}.track b{font-size:11px}.overview{gap:8px}.group{position:sticky;left:0;width:max-content}}
@media print{body{background:white}.scroll,#detail{max-height:none;overflow:visible}.workspace{display:block}.filters,.small,#tabs,#back{display:none}.track,.tally,.episode{break-inside:avoid}.bar,i{print-color-adjust:exact}#tracks{min-width:0}}
#geometry{padding:20px;margin:16px 0}
#geometry h2{margin-top:8px}
#geometry .check{flex-direction:row;align-items:center;min-height:36px}
#geometry input{accent-color:var(--green)}
#geometry label:not(.check){display:grid;grid-template-columns:auto auto}
#geometry label:not(.check) input,#geometry select{grid-column:1 / 3}
#geometry output{text-align:right}
#views{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:16px}
#views svg{width:100%;display:block;background:#f1f7f6;border:1px solid var(--rule);border-radius:8px}
#views h3{margin-bottom:6px}
#views dl{margin:4px 0}
#viewlink{display:inline-block;margin-top:7px;font-size:14px;font-weight:600}
#viewlink[hidden]{display:none}
@media(max-width:850px){#views{grid-template-columns:1fr}#views article{max-width:500px;width:100%;margin:auto}}
</style>
</head>
<body>
<header>
<div class="eyebrow"><svg width="40" height="22" viewBox="0 0 40 22" aria-hidden="true"><ellipse cx="18" cy="11" rx="14" ry="6" transform="rotate(-17 18 11)" fill="none" stroke="currentColor" stroke-width="2"/><path d="M5 2L34 20" stroke="#ae3b20" stroke-width="2"/></svg>Synthetic vortex study &nbsp; / &nbsp; Connectivity over time</div>
<h1>When does a loop return?</h1>
<p>Follow an open vortex line and a closed ring. A separate loop can reappear, stay close to the line and join it again. The measurements distinguish a return in component count from a sustained gap.</p>
<a id="viewlink" href="#geometry" hidden>Compare reconstructed loops in three dimensions ↓</a>
</header>
<main>
<noscript>Enable JavaScript to view the interactive timelines. The replay package includes the underlying tables.</noscript>
<nav id="tabs" aria-label="Study groups"></nav>
<p id="scope"></p>
<section class="overview" id="overview" aria-label="Panel counts"></section>
<div class="workspace">
<section class="sheet left" id="map">
<div class="top"><h2>Observed connectivity</h2><span id="visible" class="smalltext" aria-live="polite"></span></div>
<div class="filters">
<label>Background<select id="family"></select></label>
<label>Show paths<select id="filter"><option value="all">All outcomes</option><option value="join">First join confirmed</option><option value="returned">Loop reappeared</option><option value="clear">Sustained gap after return</option><option value="repeat">More than one joined interval</option><option value="open">Joined at cutoff</option><option value="uncertain">Incomplete or unclear</option></select></label>
<button class="small" id="reset">Reset filters</button>
</div>
<div class="legend"><span><i class="ring"></i>Separate loop</span><span><i class="line"></i>Line only</span><span><i class="unknown"></i>Unresolved</span><span id="limit"><i class="dash"></i>t = 180</span></div>
<div class="scroll" tabindex="0" role="region" aria-label="Timeline rows, scroll to see all columns and cases"><div id="tracks"></div></div>
<p class="foot">Select a row to inspect its intervals. Joined time sums all line-only intervals in the displayed window. A loop visible at the end may have disappeared earlier. All times and distances use dimensionless model units.</p>
</section>
<aside class="sheet" id="detail" aria-label="Selected trajectory" aria-live="polite"></aside>
</div>
<section hidden id="geometry" class="sheet" aria-label="Three native-step snapshots">
<div class="eyebrow">Exploratory reconstruction &nbsp; / &nbsp; V2 and V6</div>
<h2>What changed when the loop returned?</h2>
<p class="foot">These three views share a fixed origin, scale and viewing angle. Rotate all three with the sliders. A visual overlap in projection can hide a gap in three dimensions.</p>
<div class="filters">
<label>Preparation and grid<select id="which"></select></label>
<label>Azimuth <output id="azv"></output><input id="az" type="range" min="-180" max="180" value="20"></label>
<label>Elevation <output id="elv"></output><input id="elev" type="range" min="-90" max="90" value="25"></label>
<button id="home" class="small">Reset angles</button>
<label class="check"><input type="checkbox" id="zoom" checked>Focus on loops</label>
<label class="check"><input type="checkbox" id="ghost" checked>Overlay earlier loop</label>
</div>
<div class="legend"><span><i style="background:var(--green)"></i>Closed loop</span><span><i style="background:var(--rust)"></i>Open line</span><span><i style="border-top:2px dashed #657d88;height:2px"></i>Loop before loss</span></div>
<div id="views"></div>
<p id="framing" class="foot"></p>
<p class="foot">Snapshots use the native solver cadence. A finer-grid time can differ by 0.1 from the timeline sampled every 0.2. The gap uses nearest reconstructed vertices. The center is weighted by arc length. Axis change uses the acute angle between vector-area axes. These measurements do not track material identity.</p>
</section>
<section class="guide sheet">
<div><h3>What the detector sees</h3><p>Two methods read the same sampled field. The teal state has one closed loop and one open line. The striped orange state has one open line and no separate loop. Agreement cannot establish the returning loop’s identity or rule out changes between samples.</p></div>
<div><h3>What counts as a return</h3><p>A confirmed transition must satisfy the transfer and proximity checks and last at least one unit. The stricter separation test requires a gap of at least two units for at least one unit after the loop returns. This leaves shape, circulation and the full field untested.</p></div>
<div><h3>What the timing means</h3><p>Span is measured from the first to the last sample in an interval. Bars divide time at the midpoint between successive states. The bracket assumes at most one switch between samples. A final interval still in progress is censored. Its eventual duration and subsequent outcome remain unknown.</p></div>
</section>
</main>
<footer>Offline viewer &nbsp; / &nbsp; Repeated grids and related trajectories share a background. Counts describe this experiment only. No magnetic material data are included.</footer>
<script>
'use strict';
const data=/*DATA*/;
const el=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=x=>Number.isFinite(x)?x.toFixed(1):'—';
const yn=x=>x===1?'Yes':x===0?'No':'Unresolved';
const end=s=>({line:'Line',ring:'Loop',unknown:'Unclear'}[s]||'Unclear');
const label=s=>({line:'Line only',ring:'Separate loop',unknown:'Unresolved'}[s]||'Unresolved');
const groups={new:'Matched pairs',old_free:'Earlier controls',old_pulse:'Earlier pulses',old_other:'Other earlier paths'};
const titles={new_coarse:'Primary grid',new_fine:'Finer grid',old_free:'Primary controls',old_pulse:'Primary pulses',old_other:'Additional paths'};
const notes={
 new:'Each background has two preparations that passed all ten matching checks on both grids at time 104. Compare a and b on the same grid, or the same preparation on both grids. The dashed mark separates the original horizon from the extension.',
 old_free:'Unforced trajectories from the earlier primary experiment, shown from 112 through 180. This window starts later and ends earlier than the new observations.',
 old_pulse:'Each earlier pulse started from an unforced field. Multiple timings and placements share the same initial conditions. Times in the case names indicate launch, with n for near and f for far.',
 old_other:'Earlier exploratory paths and numerical checks. They are shown separately because their selection and initial conditions differ from the primary experiments.'
};
const matches=(r,key)=>key==='new'?r.panel.startsWith('new_'):r.panel===key;
const available=Object.keys(groups).filter(k=>data.some(r=>matches(r,k)));
let panel=available[0],active=[],shown=[],pick=null;
const tests={all:()=>true,join:r=>r.verified===1,returned:r=>r.returns>0,clear:r=>r.clear===1,repeat:r=>r.runs.filter(x=>x.state==='line').length>1,open:r=>r.end_state==='line',uncertain:r=>r.verified===null||r.long10===null||r.runs.some(x=>x.state==='unknown')};
const names=rows=>[...new Set(rows.map(r=>r.family))].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
const pct=(r,t)=>100*(t-r.start)/(r.stop-r.start);
function tally(rows,title){
 const joined=rows.filter(tests.join),count=joined.filter(tests.returned).length,cleared=joined.filter(tests.clear).length;
 const nums=[[rows.length,'Paths'],[joined.length,'Verified joins¹'],[count,'Loop returned¹'],[cleared,'Gap sustained¹']];
 const missing=rows.filter(r=>r.verified===null).length;
 return '<article class="sheet tally"><h3>'+esc(title)+' &nbsp; · &nbsp; t = '+rows[0].start+'–'+rows[0].stop+'</h3><div class="totals">'+nums.map(([n,l])=>'<div><strong>'+n+'</strong><span>'+l+'</span></div>').join('')+'</div><p>¹ Paths counted once. Returns and sustained gaps follow a verified join. '+(missing?missing+' first verdicts unclear. ':'')+'Filters apply to the timeline below.</p></article>';
}
function bar(r){
 let html='<span class="bar" aria-hidden="true">';
 r.runs.forEach((e,i)=>{
 const prior=r.runs[i-1],next=r.runs[i+1],lo=prior?(prior.last+e.start)/2:r.start,hi=next?(e.last+next.start)/2:r.stop;
 html+='<span class="'+e.state+'" style="left:'+pct(r,lo)+'%;width:'+(pct(r,hi)-pct(r,lo))+'%"></span>';
 });
 if(r.stop>180&&r.start<180)html+='<span class="mark" style="left:'+pct(r,180)+'%"></span>';
 return html+'</span>';
}
function same(r){
 if(!r.panel.startsWith('new_'))return null;
 return data.find(x=>x.panel.startsWith('new_')&&x.panel!==r.panel&&x.family===r.family&&x.case.slice(0,-1)===r.case.slice(0,-1));
}
function axis(r){
 const a=r.stop>180?[r.start,130,155,180,200,r.stop]:[r.start,130,145,160,r.stop];
 return '<span class="axis">'+[...new Set(a)].filter(t=>t>=r.start&&t<=r.stop).map(t=>'<span style="left:'+pct(r,t)+'%">'+t+'</span>').join('')+'</span>';
}
function draw(){
 const f=el('family').value, test=tests[el('filter').value];
 shown=active.filter(r=>(f==='all'||f===r.family)&&test(r));
 el('visible').textContent=shown.length+' of '+active.length+' paths';
 const host=el('tracks');
 if(!shown.length){host.innerHTML='<p>No trajectories meet these filters.</p>';el('detail').innerHTML='<h2>No matching paths</h2><p>Change a filter to see the observations.</p>';return}
 const grid='<div class="track grid"><span>Case</span>'+axis(shown[0])+'<span>Joined</span><span>Returns</span><span>End</span></div>';
 let body='',group='';
 for(const r of shown){
  if(r.family!==group){group=r.family;body+='<div class="group">Background '+esc(group)+'</div>'}
  const id=data.indexOf(r);
  const desc=r.case+' on '+titles[r.panel]+', '+fmt(r.joined)+' time units joined, '+(r.returns??'unclear')+' confirmed returns, final observation '+label(r.end_state);
  body+='<button class="track row" id="path'+id+'" data-index="'+id+'" aria-pressed="false" aria-label="'+esc(desc)+'"><span><b>'+esc(r.case)+'</b><small>'+esc(r.panel==='new_coarse'?'Primary':r.panel==='new_fine'?'Fine':r.mesh)+'</small></span>'+bar(r)+'<span>'+fmt(r.joined)+'</span><span>'+(r.returns??'—')+'</span><span>'+end(r.end_state)+'</span></button>';
 }
 host.innerHTML=grid+body;
 host.querySelectorAll('button').forEach(b=>b.onclick=()=>choose(data[Number(b.dataset.index)],true));
 choose(shown.includes(pick)?pick:shown[0],false);
}
function choose(r,manual){
 pick=r;
 const twin=same(r),box=el('detail');
 el('tracks').querySelectorAll('button').forEach(b=>{
  const z=data[Number(b.dataset.index)];b.setAttribute('aria-pressed',String(z===r));b.classList.toggle('mate',z===twin);
 });
 const line=(k,v)=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>';
 let title='<div class="eyebrow">'+esc(titles[r.panel])+' &nbsp; / &nbsp; '+esc(r.family)+'</div><div class="top"><h2>'+esc(r.case)+'</h2><a id="back" href="#map">Back to paths ↑</a></div>';
 title+='<p class="smalltext">t = '+r.start+'–'+r.stop+' &nbsp; · &nbsp; '+esc(r.mesh)+'</p>';
 let words=r.verified===null?'The first event is unresolved. Check the raw intervals below.':r.verified===0?'No verified join was recorded in this window.':r.returns>0?r.clear===1?'A loop returned and reached the sustained gap criterion. Its identity and original shape remain uncertain.':'A loop reappeared. The sustained gap criterion was not confirmed before the cutoff.':'No confirmed return by the cutoff. A later separation remains possible.';
 if(r.strictreturn===0&&r.clear===1)words+=' The first return did not reach that gap before another join.';
 if(r.end_state==='line')words+=' The line-only interval was ongoing at the last observation.';
 let facts='<dl>'+line('First verified join',fmt(r.first))+line('First join spans ≥10',r.verified===1?yn(r.long10):'—')+line('Time joined',fmt(r.joined))+line('Time with a loop',fmt(r.separate))+(r.unknown>0?line('Unresolved time',fmt(r.unknown)):'')+(Number.isFinite(r.end_ratio)?line('Final / start loop length',(r.end_ratio*100).toFixed(1)+'%'):'')+line('Confirmed returns',r.returns??'—')+line('First return sustained a gap',r.returns>0?yn(r.strictreturn):'—')+line('Final observation',label(r.end_state))+'</dl>';
 let other='';
 if(twin){
    other='<h3>Same preparation on the other grid</h3><div class="top"><b class="smalltext">'+esc(twin.case)+'</b><button class="small" id="switch">View other grid</button></div>'+bar(twin)+'<p class="smalltext">'+fmt(twin.joined)+' units joined &nbsp; · &nbsp; '+(twin.returns??'—')+' returns &nbsp; · &nbsp; '+label(twin.end_state)+' at cutoff</p>';
 }
 const events=r.runs.map((e,i)=>{
    const status=e.state==='line'?'Join':e.state==='ring'&&i?'Return':'';
    const last=i===r.runs.length-1;
    let html='<div class="episode '+(e.state==='line'?'joined':e.state==='unknown'?'doubt':'')+'"><b>'+fmt(e.start)+'–'+fmt(e.last)+' &nbsp; '+label(e.state)+'</b><p>Sample span '+fmt(e.span)+' &nbsp; · &nbsp; Midpoint time '+fmt(e.mid_duration)+'</p>';
    if(status)html+='<p>'+status+(e.confirmed===1?' confirmed':' unconfirmed')+'</p>';
    if(e.state==='ring'&&i)html+='<p>Maximum gap '+(Number.isFinite(e.max_gap)?e.max_gap.toFixed(2):'—')+' &nbsp; · &nbsp; Sustained gap '+yn(e.clear)+'</p>';
    if(Number.isFinite(e.transfer))html+='<p>Transferred length / loop length '+(e.transfer*100).toFixed(1)+'%</p>';
    if(Number.isFinite(e.clear_t))html+='<p>Gap criterion reached at '+fmt(e.clear_t)+'</p>';
    if(Number.isFinite(e.duration_upper))html+='<p>Duration bracket '+fmt(e.duration_min)+'–'+fmt(e.duration_upper)+'</p>';
    if(e.censored||last)html+='<p>Ongoing at cutoff · duration incomplete</p>';
    return html+'</div>';
 }).join('');
 box.innerHTML=title+'<div class="note">'+esc(words)+'</div>'+bar(r)+facts+other+'<h3>Intervals in time order</h3>'+events+'<p class="foot">Short line-only observations remain visible even when a join fails confirmation.</p>';
 if(el('switch'))el('switch').onclick=()=>{
    if(!shown.includes(twin)){el('filter').value='all';pick=twin;draw()}else choose(twin,false);
    const b=el('path'+data.indexOf(twin));if(b){b.scrollIntoView({block:'nearest'});b.focus({preventScroll:true})}
    if(window.matchMedia('(max-width:1020px)').matches)box.scrollIntoView({block:'start'});
 };
 box.scrollTop=0;
 if(manual&&window.matchMedia('(max-width:1020px)').matches)box.scrollIntoView({block:'start'});
}
function activate(k){
 panel=k;pick=null;
 active=data.filter(r=>matches(r,panel)).sort((a,b)=>a.family.localeCompare(b.family,'en',{numeric:true})||a.case.localeCompare(b.case,'en',{numeric:true}));
 el('scope').textContent=notes[k];
 el('limit').style.display=active[0].stop>180?'':'none';
 el('tabs').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.key===k)));
 el('overview').innerHTML=[...new Set(active.map(r=>r.panel))].sort().map(p=>tally(active.filter(r=>r.panel===p),titles[p])).join('');
 el('filter').value='all';
 el('family').innerHTML='<option value="all">All backgrounds</option>'+names(active).map(n=>'<option value="'+esc(n)+'">'+esc(n)+'</option>').join('');
 draw();
 el('tracks').parentNode.scrollTop=0;
}
el('tabs').innerHTML=available.map(k=>'<button data-key="'+k+'" aria-pressed="false">'+groups[k]+'</button>').join('');
el('tabs').querySelectorAll('button').forEach(b=>b.onclick=()=>activate(b.dataset.key));
for(const key of ['filter','family'])el(key).onchange=draw;
el('reset').onclick=()=>{el('family').value='all';el('filter').value='all';draw()};
activate(panel);
const shape=/*SHAPES*/;
if(Object.keys(shape).length){
 el('geometry').hidden=false;
 el('viewlink').hidden=false;
 const order={pre:'Before loss',returning:'First reappearance',final:'Final sample'};
 const all=Object.values(shape).flatMap(x=>Object.values(x));
 const prepare=loops=>{
   const pts=all.flatMap(v=>loops?v.ring:v.ring.concat(v.line));
   const center=[0,1,2].map(i=>
    (Math.min(...pts.map(p=>p[i]))+Math.max(...pts.map(p=>p[i])))/2);
   const radius=Math.max(...pts.map(p=>Math.hypot(...p.map((x,i)=>x-center[i]))));
   return {center,scale:122/radius};
 };
 const world=prepare(false),focus=prepare(true);
 el('which').innerHTML=Object.keys(shape).sort().map(n=>'<option value="'+esc(n)+'">'+esc(n)+' · '+(n.endsWith('f')?'Finer':'Primary')+'</option>').join('');
 function paint(){
   const n=el('which').value, frames=shape[n], a=+el('az').value*Math.PI/180,b=+el('elev').value*Math.PI/180;
   const {center,scale}=el('zoom').checked?focus:world;
   el('azv').textContent=el('az').value+'°';
   el('elv').textContent=el('elev').value+'°';
   el('framing').textContent=el('zoom').checked?'Loop focus keeps the same scale across all cases and may crop the open line. Uncheck it to see the whole line.':'The full extents of all three curves are in view. Each snapshot uses the same scale across all cases.';
   function project(p){
     const [x,y,z]=p.map((x,i)=>x-center[i]);
     return [(160+scale*(Math.cos(a)*y-Math.sin(a)*x)).toFixed(2),(139-scale*(Math.cos(b)*z-Math.sin(b)*(Math.cos(a)*x+Math.sin(a)*y))).toFixed(2)].join(',');
   }
   function trace(pts,closed,stroke,width,dash=''){
      return '<path d="M'+pts.map(project).join(' L')+(closed?' Z':'')+'" fill="none" stroke="'+stroke+'" stroke-width="'+width+'" stroke-linecap="round" stroke-linejoin="round" '+dash+'/>';
   }
   const len=scale*10,metric=(k,v)=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>';
   el('views').innerHTML=Object.entries(order).map(([key,title])=>{
      const f=frames[key],alt=title+' · t = '+fmt(f.t);
      let svg='<svg role="img" aria-label="'+alt+' · open line and separate loop, vertex gap '+f.vertex_gap.toFixed(2)+'" viewBox="0 0 320 295"><title>'+alt+'</title>';
      if(key!=='pre'&&el('ghost').checked)svg+=trace(frames.pre.ring,true,'#657d88',1.7,'stroke-dasharray="4 4"');
      svg+=trace(f.line,false,'#a3381f',2.3)+trace(f.ring,true,'#036960',2.8);
      svg+='<g stroke="#102d40" stroke-width="1.4"><path d="M14 276 h'+len+' M14 272 v8 M'+(14+len)+' 272 v8"/></g><text x="'+(22+len)+'" y="280" fill="#102d40" font-size="11">10 units</text></svg>';
      return '<article><h3>'+alt+'</h3>'+svg+'<dl>'+metric('Loop length',f.length.toFixed(2))+metric('Share of earlier length',(100*f.fraction_before).toFixed(1)+'%')+metric('Vertex gap',f.vertex_gap.toFixed(2))+metric('Center displacement',f.center_displacement.toFixed(2))+metric('Axis change',fmt(f.acute_axis_deg)+'°')+'</dl></article>';
   }).join('');
 }
 for(const k of ['which','zoom','ghost','az','elev'])el(k).oninput=paint;
 el('home').onclick=()=>{el('az').value=20;el('elev').value=25;paint()};
 paint();
}
</script>
</body>
</html>
'''


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(build(args.folder), encoding="utf-8")
