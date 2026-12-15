"""Self-contained HTML. Uses static, native disclosures and vector graphics."""
import csv,sys,math
from pathlib import Path
from engine import read
import numpy as np
P=Path(__file__).resolve().parent
c,sets,maps,raw,settle=[read(P/'data'/(f+'.csv')) for f in ('curves','balance','maps','actual','settling')]
names={'U':'Undisturbed','D':'Half only','S':'Half + vulnerable','H':'Half + healthier','W':'Full at weakest'}
colors={'U':'#516275','W':'#8c5a95','S':'#046d65','H':'#bd5025','D':'#284959'}
def label(k):return f'<b style="color:{colors[k]}">{names[k]}</b>'
def num(v):return f'{v:+.2f}'.replace('-','−')
def text(x,y,content,align='middle',sz=13):
    return f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{sz}" fill="#355267">{content}</text>'
def svg(w,h,title):
    return f'<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="{title}" viewBox="0 0 {w} {h}"><title>{title}</title>'
def curve(b):
    z={}
    for arm in names:
        a=[float(y['deficit']) for y in c if y['block']==b and y['arm']==arm and int(y['t'])>=60]
        z[arm]=np.r_[0.,np.cumsum((np.asarray(a[:-1])+a[1:])*500)]
    n=len(z['S'])-1
    vals={a:v-z['D'] for a,v in z.items() if a!='D'}
    limit=math.ceil(max(np.max(abs(r)) for r in vals.values())/2)*2
    X=lambda j:55+j*596/n
    Y=lambda v:117-v*91/limit
    f=svg(690,249,'Accumulated difference from the half dose at the weakest site')
    for h in [-limit,-limit/2,0,limit/2,limit]:
        f+=f'<path d="M55 {Y(h)} H651" stroke="{("#98aab3" if h==0 else "#dfe9ec")}"/>'+text(46,Y(h)+4,f'{h:g}','end')
    for j in range(0,n+1,5):f+=text(X(j),232,60+j)
    if n>20:f+='<path d="M353 16 V211" stroke="#7b8c9b" stroke-dasharray="3 4"/>'+text(359,15,'80','start',11)
    for a,v in vals.items():
        coords=' '.join(f'{X(j):.2f},{Y(r):.2f}' for j,r in enumerate(v))
        extra='stroke-dasharray="6 4"' if a in 'WU' else ''
        f+=f'<polyline points="{coords}" fill="none" stroke="{colors[a]}" stroke-width="2.7" {extra}/>'
        for j,r in enumerate(v):
            f+=f'<circle cx="{X(j):.2f}" cy="{Y(r):.2f}" r="4" fill="black" fill-opacity="0"><title>{names[a]}, t={j+60} · {num(r)}</title></circle>'
        q=next(y for y in sets if y['block']==b and y['start']=='60' and int(y['stop'])==n+60)
        assert abs(v[-1]-(float(q[a])-float(q['D']))*1000)<1e-9
    return f+'</svg>'
def heat(b,k):
    arr=[r for r in maps if r['block']==b and r['arm']==k]
    h=143 if len(arr)==21 else 240
    z=svg(540,h+56,names[k]+' minus half alone')
    base=np.array([242,246,246]);teal=np.array([0,115,102]);rust=np.array([189,70,24])
    rects={}
    for i,row in enumerate(arr):
        r=h/len(arr)
        for j in range(48):
            value=float(row['bin'+str(j)])
            a=min(1,abs(value)/.018)
            rgb=tuple(np.rint(base+(teal-base if value<0 else rust-base)*a).astype(int))
            rects.setdefault('#%02x%02x%02x'%rgb,[]).append(f'M{46+10*j} {34+r*i:.1f}h10.1v{r+.2:.1f}h-10.1Z')
        if i%10==0:z+=text(39,34+(i+.5)*r+4,i+60,'end')
    for col,cmds in rects.items():z+=f'<path fill="{col}" d="'+''.join(cmds)+'"/>'
    for i,name in enumerate(['Healthier','Weak','Next']):
        x=166+60*i
        z+=text(x+30,19,name,sz=12)+f'<path d="M{x+3} 28 h54" stroke="#405b70" stroke-width="2"/>'
    for j in (0,12,18,24,30,48):
        v=(int(arr[0]['first'])+j*5)%240
        z+=text(46+j*10,h+50,v)
    return z+'</svg>'
def block(b,first):
    h=5/int(b[1:3]);wide=b[1:3]=='12'
    t=f'−{b[3:]}° &nbsp;·&nbsp; h = {h:.4f}'
    f=f'<details {"open" if first else ""}><summary>{t}<small>Through {100 if wide else 80}</small></summary><article>'
    f+='<h2>How much did the second half change?</h2><p>Each cell compares the full interval against half alone. Positive values mean more accumulated geometric deterioration.</p><div class="scroll"><table><thead><tr><th>Window</th>'+''.join('<th>'+label(k)+'</th>' for k in 'SHWU')+'</tr></thead><tbody>'
    for q in sets:
        if q['block']!=b:continue
        f+='<tr><th>'+q['start']+'–'+q['stop']+'</th>'+''.join('<td>'+num(100*(float(q[k])/float(q['D'])-1))+'%</td>' for k in 'SHWU')+'</tr>'
    f+='</tbody></table></div><h2>Accumulated difference from half alone</h2><p>Integrated loss difference × 1,000 since time 60. Below zero means less loss. The dashed curves are reference cases. Time runs left to right.</p>'
    f+='<div class="legend">'+' '.join(label(k) for k in 'SHWU')+'</div>'+curve(b)
    f+='<h2>Where did deterioration increase?</h2><p class="key"><b style="color:#b34016">Rust shows more loss</b> and <b style="color:#006e61">teal shows less</b> than half alone. Time runs down. The horizontal axis wraps around the ring, beginning and ending at the same geometric label.</p><div class="maps">'
    for k in 'SH':f+='<div><h3>'+label(k)+'</h3>'+heat(b,k)+'</div>'
    f+='</div><p class="note">Each tile averages five consecutive labels at one time point. Colors saturate at ±0.018 log units. The two splits use the same color scale. “Next” identifies the predicted vulnerable neighbor.</p>'
    f+='<h2>Delivery and settling</h2><div class="scroll"><table><tr><th>Condition</th><th>Inflow duration</th><th>Pattern spread</th><th>Shift</th></tr>'
    for k in 'DSHW':
        a=next(x for x in raw if x['block']==b and x['arm']==k)
        g=next((x for x in settle if x['block']==b and x['arm']==k),None)
        f+='<tr><td>'+label(k)+'</td><td>'+a['simultaneous']+'</td>'+''.join('<td>'+(f"{100*float(g[key]):.1f}%" if g else '—')+'</td>' for key in ('spread','shift'))+'</tr>'
    f+='</table></div><p class="note">Inflow duration is the longest simultaneous positive episode above control at every assigned site in both measurement frames. The settling limits are 10% for spread and 5% for shift. A dash means the run ended before that test.</p></article></details>'
    return f
order=sorted({r['block'] for r in sets},reverse=True)
html=(P/'shell.html').read_text().replace('__BLOCKS__',''.join(block(b,i==0) for i,b in enumerate(order)))
assert 'NaN' not in html and 'undefined' not in html
Path(sys.argv[1]).write_text(html)
