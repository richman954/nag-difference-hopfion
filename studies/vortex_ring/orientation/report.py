"""Produce a standalone evidence note and its deterministic figure."""
import numpy as np
from pathlib import Path
import prep as p
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from io import BytesIO
from base64 import b64encode
from html import escape
R=Path('results')
read=lambda s:p.read(R/(s+'.csv'))
c=[r for r in read('contrasts') if r['second']=='transverse' and r['scope']=='center' and r['t']!='pre']
d=read('decomposition')
times=[int(r['t']) for r in c]
colors=['#00786f','#cc5719','#244a86','#894f85']
ink='#162d3b';muted='#526978'
with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.edgecolor':'#b5c5c9','text.color':ink,'xtick.color':muted,'ytick.color':muted,
 'axes.labelcolor':muted,'font.family':'DejaVu Sans'}):
    fig,axes=plt.subplots(1,2,figsize=(11.6,4.25),dpi=155)
    fig.subplots_adjust(left=.065,right=.98,bottom=.215,top=.78,wspace=.24)
    l,r=axes
    l.set_title('The alignment contrast fades',weight='bold',loc='left',pad=27,fontsize=14)
    r.set_title('A gradient difference remains',weight='bold',loc='left',pad=27,fontsize=14)
    for ax,caption in zip(axes,['Parallel minus transverse • squared alignment','Transverse minus parallel • directional strength q']):
        ax.text(0,1.045,caption,transform=ax.transAxes,color=muted,fontsize=10)
        ax.grid(axis='y',color='#e2e9ec');ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=6);ax.axhline(0,color='#96a8b2',lw=.9)
        ax.set_xticks(times,labels=['88+','92','96','100','104'])
        ax.set_xlim(86.8,105.2);ax.axvspan(91.15,92.85,color='#f2e7d8',zorder=-2,lw=0)
    l.set_ylim(-.07,1.07);l.set_yticks([0,.25,.50,.75,1])
    l.axhline(.25,ls='--',lw=1,color='#7c8a93')
    l.text(104.9,.29,'Screening threshold',ha='right',fontsize=9,color=muted)
    r.set_ylim(-.24,.28);r.set_yticks([-.2,-.1,0,.1,.2])
    for i,g in enumerate('ctfx'):
        v=[float(x['contrast_'+g]) for x in c]
        w=[float(x['delta_q']) for x in d if x['mesh']==g]
        for ax,data in zip(axes,[v,w]):
            ax.plot(times,data,marker='os^D'[i],ms=6-i*.35,lw=1.4,alpha=.9,color=colors[i],
                 markerfacecolor='white',markeredgewidth=1.35,label=['Primary','Half time step','Finer','Finest'][i])
    l.annotate('Both axes resolved again',xy=(96,0),xytext=(95,.55),fontsize=9,
       arrowprops={'arrowstyle':'->','color':muted,'connectionstyle':'arc3,rad=.22'})
    r.text(104.8,.095,'At 104 the size of each\ngradient explains nearly\nall of the difference.',ha='right',fontsize=9)
    fig.legend(*l.get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.5,.012),fontsize=10)
    png=BytesIO();fig.savefig(png,format='png',metadata={'Software':'Orientation development screen'})
    plt.close(fig)
if __name__=='__main__' and '--preview' in __import__('sys').argv:
    Path('/tmp/orient_plot.png').write_bytes(png.getvalue())
    raise SystemExit()
def table(cols,rows):
    return '<div class="sc"><table><thead><tr>'+''.join('<th>'+escape(str(a))+'</th>' for a in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+escape(str(a))+'</td>' for a in row)+'</tr>' for row in rows)+'</tbody></table></div>'
mae=read('audit_joined_mae')
gains=table(['At t = 180','Primary','Finer'],[[label]+[f"{100*(1-float(r[key])/float(r['J'])):.2f}%" for r in mae if r['cohort']==cohort] for label,cohort,key in [
 ('Original eligible paths','declared','JA_residual'),('Five complete families','complete','JA_residual'),
 ('Same five, original log A scale after clipping','complete','same_cap_raw_scale')]])
def span(x,n):
    return f'{min(x):.{n}f} to {max(x):.{n}f}'
def ss(x):return {k:float(v) for k,v in x.items() if k.startswith('contrast_')}
def qvals(t,k):return [float(r[k]) for r in d if r['t']==t]
early=table(['Time','Alignment difference','Both axes resolved?','Difference in q'],[[f"{r['t']}+" if r['t']=='88' else r['t'],span(ss(r).values(),6),
  'No' if r['t']=='92' else 'Yes',span(qvals(r['t'],'delta_q'),5)] for r in c])
q=read('quality')
graphs=table(['Preparation','One ring and one line','Ambiguous','Extra loop','Settings passing'],[[a.capitalize(),*[sum(int(r[k]) for r in q if r['arm']==a) for k in ('separate','ambiguous','other','passes')]] for a in ('free','parallel','transverse','magnitude')])
note="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Can we isolate a weak direction in a vortex?</title>
<style>
*{box-sizing:border-box}body{background:#f1f5f5;color:#162d3b;font:17px/1.55 system-ui,sans-serif;margin:0}main{max-width:1020px;margin:22px auto;background:white;padding:5%;border-top:6px solid #00786f}
small,.note,figcaption{color:#526978;font-size:.89em}small{font-weight:660;letter-spacing:.07em}h1,h2{line-height:1.13;letter-spacing:-.028em}h1{font-size:clamp(30px,5vw,48px);margin:16px 0}h2{font-size:1.48em;margin:1.55em 0 .5em}p{margin:.65em 0 1em}.lead{font-size:1.15em}
section{border-top:1px solid #dfe7e9;margin-top:2em}section h2{margin-top:1.1em}
aside{border-left:4px solid #00786f;background:#eaf5f3;padding:16px 20px;margin:1.2em 0}
figure{margin:22px 0}img{display:block;width:100%;min-width:650px}table{font-size:.89em;width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap}
td,th{text-align:right;border-bottom:1px solid #dee8ea;padding:10px}td:first-child,th:first-child{text-align:left}th{background:#eaf2f3}tr:last-child td{font-weight:620}.sc{overflow-x:auto}b{color:#006b62}details{margin:.9em 0}summary{cursor:pointer;color:#006b62;font-weight:bold}code{font-size:.91em}li{margin-bottom:8px}
@media print{main{margin:0;padding:0}body{background:white;font-size:11pt}figure,table,aside{break-inside:avoid}h2{break-after:avoid}img{min-width:0}.sc{overflow:visible}}
</style><main>
<small>SYNTHETIC VORTEX STUDY &nbsp; / &nbsp; 15 DEC 2026 &nbsp; / &nbsp; DEVELOPMENT</small>
<h1>Can we isolate a weak direction in a vortex?</h1>
<p class="lead">We could turn the weak axis through 90° at a chosen point without changing either gradient strength there. The contrast faded, the surrounding field differed, and the point never met the recovery rule by the observation cutoff.</p>
<aside><strong>Decision • Stop before the response experiment.</strong> All four numerical settings failed the required comparison. Whether orientation changes the duration or reversibility of a reconnection remains open.</aside>
<h2>What the old experiment actually varied</h2>
<p>We reconstructed the local gradient tensor from the retained three-dimensional fields for seven eligible backgrounds, two pulse signs and two grids. Before either pulse, mean squared alignment of the weak axis with transverse separation ranged from <b>0.9954 to 0.9990</b> across the 14 initial arcs. At the cutoff it ranged from <b>0.9942 to 0.9988</b> across 28 arcs. A value of 1 means parallel, and 0 means perpendicular.</p>
<p>The largest difference between opposite signs in the same background and grid was <strong>0.000658</strong>. For each sign, the two grids agreed on the nearest 30-sample window. All 420 paired arc positions at 104 passed the two-grid measurement checks. The largest weak-axis discrepancy was 3.01°. Switching from a line segment to the nearest sampled line vertex changed a mean alignment by at most 0.000160. Alignment with <em>relative velocity</em> ranged from 0.095 to 0.694. Separation and velocity answer different questions.</p>
<p class="note">For an exact zero, multiplying the field by a smooth phase rotates both gradient rows together. This preserves the spatial tensor instantaneously. Small nonzero differences in sampled data can arise from the grid, core fitting and registration. Later evolution can change the tensor.</p>
<section><h2>A direct attempt to turn the axis</h2>
<p>We took one development background, N1, and fixed the target at label 9 in the original 30-point encounter arc. At time 88 we compared a free clone, a parallel weak axis, a perpendicular weak axis and a 25% increase in anisotropy with the weak axis parallel. The same four preparations ran on three grids and a separate time-step check. Each branch stopped at 104. We retained measurements after uncertain frames for diagnosis only. An uncertain frame disqualifies the branch from response testing.</p>
<figure><div class="sc"><img alt="Squared alignment contrast starts close to one and is close to zero at 96 and 104. The directional gradient difference changes sign twice. Time 92 is shaded as unresolved." src="data:image/png;base64,FIGDATA"></div>
<figcaption>Four numerical settings repeat one background. Lines connect observations. The shaded time failed the weak-axis resolution check in the transverse preparation. The directional quantity q remains defined there, with sizeable variation across grids. The different subtraction orders make the intended initial contrast positive in each panel.</figcaption></figure>
TIMETABLE
<p class="note">Ranges span numerical settings. At 88+ we measured immediately after preparation. Entries refer to the center tracked by geometry, without assuming material identity. A resolved axis means that it passed the development checks below. A physical comparison requires additional checks.</p>
<p>At 92 the smaller eigenvalue gap in the transverse arm was only 1.76 times the observed tensor discrepancy. Our threshold was greater than twice that discrepancy. At 96 both axes passed again, but the signed alignment difference already changed sign across settings. At 104 the axes were only <strong>0.28° to 0.32° apart</strong>. The timing of the change between checkpoints remains uncertain.</p>
<h2>Why the remaining signal can mislead</h2>
<p>Let D contain the spatial gradients of the real and imaginary field components, G = DᵀD, and e be the unit separation vector projected into the plane normal to the ring. The weaker transverse axis is v₂. Write a = (v₂ · e)². The directional strength has the exact decomposition</p>
<aside><strong>q = eᵀGe = (1 − a)σ₁² + aσ₂².</strong></aside>
<p>At 104 the perpendicular preparation still had larger q by 0.01684 to 0.01940. In a retrospective symmetric decomposition, the absolute alignment term was <b>under 0.1% of the absolute difference</b> on every setting. The two gradient strengths had changed. A persistent difference in q alone would give a misleading impression of persistent orientation.</p>
<p class="note">For the difference from parallel to transverse, use mean alignment to weight the changes in σ₁² and σ₂². Multiply the negative change in alignment by the mean squared-scale gap. These two terms sum exactly to the change in q. This is arithmetic attribution across two states with different histories. It cannot establish causation.</p></section>
<section><h2>Why the preparation failed</h2>
<ul>
<li><strong>Point versus arc.</strong> At the exact original center both |Δ log J| and |Δ log A| relative to the starting state were below 5 × 10⁻⁸ for both orientations. Across the nearest arc, the mismatch in mean log σ₂ was already 3.69 to 4.46 times the tolerance immediately after preparation. The ten-variable comparison failed on every setting at every subsequent observation.</li>
<li><strong>Equal work left unequal fields.</strong> All modified arms received 8.3 units of discrete energy within 10⁻⁷. This is 20.75 times N1’s original 0.4-unit pulse. Relative to the initial field, integrated density changed by +0.024 to +0.110 for parallel and −7.772 to −7.647 for transverse. RMS current changes over affected links were 0.121–0.123 and 0.070–0.072 respectively. The core plateau preserved link currents up to rounding. The tapered outer region did not.</li>
<li><strong>Recovery was absent at the target.</strong> All eight orientation runs showed a dip in log J. None of the target points or the original 30 tracked labels in those runs met the rebound criterion. The magnitude comparison raised local gradient energy density by 0.0356–0.0366 at fixed J. It failed the closing-speed match at 92 even after removing the smaller-scale tolerance.</li>
</ul>
GRAPHTABLE
<p class="note">Both graph methods found a ring and a line in all 16 immediate states. The table covers 2,240 later sampled frames through 104. No join was verified. In the transverse arm at t = 89.5 on the finer grid, the two readers found a second loop with four vertices and diameter 0.33 grid cells. A short rerun reproduced the sparse fields at 89.4, 89.5 and 89.6 byte for byte. The neighboring frames had just one loop. The extra loop remains unresolved. The 35 other uncertain frames had ambiguous graph readings. Neither category counts as verified recovery.</p>
<p class="note">The smallest measurable ring clearance exceeded 33 units. This does not exclude boundary reflections. At 104 the largest absolute mass drift was 5.144 units or less, falling below 0.002 after removal of the corresponding free drift. Maximum absolute sampled energy drift at 90, 100 and 104 was 0.082. The observed mass imbalance greatly exceeds the control-subtracted mass drift.</p></section>
<section><h2>What survives the forecast review</h2>
<p>We independently refit the earlier joined-time models from 78 training rows in 40 families. All 84 archived predictions for the three main comparisons agreed to within 5 × 10⁻¹¹. The table shows percentage reductions in family-weighted mean absolute error relative to geometry, motion and J.</p>
GAINTABLE
<p>The last row keeps the residual clipping rule, then restores the original log A scale relative to the training data. Standardizing a residual 12.14 times smaller changes the effective ridge penalty. With equivalent penalties and no clipping, the two parameterizations produced the same predictions to within 4.3 × 10⁻¹³. The last two rows are retrospective sensitivity checks. An independent transfer test is still needed.</p>
<p>Through 240, all 12 scorable primary and 8 scorable finer joined paths returned to a one-ring, one-line configuration by 95.2 time units after their own join. All satisfied the sustained-return rule by lag 115.2. The common observation time after that criterion was just 13.4 units. These records overlap across grids and pulse signs. Four finer paths were unscorable. The component counts do not prove the original loop survived, or that recovery was permanent.</p></section>
<section><h2>The next useful comparison</h2>
<p>First identify a state that passes the local dip and rebound rule with a resolved axis. Clone that exact field into an untreated control and two equal-work challenge arms, parallel and perpendicular to the measured axis. Check local forcing, motion, numerical stability and boundary clearance before comparing the same post-challenge interval. Count ineligible states. Directional sensitivity of that field would still need a separate test against ordinary encounter geometry.</p>
<details open><summary>Measurement and numerical rules</summary>
<p>J = σ₁σ₂ and A = σ₁/σ₂, with σ₁ ≥ σ₂ &gt; 0. Local gradient energy density at a zero is J(A + 1/A)/2. Compute e from the closest point of the piecewise linear open line, subtracting the tangent component, then normalize. Evaluate each point before averaging. The moving arc is the 30 of 240 consecutive ring samples with lowest mean distance to sampled line vertices. We also track the starting arc by adjacent normal projection. Core Jacobians are interpolated before diagonalization. Scalar rebound uses within-grid interpolation of logarithms.</p>
<p>Require the smaller gap from σ₂² to either neighboring eigenvalue to exceed twice the largest pairwise operator-norm difference in G. Require projected separation to exceed twice its vector discrepancy, axis variation at most 10°, and registration error at most half the finest spacing. The initial orientation contrast target is 0.9. Later we require at least 0.25, consistent sign and a difference exceeding cross-setting drift. These are empirical screens. They provide no continuum error guarantee.</p>
<p>Log J must fall at least 0.005 below its pre-intervention value at 92, 96 or 100, rise from that low and finish no more than 0.005 below baseline at 104. The local preparation uses a positive-definite determinant-one transformation of the two field components and an energy-balancing phase. It is constant within radius 2.6 and tapers to identity at 4. The domain is a reflecting 90-unit cube. The four (spacing, time step) settings were (5/7, 0.2), (5/7, 0.1), (5/8, 0.1) and (5/9, 0.1).</p>
</details>
<p class="note">The late outcomes here come exclusively from archived measurements. New work stops at 104, with one additional two-unit diagnostic rerun. There are no new independent backgrounds, magnetic measurements, calibrated lifetimes or verified mechanisms for magnetic hopfions.</p></section></main></html>"""
note=note.replace('FIGDATA',b64encode(png.getvalue()).decode()).replace('TIMETABLE',early).replace('GAINTABLE',gains).replace('GRAPHTABLE',graphs)
(R/'Orientation_screen.html').write_text(note,encoding='utf8')
