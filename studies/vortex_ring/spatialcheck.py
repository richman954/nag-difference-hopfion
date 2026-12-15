"""Independent spatial forecast audit. Inputs are raw/*_early.npz only.

Usage: python -B spatialcheck.py [--test | N66U ...]. A run with no arguments
checks all available archives. No topology, transport or post-cutoff files are read.

spatial_audit.csv has one row per run and threshold. O denotes the original
arc, N the forecast neighbor and F the other immediate neighbor. All starts
are inclusive, zero-based time-48 labels on a ring of 240. Each arc contains 30
consecutive labels, wrapping at the seam. The direction sign is relative to
the solver's orientation. Reversing orientation maps start k to (240-k-30)%240.
slope_* is mean log J change per unit fitted from times 38..48. A slope tie
would use the forward neighbor per design. Every actual forecast must be
invariant under physical reversal of the indexing direction.

First, second and third starts give the earliest persistent competing chain,
weakest mean J at confirmation first, then weakest among its eligible
predecessors backwards. Onset is backdated by two from confirmation.
n_starts counts *all* viable first windows, including non-tied candidates.
n_tied_first counts equally weak starts within 1e-12 log units of the
selected start. hits_N and hits_F count all viable starts sharing at least 15
labels with each neighbor. min/max overlap capture localization uncertainty.
fixed_* is onset for a stationary 30-label window persisting two units.
own_onset_N and own_onset_F relax the stationary comparison by dropping
the contrast to O. They still require a declining slope, a deficit greater than
the given threshold from the same window’s 46..48 baseline, and persistence
for three consecutive integer observations after 48. These are exploratory
checks of when loss is visible locally, distinct from becoming worse than O.
The joint margin (pct) is the smaller of the two percent deficits against O
now and the window's own 46..48 reference. A larger signed margin denotes
deeper deterioration. delta_margin_pp is N minus F in percentage points.
rank_* is descending joint margin among 181 starts disjoint from O,
including nondeclining starts so every neighbor can be ranked. Rank 1 is
largest. Ranks with ties within 1e-11 percentage points share the best rank.
Column names ending in _onset refer to the first sample in the selected chain.
Blanks mean no qualifying observation by cutoff. A hit requires at least 15/30.

spatial_path.csv is independent of threshold selection. For every integer
reading 49..60 it gives signed margins, slopes, and ranks of the N and F
windows. own and vs_O are the two components of the joint margin. Differences
vs the 0.5 percent threshold are in percentage points. The closure criterion
requires a strictly negative slope and both margins strictly above threshold.
No alternative window is substituted back into a forecast.
"""
from pathlib import Path
import csv
import sys
import numpy as np
from tracking import sample,track

P=Path(__file__).resolve().parent
L=240
W=30
I=np.arange(L)
WINDOWS=(I[:,None]+np.arange(W))%L
TIMES=np.arange(49,61)
THRESHOLDS=(0.,.5,1.)
TOL=1e-11

def dist(k):
    return np.abs((I-k+L//2)%L-L//2)

# A directly enumerated graph of permissible 15-label shifts at each step.
ADJ=(I[:,None]+np.arange(-15,16))%L

def overlaps(k):
    return np.maximum(W-dist(k),0)

def reverse(k):
    return (L-k-W)%L if k is not None else None

def profiles(logs):
    # Per-window log means and slopes on rows t=48 to 60.
    a=np.mean(logs[:,WINDOWS],axis=-1)
    fit=np.stack([np.arange(-5,6)@a[j:j+11]/110 for j in range(len(a)-10)])
    return a,fit

def forecast(logs):
    # Require a prefix only, no opportunity to see the future.
    assert logs.shape==(11,L)
    a,fit=profiles(logs)
    keep=fit[0]<0.
    assert np.any(keep)
    k=int(np.argmin(np.where(keep,a[-1],np.inf)))
    left,right=(k-W)%L,(k+W)%L
    sign=-1 if fit[0,left]<fit[0,right] else 1
    n,f=(k+sign*W)%L,(k-sign*W)%L
    return dict(O=k,N=n,F=f,direction=sign,slope_N=fit[0,n],slope_F=fit[0,f],
                slope_tie=int(abs(fit[0,left]-fit[0,right])<1e-12),
                original_ties=int((keep & (abs(a[-1]-a[-1,k])<=1e-12)).sum()))

def earliest_chain(mask,means):
    """Return the weakest chain at first confirmation and all viable starts."""
    assert mask.shape==means.shape and mask.shape[1]==L
    for i in range(len(mask)-2):
        a,b,c=mask[i:i+3]
        middle=b & np.any(a[ADJ],axis=1)
        ends=c & np.any(middle[ADJ],axis=1)
        if not ends.any():continue
        viable_middle=b & np.any(c[ADJ],axis=1)
        starts=a & np.any(viable_middle[ADJ],axis=1)
        def pick(row,valid):
            assert valid.any()
            return int(np.argmin(np.where(valid,means[row],np.inf)))
        k2=pick(i+2,ends)
        k1=pick(i+1,middle & (dist(k2)<=15))
        k0=pick(i,a & (dist(k1)<=15))
        assert starts[k0]
        return i,(k0,k1,k2),starts
    return None,(None,None,None),np.zeros(L,bool)

def fixed_onset(mask,k):
    onset=np.flatnonzero(mask[:-2,k] & mask[1:-1,k] & mask[2:,k])
    return int(TIMES[onset[0]]) if onset.size else None

def analyze(logs):
    assert logs.shape==(23,L)
    design=forecast(logs[:11]); k,n,f=[design[u] for u in ('O','N','F')]
    a,fit=profiles(logs)
    y=a[11:]; trend=fit[1:]; ref=a[8:11].mean(axis=0)
    # Equivalent to comparing geometric means. Positive is a loss.
    own=100.*(1-np.exp(y-ref))
    vs_O=100.*(1-np.exp(y-y[:,k,None]))
    margin=np.minimum(own,vs_O)
    outside=dist(k)>=W
    assert outside.sum()==181
    def rank(j):
        return 1+np.sum(margin[:,outside]>margin[:,j,None]+TOL,axis=1)
    rn,rf=rank(n),rank(f)
    path=[]
    for i,t in enumerate(TIMES):
        path.append(dict(t=t,margin_N_pct=margin[i,n],margin_F_pct=margin[i,f],
            delta_margin_pp=margin[i,n]-margin[i,f],own_N_pct=own[i,n],own_F_pct=own[i,f],
            vs_O_N_pct=vs_O[i,n],vs_O_F_pct=vs_O[i,f],above_half_N_pp=margin[i,n]-.5,
            above_half_F_pp=margin[i,f]-.5,slope_N=trend[i,n],slope_F=trend[i,f],
            rank_N=rn[i],rank_F=rf[i]))
    rows=[]
    for m in THRESHOLDS:
        ok=(trend<0)&outside & (margin>m+TOL)
        own_ok=(trend<0)&outside & (own>m+TOL)
        i,seq,starts=earliest_chain(ok,y)
        t=None if i is None else int(TIMES[i])
        first,middle,last=seq
        row=dict(**design,threshold_pct=m,onset=t,confirmation=None if t is None else t+2,
                 first_start=first,second_start=middle,third_start=last,n_starts=int(starts.sum()),
                 n_tied_first=None if t is None else int((starts & (abs(y[i]-y[i,first])<1e-12)).sum()),
                 fixed_N=fixed_onset(ok,n),fixed_F=fixed_onset(ok,f),
                 own_onset_N=fixed_onset(own_ok,n),own_onset_F=fixed_onset(own_ok,f))
        for name,j in [('N',n),('F',f)]:
            q=overlaps(j)
            row.update({key+'_'+name:value for key,value in [
                ('overlap',q[first] if t else None), ('hit',int(q[first]>=15) if t else None),
                ('min_overlap',q[starts].min() if t else None), ('max_overlap',q[starts].max() if t else None),
                ('hits',int((starts & (q>=15)).sum()))]})
        for key in ['margin_N_pct','margin_F_pct','delta_margin_pp','rank_N','rank_F']:
            row[key+'_onset']=path[i][key] if t else None
        rows.append(row)
    return rows,path

def from_arrays(xyz,J):
    assert xyz.shape==(23,L,3) and J.shape==(23,L)
    assert np.isfinite(J).all() and (J>0).all()
    q=track(xyz,10)
    np.testing.assert_array_equal(q[:11],track(xyz[:11],10))
    return sample(np.log(J),q)

def check_case(code):
    with np.load(P/'raw'/(code+'_early.npz')) as data:
        np.testing.assert_array_equal(data['t'],np.arange(61))
        x,j=[data[key][38:61] for key in ('xyz','J')]
    logs=from_arrays(x,j)
    rev=from_arrays(x[:,::-1],j[:,::-1])
    np.testing.assert_allclose(rev[:,::-1],logs,atol=5e-12,rtol=0.)
    rows,path=analyze(logs)
    reverse_rows,_=analyze(rev)
    for a,b in zip(rows,reverse_rows):
        for name in ['O','N','F','first_start','second_start','third_start']:
            assert a[name]==reverse(b[name]),(code,name,a[name],b[name])
        assert a['direction']==-b['direction']
        for name in ['onset','confirmation','n_starts','hit_N','hit_F','fixed_N','fixed_F','hits_N','hits_F','own_onset_N','own_onset_F']:
            assert a[name]==b[name]
        a['orientation_verified']=1
    return rows,path,logs[:11]

def tests():
    assert overlaps(235)[10]==15 and overlaps(235)[11]==14
    m=np.zeros((3,L),dtype=bool);v=np.ones(m.shape)
    m[0,[231,232,11]]=True;m[1,6]=True;m[2,21]=True
    v[0,232]=0
    i,seq,starts=earliest_chain(m,v)
    assert i==0 and seq==(232,6,21) and starts.sum()==3
    m[2,21]=False;m[2,22]=True
    assert earliest_chain(m,v)[0] is None
    m[2,22]=False;m[0,0]=True
    assert earliest_chain(m,v)[0] is None
    assert fixed_onset(m,0) is None
    logs=np.zeros((23,L))
    logs[:11,:30]=np.linspace(0,-.01,11)[:,None]
    logs[:11,30:60]=np.linspace(0,-.001,11)[:,None]
    logs[11:,30:60]=logs[8:11,30:60].mean()+np.log(.995)
    rows,_=analyze(logs)
    assert rows[1]['onset'] is None and rows[0]['onset']==49
    logs[11:,30:60]-=.00001
    rows,path=analyze(logs)
    assert rows[1]['onset']==49 and rows[1]['fixed_N']==49 and rows[1]['overlap_N']==30
    assert rows[1]['hit_F']==0 and rows[2]['onset'] is None
    weaker=logs.copy();weaker[11:,:30]=-.05
    compare=analyze(weaker)[0][1]
    assert compare['own_onset_N']==49 and compare['fixed_N'] is None
    # Last observably confirmed time is 60, never 61.
    logs[11:21]=0
    assert analyze(logs)[0][1]['onset'] is None
    print('Spatial forecast, strict threshold, seam, overlapping paths and censoring checks passed.')

def save(file,rows):
    with (P/'output'/file).open('w',newline='') as h:
        wr=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)

def run(codes=None):
    tests()
    if codes==['--test']:return
    cases=codes or sorted(p.name[:-10] for p in (P/'raw').glob('*_early.npz'))
    assert cases
    prefixes={};results=[];paths=[]
    for code in cases:
        rows,history,init=check_case(code)
        np.testing.assert_array_equal(prefixes.setdefault(code[:-1],init),init)
        results.extend(dict(code=code,**r) for r in rows)
        paths.extend(dict(code=code,**r) for r in history)
        e=rows[1]
        print(code,'onset',e['onset'],'first',e['first_start'],'N/F overlap',e['overlap_N'],e['overlap_F'],
              'viable starts',e['n_starts'],'N hits',e['hits_N'])
    save('spatial_audit.csv',results); save('spatial_path.csv',paths)

if __name__=='__main__':run(sys.argv[1:])
