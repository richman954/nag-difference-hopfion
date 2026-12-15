"""Retrospective audit of the eight original control trajectories.

Read the same t=48-labelled initial arc and check whether it actually dipped.
Run from this folder after obtaining the sibling forecast study.
"""
from pathlib import Path
import csv, sys
import numpy as np
from evaluate import read, response, save, gap
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'model'))
import tracking

def main(dst):
    parent=ROOT.parent/'forecast'
    forecast=read(parent/'tables/forecasts.csv')
    absolute={r['code']:r['observed'] for r in read(parent/'tables/locations.csv')
              if r['method']=='initial' and r['mode']=='absolute'}
    output=[]
    for p in forecast:
        b=p['block'];start=int(p['initial'])
        with np.load(parent/'raw'/(b+'_early.npz')) as d:
            assert d['t'].tolist()==list(range(49))
            z=tracking.sample(np.log(d['J']),tracking.track(d['xyz'],48))
        def curve(k):return z[:,(int(k)+np.arange(30))%240].mean(axis=1)
        assert min(range(240),key=lambda k:curve(k)[0])==start
        w=curve(start)
        t,ok,net,var,rev=response(w)
        peak=int(absolute[b+'U'])
        output.append(dict(case=b,first=start,projected=p['projected'],
            shared=max(0,30-gap(start,p['projected'])),
            positive_drop=max(0.,w[0]-w[t]),temporary_recovery=ok,
            signed=net,variation=var,reversal=rev,absolute_peak=peak,
            initial_hit=int(gap(start,peak)<=15),near_hit=int(gap(p['near'],peak)<=15),
            combined_hit=int(gap(p['combined'],peak)<=15)))
    save(dst,output)
if __name__=='__main__':main(Path(sys.argv[1]))
