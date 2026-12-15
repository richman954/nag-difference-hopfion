"""Outcome-selected grid checks on the tuned states whose free topologies differ from their references."""
from branch import *
from select_pairs import chosen_configs
if __name__=='__main__':
    for i in [2,3]:
        r=chosen_configs()[i];n=r['case']+'r'
        import time
        while not (R/(n+'_obs.csv')).exists(): time.sleep(1)
        stage='tuned'+str(i+1)
        if not (R/(stage+'.lock')).exists():
            freeze(stage,list(record(r,n,104,.625,'refinement')))
        verify(stage)
        for row in read(R/(stage+'_design.csv')):drive(row,r)
