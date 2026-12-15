"""Additional, outcome-selected check on the first delayed positive-arm event."""
from challenge import *
def check():
    for r,sign,n in names():
        if sign<0:continue
        f=R/(n+'_outcome.csv')
        while not f.exists():time.sleep(.5)
        v=read(f)[0]
        if v['outcome']!='first_gap' or float(v['time'])<=140:continue
        for s in (1,-1):
            m=trial(r,n,s,48)
            if m['outcome']=='no_gap':trial(r,n,s,80)
        break
if __name__=='__main__':check()
