"""Use at most four additional geometry searches per family. Look at no driven labels."""
from find import *
def run():
    done=set()
    for j in range(4):
        for i in range(4):
            if i in done:continue
            trial=options(i,j)[0]
            obj,ta,tb,v,rem=trial
            print('target',i,j,ta,tb,flush=True)
            obs,allrows=show(i,j+6,v.tolist())
            if allrows and int(allrows[0]['velocity']):done.add(i)
if __name__=='__main__':run()
