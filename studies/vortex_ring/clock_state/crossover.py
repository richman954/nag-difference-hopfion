"""Exploratory 96/104 cross. After seeing some 104 branches, add 96 on every tuned preparation."""
from branch import *
from select_pairs import chosen_configs
if __name__=='__main__':
    cfg={r['case']:r for r in chosen_configs()}
    if not (R/'cross.lock').exists():
        freeze('cross',[v for n,r in cfg.items() for v in record(r,n,96,H,'extra')])
    verify('cross')
    for row in read(R/'cross_design.csv'):drive(row,cfg[row['case']])
