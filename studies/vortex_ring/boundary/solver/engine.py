from pathlib import Path
import numpy as np,os,hashlib,subprocess as sp,tempfile,sys,shutil,csv
P=Path(__file__).resolve().parent
def sha(file):return hashlib.sha256(Path(file).read_bytes()).hexdigest()
def write(path,rows):
 with path.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def read(path):
 with path.open() as f:return list(csv.DictReader(f))
