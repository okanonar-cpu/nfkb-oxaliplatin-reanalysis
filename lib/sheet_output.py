"""Sparse output contract: every cell originates in a producer, not a template."""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]

class Sheet:
    def __init__(self,name): self.name=name;self.cells={}
    def add(self,row,col,value):
        if value is None: return
        if isinstance(value,(float,np.floating)) and not np.isfinite(value): return
        if isinstance(value,np.generic): value=value.item()
        self.cells[(row,col)]=value
    def row(self,row,values,start=1):
        for col,value in enumerate(values,start): self.add(row,col,value)
    def save(self):
        path=ROOT/'work/results'/f'{self.name}.csv'
        path.parent.mkdir(exist_ok=True,parents=True)
        with path.open('w',newline='') as fh:
            w=csv.writer(fh);w.writerow(['row','col','value'])
            for (r,c),v in sorted(self.cells.items()): w.writerow([r,c,v])
        print(self.name,len(self.cells),'module cells')
