"""Sweep of the highest temperature, with the settings of p5.py. Args: i n
Columns per Tmax (300, 200, 160 K): points, 100 K share limit harmonic and largest (random error), floor harmonic, floor with 20 % softening (E^-3) and any +-10 %."""
import sys,numpy as np,frozen,table as tb
from p5 import two
i,n=int(sys.argv[1]),int(sys.argv[2])
for q in frozen.rows()[i::n]:
    T,R,sg=q['T'],q['R'],q['sg'];o=[]
    for tm in(300,200,160.6):
        g=T<=tm
        if g.sum()<5:o.append('%d nan nan nan nan'%g.sum());continue
        a=two(T[g],R[g],sg[g]);o.append('%d %.3f %.3f %.0f %.0f'%(g.sum(),*a,tb.emin(T[g],R[g],sg[g]),tb.emin(T[g],R[g],sg[g],0,.2,.1)))
    print(q['name'],q['role'],*o,flush=True)
