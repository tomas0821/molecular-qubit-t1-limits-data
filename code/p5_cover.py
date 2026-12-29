"""P5: does threshold 6.2 still hold with the ^-3 amplitude factor? Truth exactly at the largest random-error cap, in the variant that gives it. Args: i n"""
import sys,numpy as np,frozen
from p5 import *
N=1000
for q in frozen.rows()[int(sys.argv[1])::int(sys.argv[2])]:
    T,R,sg=q['T'],q['R'],q['sg'];c=[(M(T,*v).cap(R,sg,D),v) for v in V];z,v=max(c)
    if z>.99:continue
    m=M(T,*v);R0=m.K@m.fit(R,sg,z)[1];r=np.random.default_rng([91,len(T),int(R[0]*1e6)%99991]);s=np.array([m.q(R0*np.exp(sg*r.normal(size=len(T))),sg,z) for _ in range(N)])
    print(q['name'],'cap %.3f variant soft %.2f extraT %d power -%d'%(z,*v),'misses at 6.2: %.3f, threshold for 95 %%: %.2f'%((s>D).mean(),np.quantile(s,.95)),flush=True)
