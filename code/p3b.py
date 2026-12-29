"""P3, second part: caps at the raised threshold D = 6.2, checked again with the truth placed at the new cap; can any row do without low modes; fit quality over all variants. Args: i n"""
import sys,numpy as np
from p3 import M,VAR,KIND,noise,sl
D=6.2;N=900
sys.argv=[sys.argv[0],'x']+sys.argv[1:]
for q in sl():
    T,R,sg=q['T'],q['R'],q['sg'];mm=[M(T,*v) for v in VAR];a=[m.cap(R,sg) for m in mm];b=[m.cap(R,sg,D) for m in mm];r=np.random.default_rng([21,len(T),int(R[0]*1e6)%99991])
    c0=[m.fit(R,sg)[0] for m in mm];z0=min(m.fit(R,sg,0.)[0]-c for m,c in zip(mm,c0));o=[]
    for j in(0,int(np.argmax(b))):
        if b[j]>=.995:o.append('-');continue
        R0=mm[j].K@mm[j].fit(R,sg,b[j])[1];o.append(' '.join('%.3f'%np.mean([mm[j].q(R0*np.exp(noise(r,kd,T,sg)),sg,b[j])>D for _ in range(N)]) for kd in KIND))
    print('%-36s harm %.2f -> %.2f | largest %.2f -> %.2f | misses at 6.2: %s | %s | no low modes: dchi2 %.2f | best chi2 %.1f n=%d'%(q['name'],a[0],b[0],max(a),max(b),*o,z0,min(c0),len(T)),flush=True)
