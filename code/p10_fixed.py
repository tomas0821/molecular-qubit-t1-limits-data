# worst case defined as the largest limit over fixed shifts within +-0.1 in ln R (chi2min at the same shifts), against the paper's definition; harmonic theory
import sys;sys.path.insert(0,'.')
import numpy as np,p5,frozen,p5_quick as pq
def lim(m,R,sg,D=6.2):
    c0,x,h=m.fit(R,sg)
    if m.fit(R,sg,.999)[0]-c0<=D:return 1.
    A,Z=h,.999
    for _ in range(12):
        z=(A+Z)/2
        if m.fit(R,sg,z)[0]-c0<=D:A=z
        else:Z=z
    return A
i,n=int(sys.argv[1]),int(sys.argv[2]);S=[q for q in frozen.rows(('MAIN',)) if pq.cap(p5.M(q['T']),q['R'],q['sg'],0.)<.55]
for q in S[i::n]:
    T,R,sg=q['T'],q['R'],q['sg'];m=p5.M(T);r=np.random.default_rng(4);k=len(T);x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5;best=(0,None)
    first=np.where(T<60,1.,-1.);st=[first,-first,np.sign(x+1e-9),-np.sign(x+1e-9),np.zeros(k)]+[r.choice([-1.,1.],k) for _ in range(3)]
    for s in st:
        s=s.copy();v=lim(m,R*np.exp(.1*s),sg)
        for _ in range(4):
            v0=v
            for j in r.permutation(k):
                for a in(-1.,0.,1.):
                    if a==s[j]:continue
                    t=s.copy();t[j]=a;w=lim(m,R*np.exp(.1*t),sg)
                    if w>v+1e-5:v,s=w,t
            if v<v0+1e-3:break
        if v>best[0]:best=(v,s.copy())
    print('%-36s paper %.3f  over fixed shifts %.3f  chi2min %.2f  shifts %s'%(q['name'],pq.cap(m,R,sg,.1),best[0],m.fit(R,sg)[0],' '.join('%+d'%a for a in best[1])),flush=True)
