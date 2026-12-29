# limits on the grid of the paper (60 energies, 2-3500 cm-1) and on one ten times denser and wider (0.2-8000 cm-1)
import sys;sys.path.insert(0,'.')
import numpy as np,p3,p5,frozen,p5_quick as pq
g0=p3.G.copy();e=np.log(g0);d=np.concatenate([np.linspace(e[i],e[i+1],11)[:-1] for i in range(len(e)-1)]+[[e[-1]]])
g1=np.unique(np.r_[np.geomspace(.2,2,24)[:-1],np.exp(d),48.4,np.geomspace(3500,8000,8)[1:]])
i,n=int(sys.argv[1]),int(sys.argv[2])
for q in frozen.rows(('MAIN',))[i::n]:
    o=[]
    for G in(g0,g1):
        p3.G=G;p5.G=G;T,R,sg=q['T'],q['R'],q['sg'];o.append([pq.cap(p5.M(T),R,sg,0.),pq.cap(p5.M(T),R,sg,.1),pq.cap(p5.M(T,.2,1,3),R,sg,0.)])
    a,b=np.array(o);print(q['name'],len(g0),len(g1),'harm rand %.4f %.4f | harm worst %.4f %.4f | soft+T rand %.4f %.4f | max change %.4f'%(a[0],b[0],a[1],b[1],a[2],b[2],abs(a-b).max()),flush=True)
