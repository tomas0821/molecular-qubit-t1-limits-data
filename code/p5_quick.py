"""Shared systematic errors in the share limits (100 K, threshold 6.2). Args: i n
Systematic +-10 %: every point may be wrong by any amount up to 10 %, independently, on top of the random error: chi2 counts only what exceeds that band (free offset per point, convex, solved as NNLS).
Milder cases: only the 40 K point off by +-10 %; T of that point off by +-1 K; one 10 % step at 80 K; a smooth drift, +-10 % at the two ends."""
import sys,numpy as np
from scipy.optimize import nnls
from p3 import M,VAR
import frozen
D=6.2;KEY={'CrNTPP_Eaton2025_TiOTPP_0p05pct_F1','CuPc_Follmer2020_X_0p1pct_329mT','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuTPP_Kazm2024_perp'}
def fit(m,R,sg,d,z=None,pen=1e3):
    n=len(R);B=m.K/(R*sg)[:,None];s=np.linalg.norm(B,axis=0);a=1/s;c=a.max();lo,w=1-np.exp(-d),2*np.sinh(d);p=B.shape[1]
    A=[np.c_[B/s,-np.diag(w/sg),np.zeros((n,n))],np.c_[np.zeros((n,p)),pen*np.eye(n),pen*np.eye(n)]];y=[(1-lo)/sg,pen*np.ones(n)]
    if z is not None:A.append(np.r_[pen*(m.lo-z)*a/c,np.zeros(2*n)][None]);y.append([0.])
    x,r=nnls(np.vstack(A),np.concatenate(y),maxiter=50000);x=x[:p]*a;return r*r,(m.lo@x)/x.sum()
def cap(m,R,sg,d,pen=1e3):
    if d==0:return m.cap(R,sg,D)
    c0,h=fit(m,R,sg,d,pen=pen)
    if fit(m,R,sg,d,.999,pen)[0]-c0<=D:return 1.
    A,Z=h,.999
    while Z-A>.002:
        q=(A+Z)/2
        if fit(m,R,sg,d,q,pen)[0]-c0<=D:A=q
        else:Z=q
    return (A+Z)/2
if __name__=='__main__':
    i,n=int(sys.argv[1]),int(sys.argv[2])
    for q in frozen.rows()[i::n]:
        T,R,sg=q['T'],q['R'],q['sg'];mm=[M(T,*v) for v in VAR];x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5
        both=lambda RR:np.array([(v[0],max(v)) for v in[[cap(m,r,sg,0) for m in mm] for r in RR]]).max(0)
        base=both([R]);e=np.zeros(len(T));e[0]=.1;p40=both([R*np.exp(e),R*np.exp(-e)])
        tt=[];
        for dT in(-1,1):
            T2=T.copy();T2[0]+=dT;v=[M(T2,*u).cap(R,sg,D) for u in VAR];tt.append((v[0],max(v)))
        tt=np.array(tt).max(0);st=both([R*np.exp(s*.1*(T>=80)) for s in(1,-1)]);dr=both([R*np.exp(s*.2*x) for s in(1,-1)])
        sy=[cap(m,R,sg,.1) for m in mm];s5=[cap(m,R,sg,.05) for m in mm]
        z='';
        if q['name'] in KEY:z=' | checks: tiny systematic %.3f vs none %.3f; stronger penalty %.3f vs %.3f'%(cap(mm[0],R,sg,1e-4),base[0],cap(mm[0],R,sg,.1,1e4),sy[0])
        print('%-36s'%q['name'],' | '.join('%.2f %.2f'%tuple(v) for v in(base,p40,tt,st,dr,(s5[0],max(s5)),(sy[0],max(sy)))),z,flush=True)
