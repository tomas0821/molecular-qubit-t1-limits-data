"""P5: production numbers on the frozen list. Sections: caps | best | tmin | floors | check ; then slice i n.
Low modes: <= 48.4 cm-1 (6 meV). Cap threshold 6.2 (P3). Energy grid 2-3500 cm-1.
Variants: softening 0-20 % at 300 K with amplitude factor (w/w0)^-2 or ^-3, each with and without one extra power of T; 'largest' = largest cap over all 18.
Error cases: rand = random error only; r15 = random error at least 15 %; real = largest of four realistic faults, one at a time (40 K rate +-10 %, 40 K temperature +-1 K, 10 % step at 80 K, smooth drift +-10 % at the ends); s5, s10 = every point wrong by any amount up to 5 or 10 %."""
import sys,csv,numpy as np
from scipy.optimize import lsq_linear,brentq
import p3,frozen,table as tb,p5_quick as pq
from iso import crit,stat
k=.695035;EC=48.4;G=p3.G;D=6.2
V=[(s,m,u) for s in(0,.05,.1,.15,.2) for u in((2,3) if s else (2,)) for m in(0,1)]
KEY=('CrNTPP_Eaton2025_TiOTPP_0p05pct_F1','CuPc_Follmer2020_X_0p1pct_329mT','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuTPP_Kazm2024_perp')
class M(p3.M):
    def __init__(o,T,s=0.,mix=0,u=2,Ts=100.):
        TT=np.r_[T,Ts][:,None];q=np.where(G<=100,1-s*TT/300,1.);K=p3.f(G*q,TT)/q**u;lo=G<=EC
        if mix:K=np.c_[K,K[:,lo]*TT/100];lo=np.r_[lo,np.ones(lo.sum(),bool)]
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];o.K=K[:-1];o.lo=np.r_[lo,False,False].astype(float)
def two(T,R,sg,d=0.,Ts=100.):
    v=[pq.cap(M(T,*x,Ts=Ts),R,sg,d) for x in V];return np.array([v[0],max(v)])
def caps(q,Ts):
    T,R,sg=q['T'],q['R'],q['sg'];o={'rand':two(T,R,sg,Ts=Ts),'s10':two(T,R,sg,.1,Ts)}
    if Ts!=100:return o
    o['s5']=two(T,R,sg,.05);o['r15']=two(T,R,q['sig'](max(.15,q['base'])))
    e=np.zeros(len(T));e[0]=.1;x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5;w=[two(T,R*np.exp(s*y),sg) for y in(e,.1*(T>=80),.2*x) for s in(1,-1)]
    for dT in(-1,1):T2=T.copy();T2[0]+=dT;w.append(two(T2,R,sg))
    o['real']=np.max(w,0);return o
def verdict(c):return 'B' if c['real'][1]<.5 else 'A' if c['s10'][0]<.5 else 'H' if c['rand'][0]<.5 else '-'
def main(sec,i=0,n=1):
    Q=frozen.rows()[i::n]
    for q in Q:
        T,R,sg=q['T'],q['R'],q['sg'];nm=q['name']
        if sec=='caps':
            c=caps(q,100.);o=['%.3f %.3f'%tuple(c[x]) for x in('rand','r15','real','s5','s10')]
            for Ts in(60.,150.):
                if Ts<=T[-1]+1:d=caps(q,Ts);o+=['%.3f %.3f'%tuple(d[x]) for x in('rand','s10')]
                else:o+=['nan nan']*2
            print(nm,q['role'],verdict(c),len(T),'%.0f %.0f'%(T[0],T[-1]),*o,flush=True)
        if sec=='best':   # data made from the best fit without any low mode
            r=np.random.default_rng([51,len(T),int(R[0]*1e6)%99991]);m=M(T);R0=m.K@m.fit(R,sg,0.)[1];z=[]
            for _ in range(24):
                Y=R0*np.exp(sg*r.normal(size=len(T)));z.append(two(T,Y,sg))
            print(nm,'%.3f %.3f'%tuple(np.median(z,0)),flush=True)
        if sec=='tmin':
            o=[]
            for tm in(40,50,60,80):
                g=T>=tm;o.append('%.3f %.3f'%tuple(two(T[g],R[g],sg[g])) if g.sum()>=5 else 'nan nan')
            print(nm,*o,flush=True)
        if sec=='floors':
            s15=q['sig'](max(.15,q['base']));E=tb.emin
            f=[E(T,R,sg),E(T,R,s15),E(T,R,sg,0,.2),brentE(T,R,sg,2),E(T,R,sg,0,0,.1),E(T,R,sg,1),E(T,R,sg,0,.2,.1),E(T,R,sg,1,.2,.1)]
            L=np.log(R);c=crit(len(T))
            def pm(s,d,sgm,E0=EC):
                g=lambda p:(tb.sdz(L-tb.lf(E0,T,p,s),sgm,d) if d else stat(L-tb.lf(E0,T,p,s),sgm))-c
                return 0. if g(0)<=0 else brentq(g,0,8,xtol=1e-3)
            print(nm,*['%.0f'%x for x in f],*['%.2f'%x for x in(pm(0,0,sg),pm(0,0,s15),pm(.2,0,sg),pm(0,.1,sg),pm(.2,.1,sg))],flush=True)
        if sec=='check' and (nm in KEY or i<0):
            m=M(T,.2,1,3);c=pq.cap(m,R,sg,.1);print(nm,'20 %% softening ^-3 with extra T, +-10 %%: NNLS %.3f, bounded solver %.3f'%(c,alt(m,R,sg,.1)),end=' | ')
            r=np.random.default_rng(77);v=max(V,key=lambda x:pq.cap(M(T,*x),R,sg,.1));m=M(T,*v);z=pq.cap(m,R,sg,.1);o=[]
            R0=m.K@xat(m,R,sg,.1,z);x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5
            for kd in('signs','drift','step'):
                b=0
                for _ in range(300):
                    s=r.choice([-1,1]);d={'signs':.1*r.choice([-1,1],len(T)),'drift':.2*s*x,'step':.1*s*(2*(T>=80)-1)}[kd];Y=R0*np.exp(d+sg*r.normal(size=len(T)))
                    c0,h=pq.fit(m,Y,sg,.1);b+=h<z and pq.fit(m,Y,sg,.1,z)[0]-c0>D
                o.append('%s %.3f'%(kd,b/300))
            print('misses with the true share at the +-10 %% cap %.3f:'%z,', '.join(o),flush=True)
def brentE(T,R,sg,u):
    """floor with 20 % softening and amplitude power u"""
    c=crit(len(T));g=lambda E:stat(np.log(R)-tb.lf(E,T,0,.2,u),sg)-c
    return 0. if g(1.)<=0 else np.inf if g(900)>0 else brentq(g,1.,900,xtol=1)
def xat(m,R,sg,d,z):
    """rates of the best solution with low share z when each point may be off by up to d"""
    n=len(R);B=m.K/(R*sg)[:,None];s=np.linalg.norm(B,axis=0);p=B.shape[1];a=1/s;pen=1e3
    A=np.r_[np.c_[B/s,-np.diag(1/sg)],np.r_[pen*(m.lo-z)*a/a.max(),np.zeros(n)][None]];r=lsq_linear(A,np.zeros(n+1),(np.r_[np.zeros(p),np.full(n,np.exp(-d))],np.r_[np.full(p,np.inf),np.full(n,np.exp(d))]),method='bvls',max_iter=5000);return r.x[:p]*a
def alt(m,R,sg,d):
    """same cap from a bounded least-squares solver: K x / R = t, t between exp(-d) and exp(d)"""
    def chi(z):
        n=len(R);B=m.K/(R*sg)[:,None];s=np.linalg.norm(B,axis=0);p=B.shape[1];a=1/s;A=np.c_[B/s,-np.diag(1/sg)];y=np.zeros(n)
        if z is not None:A=np.r_[A,np.r_[1e3*(m.lo-z)*a/a.max(),np.zeros(n)][None]];y=np.zeros(n+1)
        r=lsq_linear(A,y,(np.r_[np.zeros(p),np.full(n,np.exp(-d))],np.r_[np.full(p,np.inf),np.full(n,np.exp(d))]),method='bvls',max_iter=5000);return 2*r.cost
    c0=chi(None);A,Z=0.,.999
    if chi(Z)-c0<=D:return 1.
    # start from the upper side: largest z with chi2 below the limit
    zs=np.linspace(.999,0,41);j=next(j for j in range(1,41) if chi(zs[j])-c0<=D);A,Z=zs[j],zs[j-1]
    while Z-A>.002:
        h=(A+Z)/2
        if chi(h)-c0<=D:A=h
        else:Z=h
    return (A+Z)/2
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
