"""P3: coverage and power on the real rows (temperatures, adopted errors). Sections: time | truth | boot | null | power | gof ; then slice i n.
Statistic: q(z) = min chi2 with low share z at 100 K, minus the free minimum; 0 if the best-fit share is above z. The cap misses a true share z when q(z) > D (D = 3.84)."""
import sys,time,numpy as np
from scipy.optimize import nnls
import table as t,frozen
from iso import crit,stat
k=.695035;EC=48.4;TS=100.
G=np.r_[np.geomspace(2,48.4,14),np.geomspace(48.6,300,30),np.geomspace(330,3500,16)]
f=lambda E,T:1/(2*np.sinh(E/(2*k*T)))**2
class M:
    """model matrix of one variant (softening s, extra T) at the temperatures T; last row is TS"""
    def __init__(o,T,s=0.,mix=0):
        TT=np.r_[T,TS][:,None];q=np.where(G<=100,1-s*TT/300,1.);K=f(G*q,TT)/q**2;lo=G<=EC
        if mix:K=np.c_[K,K[:,lo]*TT/100];lo=np.r_[lo,np.ones(lo.sum(),bool)]
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];o.K=K[:-1];o.lo=np.r_[lo,False,False].astype(float)   # columns = rate at TS
    def fit(o,R,sg,z=None):
        B=o.K/(R*sg)[:,None];y=1/sg
        m=np.linalg.norm(B,axis=0);a=1/m;c=a.max()
        if z is None:x,r=nnls(B/m,y,maxiter=20000)
        else:x,r=nnls(np.vstack([B/m,1e3*(o.lo-z)*a/c]),np.r_[y,0],maxiter=20000)
        x=x*a;return r*r,x,(o.lo@x)/x.sum()
    def q(o,R,sg,z):
        c0,x,h=o.fit(R,sg)
        return 0. if h>=z else max(0.,o.fit(R,sg,z)[0]-c0)
    def cap(o,R,sg,d=3.84):
        c0,x,h=o.fit(R,sg)
        if o.fit(R,sg,.999)[0]-c0<=d:return 1.
        A,Z=h,.999
        while Z-A>.002:
            m=(A+Z)/2
            if o.fit(R,sg,m)[0]-c0<=d:A=m
            else:Z=m
        return (A+Z)/2
VAR=[(s,m) for s in(0,.05,.1,.15,.2) for m in(0,1)]
def noise(r,kind,T,sg):
    n=len(T);e=r.normal(size=n)
    if kind=='under':return 1.5*sg*e
    if kind=='corr':
        for i in range(1,n):e[i]=.7*e[i-1]+np.sqrt(1-.49)*e[i]
        return sg*e
    if kind=='step':return sg*e+.1*r.choice([-1,1])*(T>=80)
    if kind=='drift':return sg*e+.2*r.choice([-1,1])*(np.log(T/T[0])/np.log(T[-1]/T[0])-.5)
    if kind=='gauss':return np.log(np.maximum(1+sg*e,.05))
    return sg*e
KIND=('ideal','gauss','under','corr','step','drift')
rows=frozen.rows()
sl=lambda:rows[int(sys.argv[2])::int(sys.argv[3])] if len(sys.argv)>3 else rows
def timing():
    q=rows[3];m=M(q['T'],0,1);a=time.time()
    for _ in range(300):m.fit(q['R'],q['sg'],.3)
    print('constrained fit %.2f ms; rows %d; columns %d'%((time.time()-a)/.3,len(rows),m.K.shape[1]))
def truth(N=6000):
    """random truths, off the fit grid; harmonic truth with harmonic cap, and mixed-T truth with mixed cap"""
    LOW={'edge':(40,48.4),'soft':(3,15),'mixed':(3,48.4)};HIGH={'justabove':(49,70),'narrow':(150,400),'broad':(100,600),'ultra':(150,3000),'backgr.':None};Z=(.1,.35,.5,.8,.95)
    for iq,q in enumerate(sl()):
        T,sg=q['T'],q['sg'];r=np.random.default_rng([7,iq,int(sys.argv[2])])
        mm=[M(T,0,0),M(T,0,1)]
        for i in range(N):
            z=Z[i%5];hk=list(HIGH)[r.integers(5)];lk=list(LOW)[r.integers(3)];mix=i//5%2
            El=r.uniform(*LOW[lk],3);w=r.dirichlet(np.ones(3));u=r.uniform(0,1)*mix
            low=sum(a*f(e,T)/f(e,TS) for a,e in zip(w,El))*(1-u+u*T/TS)
            b=1. if hk=='backgr.' else r.uniform(0,.3);p=r.uniform();bg=p+(1-p)*T/TS;hi=0.
            if b<1:
                Eh=r.uniform(*HIGH[hk],1 if hk=='narrow' else 3);wh=r.dirichlet(np.ones(len(Eh)));hi=sum(a*f(e,T)/f(e,TS) for a,e in zip(wh,Eh))
            R=z*low+(1-z)*(b*bg+(1-b)*hi)
            if R[-1]/R[0]>1000:continue
            print(q['name'],z,hk,lk,mix,'%.3f'%mm[mix].q(R*np.exp(sg*r.normal(size=len(T))),sg,z))
def boot(N=2000):
    """per row: truth = best fit with the share fixed at the quoted cap (least favourable point); harmonic, and the variant that gives the largest cap"""
    for q in sl():
        T,R,sg=q['T'],q['R'],q['sg'];caps=[M(T,*v).cap(R,sg) for v in VAR];j=int(np.argmax(caps));r=np.random.default_rng([3,len(T),int(R[0]*1e6)%99991])
        for lab,v,c in(('harm',VAR[0],caps[0]),('worst',VAR[j],caps[j])):
            if c>=.995:print(q['name'],lab,'%.3f'%c,'cap is 1: nothing to test');continue
            m=M(T,*v);x=m.fit(R,sg,c)[1];R0=m.K@x;o=[]
            for kd in KIND:
                Q=np.array([m.q(R0*np.exp(noise(r,kd,T,sg)),sg,c) for _ in range(N if kd!='ideal' else 2*N)]);o.append('%.3f %.2f'%(np.mean(Q>3.84),np.quantile(Q,.95)))
            print(q['name'],lab,'%.3f'%c,' | '.join(o),flush=True)
def null(N=3000):
    """floor: P(false exclusion) when all modes sit exactly at Ec (flat, least favourable), per row and noise kind; and when they are spread below Ec"""
    for q in sl():
        T,sg=q['T'],q['sg'];c=crit(len(T));r=np.random.default_rng([5,len(T),int(T.sum())]);o=['%.3f'%np.mean([stat(noise(r,kd,T,sg),sg)>c for _ in range(N)]) for kd in KIND]
        L=np.log(sum(f(e,T)/f(e,TS) for e in(15,30,45))+.3+.3*T/TS)-t.lf(EC,T);o.append('%.3f'%np.mean([stat(L+sg*r.normal(size=len(T)),sg)>c for _ in range(N)]));print(q['name'],' '.join(o),flush=True)
def power(N=400):
    """caps expected if there were NO low mode (truth: best fit without low modes): best possible cap, harmonic and with extra T; and P(floor>Ec) then"""
    for q in sl():
        T,R,sg=q['T'],q['R'],q['sg'];r=np.random.default_rng([9,len(T),int(T.sum())]);a,b=M(T),M(T,0,1);R0=a.K@a.fit(R,sg,0.)[1];c=crit(len(T));o=[];w=[]
        for _ in range(N):
            S=R0*np.exp(sg*r.normal(size=len(T)));o.append((a.cap(S,sg),b.cap(S,sg)));w.append(stat(np.log(S)-t.lf(EC,T),sg)>c)
        o=np.array(o);print(q['name'],'real %.2f %.2f | no low modes: median %.2f %.2f, 90 %% range harmonic %.2f-%.2f | floor found %.2f'%(a.cap(R,sg),b.cap(R,sg),*np.median(o,0),*np.quantile(o[:,0],(.05,.95)),np.mean(w)),flush=True)
def gof(N=3000):
    """is the adopted error consistent with the scatter? P = chance of a worse best-fit chi2 (mixed model) from data simulated at the best fit"""
    for q in sl():
        T,R,sg=q['T'],q['R'],q['sg'];m=M(T,0,1);c0,x,h=m.fit(R,sg);R0=m.K@x;r=np.random.default_rng([11,len(T),int(T.sum())])
        C=np.array([m.fit(R0*np.exp(sg*r.normal(size=len(T))),sg)[0] for _ in range(N)]);print(q['name'],'base %.0f %% n=%d chi2 %.1f, simulated median %.1f, P(worse) %.3f'%(100*q['base'],len(T),c0,np.median(C),np.mean(C>=c0)),flush=True)
if __name__=='__main__':globals()[{'time':'timing'}.get(sys.argv[1],sys.argv[1])]()
