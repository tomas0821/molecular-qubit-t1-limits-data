"""P2: numerical checks of the statements proved in the appendix of the article. Sections: ineq | counter | grid | soft. Each runs in about a minute or less, one thread."""
import sys,numpy as np
from scipy.optimize import nnls
import table as t,frozen
k=.695035;EC=48.4
h=lambda E,T:1/(2*np.sinh(E/(2*k*T)));f=lambda E,T:h(E,T)**2;n=lambda E,T:1/np.expm1(E/(k*T))
lh=lambda E,T:-(E/(2*k*T)+np.log(-np.expm1(-E/(k*T))))   # ln h without overflow
lg=lambda E,T1,T2:2*(lh(E,T2)-lh(E,T1))
G0=np.r_[np.geomspace(3,48.4,12),np.linspace(56,300,28),np.geomspace(330,1600,10)]           # grid of share.py
G1=np.r_[np.geomspace(.5,48.4,50),np.geomspace(48.5,3500,130)]                                # dense, continuous across the cut, to 3500 cm-1
def cap(T,R,sg,Ts,s=0.,mix=0,g=G0,d=3.84,pen=1e3,u=2,Ec=EC,full=0):
    """largest share of modes<=Ec at Ts with chi2<=min+d. Profile chi2(share) is monotone above the best-fit share (P2_PROOFS, Prop. 5), so bisection is exact."""
    TT=np.r_[T,Ts][:,None];q=np.where(g<=100,1-s*TT/300,1.);K=f(g*q,TT)/q**u;lo=g<=Ec
    if mix:K=np.c_[K,K[:,lo]*TT/100];lo=np.r_[lo,np.ones(lo.sum(),bool)]
    K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];lo=np.r_[lo,False,False]
    B=K[:-1]/(R*sg)[:,None];m=np.linalg.norm(B,axis=0);B=B/m;a=K[-1]/m;a=a/a.max();y=1/sg
    x,r=nnls(B,y,maxiter=20000);c0=r*r;h0=(a*lo)@x/(a@x)
    def prof(z):
        x,r=nnls(np.vstack([B,pen*(lo-z)*a]),np.r_[y,0],maxiter=20000);return r*r-c0,x
    if prof(.999)[0]<=d:out=1.
    else:
        A,Z=h0,.999
        while Z-A>.001:
            M=(A+Z)/2
            if prof(M)[0]<=d:A=M
            else:Z=M
        out=(A+Z)/2
    if not full:return out
    x=prof(out)[1];return out,(a*lo)@x/(a@x),h0,c0
def te(L,v):
    w,V=np.linalg.eigh(L);p=(V.T@v)**2;p/=p.sum();M=lambda t:p@np.exp(-w*t);A,Z=0,1.
    while M(Z)>np.exp(-1):Z*=2
    for _ in range(60):
        m=(A+Z)/2
        if M(m)>np.exp(-1):A=m
        else:Z=m
    return Z,p@(1/w)
def ineq():
    r=np.random.default_rng(1);N=400000;T1=r.uniform(5,290,N);T2=T1+r.uniform(.5,10,N)*r.integers(1,30,N);E=10**r.uniform(-1,3.3,N);Ec=E*(1+r.exponential(.5,N))
    print('each number is the largest violation found (<=0 up to rounding means the statement held)')
    print('L1  g rises with E                      %.1e'%np.max(lg(E,T1,T2)-lg(Ec,T1,T2)),'; g>=(T2/T1)^2  %.1e'%np.max(2*np.log(T2/T1)-lg(E,T1,T2)))
    d=r.uniform(0,1,N);d=np.minimum(d,E/2);c=lambda T:np.cosh(d/(2*k*T))
    print('L2a two phonons, splitting d, difference %.1e'%np.max(lh(E,T2)+lh(E-d,T2)-lh(E,T1)-lh(E-d,T1)+np.log(c(T2)/c(T1))-lg(E,T1,T2)))
    e=d*r.uniform(.01,.99,N)+1e-6;print('L2b two phonons, splitting d, sum         %.1e'%np.max(np.log(h(e,T2)*h(d-e+2e-6,T2)*c(T2)/(h(e,T1)*h(d-e+2e-6,T1)*c(T1)))-lg(d,T1,T2)))
    print('L2c Orbach n(E)                         %.1e'%np.max(np.log(n(E,T2)/n(E,T1))-lg(E,T1,T2)),'; direct coth(d/2kT) %.1e'%np.max(np.log(np.tanh((d+1e-3)/(2*k*T1))/np.tanh((d+1e-3)/(2*k*T2)))-lg(E,T1,T2)))
    x=r.uniform(.001,.999,N)
    for dd in(0,.3,1.,20.,-.3,-20.):
        E1=E*x;E2=E*(1-x);E3=E-dd;ok=E3>1e-3;E3=np.where(ok,E3,1.);m=np.maximum(np.maximum(E1,E2),E3);lc=lambda T:np.log(np.cosh(np.minimum(abs(dd)/(2*k*T),300)))
        v=lh(E1,T2)+lh(E2,T2)+lh(E3,T2)-lh(E1,T1)-lh(E2,T1)-lh(E3,T1)+lc(T2)-lc(T1)-np.log(T2/T1)
        print('L3  three phonons, E1+E2-E3 = %5.1f cm-1  %.1e with Ec = largest single phonon'%(dd,np.max((v-lg(m,T1,T2))[ok])))
    s=r.uniform(0,.2,N);T1=np.minimum(T1,280);T2=np.minimum(T2,300);w=T2>T1;T1,T2,E,Ec,s=[z[w] for z in(T1,T2,E,Ec,s)]
    for p in(0,2,3):
        S=lambda E,s,T:2*lh(E*(1-s*T/300),T)-p*np.log(1-s*T/300)
        print('L4  linear softening<=20 %%, u^-%d        %.1e'%(p,np.max(S(E,s,T2)-S(E,s,T1)-S(Ec,.2,T2)+S(Ec,.2,T1))))
    w1=w2=w3=-9
    for _ in range(4000):
        m=r.integers(2,6);X=r.normal(size=(m,m))*np.exp(r.normal(0,1.5,m));A=X@X.T+1e-3*np.eye(m);Y=r.normal(size=(m,m));Y=Y@Y.T*np.exp(r.normal(0,2));v=r.normal(size=m)
        # A = L(T2), B = g L(T1) >= A
        (tA,iA),(tB,iB)=te(A,v),te(A+Y,v);w1=max(w1,np.log(iB/iA));w2=max(w2,np.log(tA/iA));w3=max(w3,np.log(tB/tA)-np.log(iA/tA))
    print('T3  integral time ordered %.1e ; 1/e time<=integral time %.1e ; 1/e violation<=stretching %.1e'%(w1,w2,w3))
def counter():
    T=np.array([40,50,60,70,80,100,120,140,160,200,240,290.]);sg=.1*np.ones(len(T));N=lambda E:f(E,T)/f(E,100.);L=lambda E:N(E)*T/100
    rise=lambda R,p=0:max(np.max((y:=np.log(R)-t.lf(EC,T,p))[i:]-y[i]) for i in range(len(T)))
    show=lambda lab,R:print('%-72s rise of ln(R/f) %.2f | floor %3.0f | cap %.2f harmonic, %.2f with extra T'%(lab,rise(R),t.emin(T,R,sg),cap(T,R,sg,100.),cap(T,R,sg,100.,mix=1)))
    print('noise-free data, 10 % errors, Ec = 48.4 cm-1, shares at 100 K')
    show('C1 low 0.80 (30 cm-1) + high 0.20 (400): floor above Ec, low modes dominate',.8*N(30)+.2*N(400))
    show('C1 low 0.60 (30 cm-1) + high 0.40 (250)',.6*N(30)+.4*N(250))
    show('C2 low 0.60 (45 cm-1, one more power of T) + high 0.40 (250)',.6*L(45)+.4*N(250))
    show('C2 low 0.90 (45 cm-1, one more power of T) + high 0.10 (400)',.9*L(45)+.1*N(400))
    show('C3 only low modes, width ~ n(n+1) (four-phonon)',N(45)**2)
    show('C4 only low phonons, two-step climb to a real level at 90 cm-1',n(45,T)**2)
    show('C5 no phonon mode at all: barrier 200 cm-1, slow limit',np.exp(-200/(k*T)))
    w=np.interp(T,[40,290],[.1,.9]);ti=[]
    for a,Rk in zip(w,N(30)):
        A,Z=0,100/Rk
        for _ in range(60):
            m=(A+Z)/2
            if (1-a)*np.exp(-m*Rk)+a*np.exp(-m*20*Rk)>np.exp(-1):A=m
            else:Z=m
        ti.append(Z)
    show('C6 only low modes, two orientations 1:20, detected weight drifts 0.1 to 0.9',1/np.array(ti))
    q=np.where(T>=130,.8,1.);show('C7 only low modes (45), 20 % softening in one step at 130 K (transition)',f(45*q,T)/q**2)
    B=np.array([[1.,0],[0,1e-3]]);c,s=np.cos(.1),np.sin(.1);D=np.array([[c*c,-c*s],[-c*s,s*s]])*300;v=np.array([.8,.6])
    (a,ia),(b,ib)=te(B,v),te(B+D,v);assert b>a and ib<ia;print('C8 two-level-matrix example: rates larger in every direction, yet 1/e time %.2f -> %.2f (longer), integral time %.1f -> %.1f (shorter, as proved)'%(a,b,ia,ib))
def multi():
    # S=1/2 x I: worst case of t_e(T2)*g/t_e(T1) below 1, each spin channel free to grow by 1..g between 40 and 290 K (Ec = 48.4)
    from scipy.optimize import differential_evolution as DE
    g=float(np.exp(lg(EC,40.,290.)))
    for I2 in map(int,sys.argv[2:]):
        K=I2+1;ix=lambda a,m:a*K+m;mI=np.arange(K)-I2/2;I=I2/2;P=np.zeros((5,2*K,2*K))
        for m in range(K):P[0][ix(0,m),ix(1,m)]=1;P[1][ix(0,m),ix(1,m)]=mI[m]**2
        for m in range(K-1):
            z=I*(I+1)-mI[m]*(mI[m]+1);P[2][ix(0,m+1),ix(1,m)]=z;P[3][ix(0,m),ix(1,m+1)]=z
            for a in(0,1):P[4][ix(a,m),ix(a,m+1)]=z
        P=P+P.transpose(0,2,1);L=np.array([np.diag(p.sum(1))-p for p in P])
        for m in sorted({0,K//2} if I2>1 else {0}):
            v=np.zeros(2*K);v[ix(0,m)],v[ix(1,m)]=1,-1;w=v/np.linalg.norm(v)
            def t1e(A):
                e,V=np.linalg.eigh(A);p=(V.T@w)**2;F=lambda u:p@np.exp(-e*np.exp(u))-np.exp(-1);a,b=-12.,14.
                if F(b)>0:return np.nan
                for _ in range(34):
                    c=(a+b)/2
                    if F(c)>0:a=c
                    else:b=c
                return np.exp(b)
            def F(q):
                e=np.exp(q[:5]);o=t1e(np.tensordot(e,L,1))/t1e(np.tensordot(e*(1/g+(1-1/g)*q[5:]),L,1));return -o if np.isfinite(o) else 0.
            z=[-DE(F,[(-9,9)]*5+[(0,1)]*5,maxiter=190,popsize=7,seed=sd,polish=False,tol=0,mutation=(.4,1.),recombination=.8).fun for sd in(1,2,3,4)]
            print('I=%d/2 line %d, 40->290 K, g=%.1f: worst 1/e-time violation, four searches: %s'%(I2,m,g,' '.join('%.3f'%y for y in z)),flush=True)
def grid():
    print('cap at 100 K, adopted errors: share.py grid | dense grid 0.5-3500 cm-1 | dense, stronger penalty | share really reached || same with extra T, first two');D=[]
    for q in frozen.rows():
        T,R,g=q['T'],q['R'],q['sg'];a=cap(T,R,g,100.);b,z,_,_=cap(T,R,g,100.,g=G1,full=1);c=cap(T,R,g,100.,g=G1,pen=1e4);u,w=cap(T,R,g,100.,mix=1),cap(T,R,g,100.,mix=1,g=G1)
        D.append((b-a,c-b,w-u));print('%-38s %.3f | %.3f | %.3f | %.3f || %.3f | %.3f'%(q['name'],a,b,c,z,u,w),flush=True)
    print('largest change: finer grid %+.3f, penalty %+.3f, finer grid with extra T %+.3f'%tuple(max(x,key=abs) for x in zip(*D)))
def soft():
    S=(0,.05,.1,.15,.2);print('cap at 100 K, adopted errors, softening 0 5 10 15 20 % | same with extra T | largest of all, and what 0/20 % alone would give');bad=[]
    for q in frozen.rows():
        T,R,g=q['T'],q['R'],q['sg'];a=[cap(T,R,g,100.,s) for s in S];b=[cap(T,R,g,100.,s,1) for s in S];m=max(a+b);e=max(a[0],a[-1],b[0],b[-1]);bad.append(m-e)
        print('%-38s'%q['name'],' '.join('%.2f'%x for x in a),'|',' '.join('%.2f'%x for x in b),'| %.2f %.2f'%(m,e),flush=True)
    print('largest underestimate from testing only 0 and 20 %%: %.3f'%max(bad))
if __name__=='__main__':globals()[sys.argv[1]]()
