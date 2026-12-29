"""Further calculations. Sections: mix | free | border.
mix    a sample in which a fraction w of the molecules relaxes only through a 48.4 cm-1 mode, r times faster at 100 K than the rest, which has no low mode; the 1/e time follows the measured data
free   share limits when the rest of the rate may be any non-negative function that does not fall on heating (a step at every temperature) instead of Eq. (1)
border the border below which modes soften (100 cm-1 in the paper)"""
import sys,csv,numpy as np
from scipy.optimize import nnls,brentq,curve_fit
import p3,p5,p5_quick as pq,frozen
G=p3.G;EC=48.4;D=6.2;Q={q['name']:q for q in frozen.rows()};sec=sys.argv[1]
def real(T,R,sg,fn):  # realistic errors of P5: one shared fault at a time
    e=np.zeros(len(T));e[0]=.1;x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5
    w=[fn(T,R*np.exp(s*y),sg) for y in(e,.1*(T>=80),.2*x) for s in(1,-1)]
    for d in(-1,1):T2=T.copy();T2[0]+=d;w.append(fn(T2,R,sg))
    return max(w)
if sec=='mix':
    U=np.geomspace(.02,8,40)
    def sample(T,R,sg,w,r):
        TT=np.r_[T,100.];hi=G[G>EC];K=np.c_[p3.f(hi,TT[:,None]),np.ones(len(TT)),TT/100];fl=p3.f(EC,TT)/p3.f(EC,100.);s100=np.exp(np.interp(np.log(100),np.log(T),np.log(R)))
        for _ in range(12):
            F=r*s100*fl;v=(np.exp(-1)-w*np.exp(-F[:-1]/R))/(1-w);need=-np.log(np.clip(v,1e-12,1-1e-9))*R   # rate the majority must have so that the mixture crosses 1/e at the measured time
            d=(1-w)*np.exp(-need/R);g=d*R/(w*F[:-1]*np.exp(-F[:-1]/R)+(1-w)*need*np.exp(-need/R))/R/sg   # weight: change of ln(rate at 1/e) with that rate
            B=K[:-1]*g[:,None];m=np.linalg.norm(B,axis=0);x,_=nnls(B/m,need*g,maxiter=20000);S=K@(x/m);s100=S[-1]
        F=r*s100*fl;t1=[];be=[]
        for a,b in zip(F,S):
            y=lambda t:w*np.exp(-a*t)+(1-w)*np.exp(-b*t);te=brentq(lambda t:y(t)-np.exp(-1),0,1.0001/min(a,b));t1.append(te)
            be.append(curve_fit(lambda x,A,p:np.exp(-(x/A)**p),U,y(U*te),p0=(1.,.9),bounds=((.05,.2),(20,1.5)))[0][1])
        t1,be=np.array(t1),np.array(be);a,b=F[-1],S[-1];return dict(chi=(((1/t1[:-1]-R)/R/sg)**2).sum(),share=w*a/(w*a+(1-w)*b),e=w*a*np.exp(-a*t1[-1])/(w*a*np.exp(-a*t1[-1])+(1-w)*b*np.exp(-b*t1[-1])),b40=be[0],b100=be[-1],r40=F[0]/S[0],y=1/t1[:-1])
    for n,w,r in(('VOTPP_Eaton2025_TiOTPP_0p05pct_F2',.1,13.4),('CrNTPP_Eaton2025_TiOTPP_0p05pct_F1',.1,10.8),('CuTPP_Kazm2024_perp',.1,13.4),('CuPc_Follmer2020_X_0p1pct_329mT',.1,23.8),('CuPc_Follmer2020_X_0p1pct_329mT',.05,24.)):
        q=Q[n];T,R,sg=q['T'],q['R'],q['sg'];m=p5.M(T);o=sample(T,R,sg,w,r)
        print('%-36s fraction %.2f, %.1f times faster at 100 K (%.0f at %.0f K): chi2 %.2f, plain model %.2f | exponent %.2f at 40 K, %.2f at 100 K | low share of the mean rate %.2f, of the molecules %.2f, at the 1/e time %.2f | limit from the data %.2f, from the 1/e times of the mixture %.2f'%(n,w,r,o['r40'],T[0],o['chi'],m.fit(R,sg)[0],o['b40'],o['b100'],o['share'],w,o['e'],m.cap(R,sg,D),m.cap(o['y'],sg,D)),flush=True)
def free(T,R,sg,d,v,Ts=100.,pen=1e3):
    s,m,u=v;TT=np.r_[T,Ts][:,None];q=1-s*TT/300;g=G[G<=EC];K=p3.f(g*q,TT)/q**u
    if m:K=np.c_[K,K*TT/100]
    S=(TT>=T[None,:]).astype(float);C=np.c_[K/K[-1],S];lo=np.r_[np.ones(K.shape[1]),np.zeros(len(T))];hi=C[-1];C=C[:-1];n=len(T);w=2*np.sinh(d);B=C/(R*sg)[:,None];nn=np.linalg.norm(B,axis=0);a=1/nn
    def fit(z):
        if d==0:A=[B/nn];y=[1/sg];pad=0
        else:A=[np.c_[B/nn,-np.diag(w/sg),np.zeros((n,n))],np.c_[np.zeros((n,len(a))),pen*np.eye(n),pen*np.eye(n)]];y=[np.exp(-d)/sg,pen*np.ones(n)];pad=2*n
        if z is not None:c=(lo-z)*hi*a;A.append(np.r_[pen*c/abs(c).max(),np.zeros(pad)][None]);y.append([0.])
        x,r=nnls(np.vstack(A),np.concatenate(y),maxiter=50000);x=x[:len(a)]*a;return r*r,(lo*hi)@x/(hi@x)
    c0,h=fit(None)
    if fit(.999)[0]-c0<=D:return 1.
    A,Z=h,.999
    while Z-A>.002:
        q=(A+Z)/2
        if fit(q)[0]-c0<=D:A=q
        else:Z=q
    return (A+Z)/2
if sec=='free':
    P={r['series']:r for r in csv.DictReader(open('../limits.csv'))}
    for n,q in Q.items():
        if q['role']!='MAIN' or float(P[n]['cap100_syst10_harmonic'])>=.5:continue
        T,R,sg=q['T'],q['R'],q['sg'];print('%-36s paper: worst %s, every allowance realistic %s | free rest: harmonic random %.3f worst %.3f, every allowance random %.3f realistic %.3f'%(n,P[n]['cap100_syst10_harmonic'],P[n]['cap100_realistic_largest'],free(T,R,sg,0.,(0.,0,2)),free(T,R,sg,.1,(0.,0,2)),max(free(T,R,sg,0.,v) for v in p5.V),real(T,R,sg,lambda t,r,s:max(free(t,r,s,0.,v) for v in p5.V))),flush=True)
class B(p3.M):
    def __init__(o,T,s,mix,u,bd,Ts=100.):
        TT=np.r_[T,Ts][:,None];q=np.where(G<=bd,1-s*TT/300,1.);K=p3.f(G*q,TT)/q**u;lo=G<=EC
        if mix:K=np.c_[K,K[:,lo]*TT/100];lo=np.r_[lo,np.ones(lo.sum(),bool)]
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];o.K=K[:-1];o.lo=np.r_[lo,False,False].astype(float)
if sec=='border':
    for n in p5.KEY:
        q=Q[n];print('%-36s realistic, every allowance, by border:'%n,*['%d: %.3f'%(bd,real(q['T'],q['R'],q['sg'],lambda t,r,s:max(pq.cap(B(t,*v,bd),r,s,0.) for v in p5.V))) for bd in(100,150,180,200,220,260,400,3500)],flush=True)
