"""P6: published claims against the selected series. Sections: garlatti | santanni | eaton | lohaus i n.
mx = largest share of a window of modes, mn = smallest share (1 minus the largest share of everything else, background included). Threshold 6.2, error cases as in P5.
Softening acts on modes up to max(100, upper edge); the extra power of T on all modes up to the upper edge."""
import sys,csv,numpy as np
from scipy.optimize import nnls
import p3,frozen,table as tb,p5_quick as pq
from p5 import V,D,k
from iso import crit,stat
G=np.unique(np.r_[p3.G,16.1,16.3,50,50.3,56,56.3,58.5,58.8,185,185.6]);Q={q['name']:q for q in frozen.rows()}
class W(p3.M):
    def __init__(o,T,win,Ts,s=0.,mix=0,u=2,comp=False):
        a,b=win;top=b if b<1e3 else a;TT=np.r_[T,Ts][:,None];q=np.where(G<=max(100,top),1-s*TT/300,1.);K=p3.f(G*q,TT)/q**u;lo=(G>a)&(G<=b);E=G
        if mix:g=G<=top;K=np.c_[K,K[:,g]*TT/100];lo=np.r_[lo,lo[g]]
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];l=np.r_[lo,False,False].astype(float);o.K=K[:-1];o.lo=1-l if comp else l
def mx(T,R,sg,win,Ts,d=0.,comp=False):
    v=[pq.cap(W(T,win,Ts,*x,comp=comp),R,sg,d) for x in V];return np.array([v[0],max(v)])
def three(T,R,sg,win,Ts,comp=False):
    """random, realistic, worst case; each harmonic and over all variants"""
    a=mx(T,R,sg,win,Ts,0.,comp);e=np.zeros(len(T));e[0]=.1;x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5;w=[mx(T,R*np.exp(s*y),sg,win,Ts,0.,comp) for y in(e,.1*(T>=80),.2*x) for s in(1,-1)]
    for dT in(-1,1):T2=T.copy();T2[0]+=dT;w.append(mx(T2,R,sg,win,Ts,0.,comp))
    r=np.array([a,np.max(np.r_[w,[a]],0),mx(T,R,sg,win,Ts,.1,comp)]);return 1-r if comp else r
fmt=lambda r:'harmonic %.2f %.2f %.2f | all allowances %.2f %.2f %.2f'%(*r[:,0],*r[:,1])
sec=sys.argv[1]
if sec=='garlatti':
    q=Q['VOTPP_Eaton2025_TiOTPP_0p05pct_F2'];c=mx(q['T'],q['R'],q['sg'],(0,48.4),100.);print('check against P5 (0.171 0.419): %.3f %.3f'%tuple(c))
    print('largest share; columns: random, realistic, worst case')
    for nm in('VOTPP_Yama2018_TiOTPP_2pct','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','VOTPP_Eaton2025_TiOTPP_0p05pct_F1'):
        q=Q[nm];T=q['T']
        for E in(48.4,16.1):
            for Ts in(60.,100.,150.,T[-1]):print('%-36s modes <= %.1f, %3.0f K:'%(nm,E,Ts),fmt(three(T,q['R'],q['sg'],(0,E),Ts)),flush=True)
if sec=='santanni':
    for nm in('CuPc_Santanni2021_stretched','CuTTDPz_Santanni2021_stretched','CuPc_Follmer2020_X_0p1pct_329mT','CuPc_Follmer2020_X_0p1pct_306mT'):
        q=Q[nm]
        for Ts in(60.,100.,150.):print('%-34s largest share of modes <= 58.5, %3.0f K:'%(nm,Ts),fmt(three(q['T'],q['R'],q['sg'],(0,58.5),Ts)),flush=True)
if sec=='eaton':
    import eaton_fit_params as ep
    print('Eaton Table 2 fits against the caps at their own Debye energy, 100 K')
    for lab,(a,b,A,th,AR,Dl,AL) in ep.P.items():
        q=Q[a];T,R=q['T'],q['R'];p=np.array([ep.parts(x,A,th,AR,Dl,AL) for x in T]);y=np.log(p.sum(1)*1e-6/R);h=ep.parts(100.,A,th,AR,Dl,AL);r=three(T,R,q['sg'],(0,float(th)),100.)
        print('  %-14s thetaD %d: fitted Raman share %.2f, caps %s | fit/measured rate at this position %.2f to %.2f'%(lab,th,h[1]/sum(h),fmt(r),np.exp(y.min()),np.exp(y.max())),flush=True)
if sec=='cross':
    for nm in('VOTPP_Yama2018_TiOTPP_2pct','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuPc_Follmer2020_X_0p1pct_329mT'):
        q=Q[nm]
        for E in(48.4,16.1,58.5):
            for d in(0.,.1):print(nm,'modes <= %.1f, %s: harmonic share below one half from'%(E,'worst case' if d else 'random'),next((x for x in range(40,int(q['T'][-1])+1,5) if pq.cap(W(q['T'],(0,E),float(x)),q['R'],q['sg'],d)<.5),None),'K',flush=True)
if sec=='lohaus':
    def dig(f,Tm):
        r=sorted((float(x['T_K']),1/float(x['R_per_us'])) for x in csv.DictReader(open('../input/lohaus/'+f)) if x['seq']=='IR' and 'perp' in x['field'] and 1/float(x['R_per_us'])>=.3);T,t=np.array([x for x in r if 39.5<=x[0]<=Tm]).T;return dict(T=T,R=1/t,sg=.1*np.ones(len(T)))
    S=[(n,Q[n]) for n in('CuPc_Follmer2020_X_0p1pct_329mT','CuPc_Follmer2020_X_0p1pct_306mT','CuOEP_Kazm2024_perp','CuOEP_Kazm2024_par')]+[('CuPc_Lohaus_digitised',dig('CuPc_T1_figS52.csv',160)),('CuOEP_Lohaus_digitised',dig('CuOEP_T1_figS52.csv',300))]
    for nm,q in S[int(sys.argv[2])::int(sys.argv[3])]:
        T,R,sg=q['T'],q['R'],q['sg']
        for Ts in(x for x in(60.,100.,150.) if x<=T[-1]+1):
            for lab,w,c in(('0-50 largest',(0,50),0),('50-185 largest',(50,185),0),('50-185 smallest',(50,185),1),('>185 largest',(185,1e5),0),('>185 smallest',(185,1e5),1)):print('%-33s %3.0f K %-15s'%(nm,Ts,lab),fmt(three(T,R,sg,w,Ts,bool(c))),flush=True)
