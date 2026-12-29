"""Supporting calculations. Settings of p5.py unless stated: threshold 6.2, 18 variants, error cases random / realistic / worst (any +-10 %).
Sections: half | cold | repeats | power | err15 | powder | integral | mix | newdata | single | calc | level | sharp | levelcov (extra growth that levels off) | first | from (dependence on single points) | small (single numbers); then slice i n.
Stretching exponents are read from ../input/exponents.csv (series,T_K,exponent)."""
import os,sys,csv,numpy as np
from scipy.special import gamma
from scipy.optimize import brentq,curve_fit
import p3,p5,frozen,table as tb,share,p5_quick as pq
D=6.2;f=p3.f;KEY=p5.KEY
def faults(T,R):
    """the realistic faults of P5, one at a time, after the unperturbed data"""
    e=np.zeros(len(T));e[0]=.1;x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5;o=[(T,R)]+[(T,R*np.exp(s*y)) for y in(e,.1*(T>=80),.2*x) for s in(1,-1)]
    for dT in(-1,1):T2=T.copy();T2[0]+=dT;o.append((T2,R))
    return o
class H(p3.M):
    """modes up to E are 'low'; the grid follows E; extra growth T^p"""
    def __init__(o,T,E,Ts,s=0.,mix=0,u=2,p=1.):
        G=np.r_[np.geomspace(min(2,E/2),E,14),np.geomspace(E*1.004,max(330,2*E),34),np.geomspace(max(340,2.05*E),3500,14)];TT=np.r_[T,Ts][:,None];q=np.where(G<=max(100,E),1-s*TT/300,1.);K=f(G*q,TT)/q**u;lo=G<=E*1.0001
        if mix:K=np.c_[K,K[:,lo]*(TT/100)**p];lo=np.r_[lo,np.ones(lo.sum(),bool)]
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];o.K=K[:-1];o.lo=np.r_[lo,False,False].astype(float)
def cannot(m,R,sg,d=0.):
    """True if the low modes cannot carry half of the rate"""
    if d==0:
        c0,_,h=m.fit(R,sg);return h<.5 and m.fit(R,sg,.5)[0]-c0>D
    c0,h=pq.fit(m,R,sg,d);return h<.5 and pq.fit(m,R,sg,d,.5)[0]-c0>D
def half(test,lo=2.,hi=300.,tol=.5):
    if not test(lo):return 0.
    if test(hi):return hi
    while hi-lo>tol:
        c=(lo+hi)/2
        if test(c):lo=c
        else:hi=c
    return (lo+hi)/2
def three(T,R,sg,sgf=None):
    c=p5.caps(dict(T=T,R=R,sg=sg,base=.1,sig=lambda b:sg),100.);return 'harmonic %.3f %.3f %.3f | every allowance %.3f %.3f %.3f'%(*[c[k][0] for k in('rand','real','s10')],*[c[k][1] for k in('rand','real','s10')])
sec=sys.argv[1];i,n=(int(sys.argv[2]),int(sys.argv[3])) if len(sys.argv)>3 else (0,1)
main=[q for q in frozen.rows(('MAIN',))];N={q['name']:q for q in frozen.rows()}
if sec=='half':   # energy below which modes cannot carry half of the rate; 100 K random, worst, every allowance+realistic; then worst at 80 and 150 K
    for q in main[i::n]:
        T,R,sg=q['T'],q['R'],q['sg'];o=[half(lambda E:cannot(H(T,E,100.),R,sg)),half(lambda E:cannot(H(T,E,100.),R,sg,.1))]
        o.append(half(lambda E:all(cannot(H(t,E,100.,*v),r,sg) for v in p5.V for t,r in faults(T,R)),tol=1.))
        for Ts in(80.,150.):o.append(half(lambda E:cannot(H(T,E,Ts),R,sg,.1)) if T[-1]>=Ts-1 else np.nan)
        print(q['name'],*['%.0f'%x for x in o],flush=True)
if sec=='cold':   # the same limits with the colder points of the same tables
    for tm in(40,25,20,10):
        z={q['name']:q for q in frozen.rows(Tmin=tm)}
        if i==0:
            for k in KEY:q=z[k];print('from %d K'%tm,k,len(q['T']),'coldest %.1f'%q['T'][0],three(q['T'],q['R'],q['sg']),flush=True)
        if i==1:
            for k in('VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_Eaton2025_ZnTPP_0p05pct_F1'):q=z[k];print('from %d K'%tm,k,len(q['T']),'modes up to 2 meV, harmonic, random / worst: %.3f %.3f'%tuple(pq.cap(H(q['T'],16.13,100.),q['R'],q['sg'],d) for d in(0.,.1)),flush=True)
            c=[(k,pq.cap(p5.M(z[k]['T']),z[k]['R'],z[k]['sg'],.1)) for k in[a['name'] for a in main]];print('from %d K: harmonic worst case below one half in'%tm,sum(x<.5 for _,x in c),'series; points',sum(len(z[k]['T']) for k,_ in c),flush=True)
def load(nm,b,Tmin=40):
    T,R=tb.load('../input/T1/'+nm+'.csv',Tmin,300);return T,R,share.sig(nm,R,b)
if sec=='repeats':   # series set aside by rule R4
    L=[r['series'] for r in csv.DictReader(open('../series.csv')) if r['rule']=='R4' or ('CuPc_Follmer' in r['series'] and ('342mT' in r['series'] or '_Q_' in r['series']))][i::n]
    for nm in L:
        T,R,sg=load(nm,.15 if '306mT' in nm else .1)
        if len(T)<5 or T[-1]<99:print(nm,'too short',len(T),T[-1]);continue
        print(nm,len(T),three(T,R,sg) if 'CuPc' in nm else 'harmonic random / worst %.3f %.3f'%tuple(pq.cap(p5.M(T),R,sg,d) for d in(0.,.1)),flush=True)
if sec=='power':  # one extra factor T^p instead of T: largest over softening, realistic errors and worst case
    for k in KEY[i::n]:
        q=N[k];T,R,sg=q['T'],q['R'],q['sg'];o=[]
        for p in(.6,.8,1.,1.2,1.4):
            mm=lambda t:[H(t,48.4,100.,s,1,u,p) for s,m,u in p5.V if m]
            o.append('p=%.1f %.3f %.3f'%(p,max(x.cap(r,sg,D) for t,r in faults(T,R) for x in mm(t)),max(pq.cap(x,R,sg,.1) for x in mm(T))))
        print(k,' | '.join(o),flush=True)
if sec=='err15':
    for k in KEY:q=N[k];sg=q['sig'](.15);print(k,three(q['T'],q['R'],sg),flush=True)
if sec=='single': # which allowance matters, random errors, 100 K
    V=p5.V;c={'harmonic':[],'softening only':[],'extra T only':[],'all':[]}
    for q in main:
        v=[pq.cap(p5.M(q['T'],*x),q['R'],q['sg'],0.) for x in V];c['harmonic'].append(v[0]);c['softening only'].append(max(a for a,x in zip(v,V) if x[1]==0));c['extra T only'].append(max(a for a,x in zip(v,V) if x[0]==0));c['all'].append(max(v))
    for k in c:print(k,'below one half:',sum(np.array(c[k])<.5))
EX={}
if os.path.exists('../input/exponents.csv'):
    for r in csv.DictReader(open('../input/exponents.csv')):EX.setdefault(r['series'],[]).append((float(r['T_K']),float(r['exponent'])))
BETA={a:tuple(zip(*sorted(v))) for a,v in EX.items()}
if sec=='powder':
    q=N['VOTPP_Yama2018_TiOTPP_2pct'];T,R,sg=q['T'],q['R'],q['sg'];b=np.interp(T,*BETA[q['name']]);F=gamma(1/b)/b
    for lab,r,g in(('1/e time',R,T<999),('integral time',R/F,T<999),('1/e time, data up to 160 K',R,T<=160.6)):
        for E in(16.13,48.4):
            t,y,s=T[g],r[g],sg[g];o=[next((x for x in range(40,int(t[-1])+1,5) if cannot(H(t,E,float(x)),y,s,d)),None) for d in(0.,.1)]
            print(lab,'modes up to %.1f: half excluded from (random, worst)'%E,o,'| limits at 100 and 150 K, random / worst:',*['%.2f/%.2f'%tuple(pq.cap(H(t,E,x),y,s,d) for d in(0.,.1)) for x in(100.,150.) if x<=t[-1]],flush=True)
if sec=='mix':    # two recoveries with different low shares, noise-free and with noise; T1 = 1/e time of a stretched fit
    r=np.random.default_rng([8,i]);u=np.geomspace(.02,8,40)
    for k in KEY[i::n]:
        q=N[k];T,sg=q['T'],q['sg'];TS=np.r_[T,100.];res=[]
        for _ in range(600):
            z=r.uniform(0,1,2);w=r.uniform(.1,.9);w=np.array([w,1-w]);a=np.array([1.,10**r.uniform(0,1.56)]);S=np.array([a[j]*(z[j]*f(e,TS)/f(e,100.)+(1-z[j])*f(h,TS)/f(h,100.)) for j,(e,h) in enumerate(zip(r.uniform(4,48.4,2),r.uniform(60,600,2)))])
            te=np.zeros(len(TS));be=te.copy()
            for m in range(len(TS)):
                t0=brentq(lambda t:w@np.exp(-S[:,m]*t)-np.exp(-1),0,1/S[:,m].min()*1.0001);y=w@np.exp(-np.outer(S[:,m],u*t0))
                te[m],be[m]=curve_fit(lambda x,A,B:np.exp(-(x/A)**B),u,y,p0=(1.,.9),bounds=((.1,.2),(10,1.5)))[0]*np.array([t0,1]) if S[:,m].max()/S[:,m].min()>1.02 else (t0,1.)
            s0=S[:,-1];mean=(w*s0)@z/(w@s0);g=w*s0*np.exp(-s0*te[-1]);now=g@z/g.sum();M=p5.M(T);R=1/te[:-1];c0,_,h=M.fit(R,sg);cap=M.cap(R,sg,D);Y=R*np.exp(sg*r.normal(size=len(T)));c1=M.fit(Y,sg)[0];cap1=M.cap(Y,sg,D);res.append((cap,c0,mean,now,be.min(),cap1,c1,be[-1]-be[0]))
        x=np.array(res);ok=x[:,1]<1
        for lab,g in(('all well fitted',ok),('and stretching exponent >= 0.84',ok&(x[:,4]>=.84)),('and stretching exponent >= 0.75',ok&(x[:,4]>=.75))):
            y=x[g];print(k,lab,len(y),'| no noise: limit below share of the mean rate',(y[:,0]<y[:,2]-.02).sum(),'largest miss %.2f'%(y[:,2]-y[:,0]).max(),'; false "below one half"',((y[:,0]<.5)&(y[:,2]>.5)).sum(),'| against the share at the 1/e time',(y[:,0]<y[:,3]-.02).sum(),'%.2f'%(y[:,3]-y[:,0]).max(),((y[:,0]<.5)&(y[:,3]>.5)).sum(),'| with noise, chi2<n+6: ',(q1:=y[y[:,6]<len(T)+6]).shape[0],'below share at 1/e time by more than 0.05:',(q1[:,5]<q1[:,3]-.05).sum(),'false verdicts',((q1[:,5]<.5)&(q1[:,3]>.5)).sum(),flush=True)
        y=x[ok];db=y[:,7]
        for a,b in((-9,.03),(.03,.1),(.1,.2),(.2,9)):
            z=y[(db>a)&(db<=b)];print('BETA',k,'change of the exponent from the first point to 100 K in (%.2f, %.2f]'%(a,b),len(z),'short by more than 0.02:',(z[:,0]<z[:,2]-.02).sum(),'false "below one half":',((z[:,0]<.5)&(z[:,2]>.5)).sum(),flush=True)
if sec=='newdata': # three points added to the measured series; truth = best fit without low modes to the data from 25 K
    r=np.random.default_rng([9,i])
    for k in KEY[i::n]:
        q=N[k];T,R,sg=q['T'],q['R'],q['sg'];c={x['name']:x for x in frozen.rows(Tmin=25)}[k];m=p5.M(c['T']);x0=m.fit(c['R'],c['sg'],0.)[1];o=['now %.2f'%p5.two(T,R,sg)[1]]
        for add in([45.,50.,55.],[25.,30.,35.]):
            for e in(.1,.03):
                z=[]
                for _ in range(15):
                    a=np.array(add);T2=np.r_[T,a];K=p5.M(T2).K;Y=(K@x0)[-3:]*np.exp(e*r.normal(size=3));R2=np.r_[R,Y];s2=np.r_[sg,[e]*3];j=np.argsort(T2);z.append(p5.two(T2[j],R2[j],s2[j])[1])
                o.append('%d-%d K at %d %%: %.2f'%(add[0],add[-1],100*e,np.median(z)))
        print(k,' | '.join(o),flush=True)
if sec=='calc':   # Garlatti's calculated T1 (points read from the figure of 10.1038/s41467-023-36852-y, CC BY 4.0) against the near-axis data
    for k in('VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_Eaton2025_ZnTPP_0p05pct_F1'):
        q=N[k];T=q['T'];S=1/np.exp(np.interp(np.log(T),np.log([30,40,50,75,100,200,300]),np.log([36.4,21,13.6,5.7,3.3,.8,.4])));print(k,'calculated / measured rate',dict(zip(T.round().astype(int).tolist(),(S/q['R']).round(0).astype(int).tolist())))
if sec=='integral': # integral of the stretched recovery, T1/beta*Gamma(1/beta), instead of the 1/e time; exponents from Follmer 2020 (SI Fig. S10) and the data set of Santanni 2021
    for nm in(KEY[1],'CuTTDPz_Santanni2021_stretched'):
        q=N[nm];T,R,sg=q['T'],q['R'],q['sg'];b=np.interp(T,*BETA[nm]);print(nm);print('  1/e time     ',three(T,R,sg));print('  integral time',three(T,R*b/gamma(1/b),sg))
class LV(p3.M):
    """low modes with extra factors g(T) from a list of functions, all mixed freely; grid and softening as in P5"""
    def __init__(o,T,fam,s=0.,u=2,Ts=100.):
        G=p5.G;TT=np.r_[T,Ts][:,None];q=np.where(G<=100,1-s*TT/300,1.);K=f(G*q,TT)/q**u;lo=G<=p5.EC;W=K[:,lo]
        K=np.concatenate([K]+[W*g(TT) for g in fam],1);l=np.zeros(K.shape[1],bool);l[:len(lo)]=lo;l[len(lo):]=True
        K=np.c_[K,np.ones(len(TT)),TT[:,0]/100];K=K/K[-1];o.K=K[:-1];o.lo=np.r_[l,False,False].astype(float)
SO=sorted({(s,u) for s,_,u in p5.V})
stop=lambda a:(lambda t:np.minimum(t,a)/100);above=lambda a:(lambda t:np.maximum(t,a)/100);lin=lambda t:t/100
lor=lambda a:(lambda t:t*100/(t*t+a*a));bend=lambda a,m:(lambda t:t/100/(1+(t/a)**m)**(1/m))
def wide(T):  # constant, T, T up to T0 and then flat, flat up to T0 and then T: spans the growth no faster than T
    a=np.unique(np.r_[T[1:-1],np.arange(60.,201.,20.)]);a=a[(a>T[0])&(a<T[-1])];return [lin]+[stop(x) for x in a]+[above(x) for x in a]
def lims(q,fam,cases=('rand','real','worst')):
    T,R,sg=q['T'],q['R'],q['sg'];g=(lambda t:fam(t)) if fam is wide else (lambda t:fam);o=[]
    for c in cases:
        S=faults(T,R)[1:] if c=='real' else [(T,R)];o.append(max(pq.cap(LV(t,g(T),*v),r,sg,.1 if c=='worst' else 0.) for t,r in S for v in SO))
    return o
P3=lambda o:' / '.join('%.3f'%x for x in o)
if sec=='level':
    for q in main[i::n]:print(q['name'],'as in P5',P3(lims(q,[lin])),'| stops at 100 K',P3(lims(q,[lin,stop(100.)])),'| any growth no faster than T',P3(lims(q,wide)),flush=True)
if sec=='sharp':  # physical and sharper forms, random and realistic errors
    for k in KEY[i::n]:
        q=N[k];c=('rand','real')
        for a in(60.,100.,150.,175.,200.,225.,300.):print(k,'constant + linewidth proportional to T that reaches the detuning at %.0f K:'%a,P3(lims(q,[lor(a)],c)),flush=True)
        for a in(65.,80.,100.,120.,145.,160.,200.):print(k,'constant + T up to %.0f K, then flat:'%a,P3(lims(q,[stop(a)],c)),flush=True)
        for m in(1,2,4,8):print(k,'constant + T/(1+(T/T0)^%d)^(1/%d), largest over T0 of 80-160 K:'%(m,m),P3(np.max([lims(q,[bend(a,m)],c) for a in(80.,100.,120.,160.)],0)),flush=True)
if sec=='levelcov':  # truth at the limit of the widest family; and data whose growth stops at 100 K, share 0.5, read with the family of P5
    r=np.random.default_rng([12,i])
    for k in KEY[i::n]:
        q=N[k];T,R,sg=q['T'],q['R'],q['sg'];F=wide(T);v=max(SO,key=lambda x:pq.cap(LV(T,F,*x),R,sg,0.));m=LV(T,F,*v);z=m.cap(R,sg,D);R0=m.K@m.fit(R,sg,z)[1];b=0
        for _ in range(200):
            Y=R0*np.exp(sg*r.normal(size=len(T)));b+=m.fit(Y,sg)[2]<z and m.fit(Y,sg,z)[0]-m.fit(Y,sg)[0]>D
        w=LV(T,[lin,stop(100.)],0.,2);c=[x.fit(R,sg,.5)[0] for x in(w,LV(T,[lin],0.,2))];R1=w.K@w.fit(R,sg,.5)[1];e=[]
        for _ in range(60):
            Y=R1*np.exp(sg*r.normal(size=len(T)));e.append(max(pq.cap(LV(T,[lin],*x),Y,sg,0.) for x in SO))
        print(k,'widest family: truth at the limit %.3f, missed in %.3f of 200 | share fixed at 0.5: chi2 %.1f if the growth stops at 100 K, %.1f in the form of P5, %d points | data of the first kind: limit of P5 below 0.5 in %.2f of 60, median %.2f'%(z,b/200,*c,len(T),np.mean(np.array(e)<.5),np.median(e)),flush=True)
if sec=='first':  # harmonic limits (random, realistic, worst) from 40 K, without the first point, with the next colder point, and with it instead; then every point left out in turn
    def h3(T,R,sg):return [pq.cap(p5.M(T),R,sg,0.),max(pq.cap(p5.M(t),r,sg,0.) for t,r in faults(T,R)[1:]),pq.cap(p5.M(T),R,sg,.1)]
    A={q['name']:q for q in frozen.rows(Tmin=1)};C={a:[] for a in('from 40 K','without the first point','colder point added','colder point instead')};loo={}
    for q in main:
        T,R,sg=q['T'],q['R'],q['sg'];a=A[q['name']];g=a['T']<T[0]-.01;j=np.where(g)[0][-1:];t2,r2,s2=(np.r_[a[x][j],y] for x,y in zip(('T','R','sg'),(T,R,sg)));nc=len(j);w=np.r_[np.arange(nc),np.arange(nc+1,len(t2))]
        o=[h3(T,R,sg),h3(T[1:],R[1:],sg[1:]),h3(t2,r2,s2),h3(t2[w],r2[w],s2[w]) if nc else h3(T,R,sg)]
        for c,x in zip(C,o):C[c].append(x)
        d=lambda T,R,sg:max((pq.cap(p5.M(np.delete(T,x)),np.delete(R,x),np.delete(sg,x),.1),T[x]) for x in range(len(T)));loo[q['name']]=(o[0][2],d(T,R,sg),d(t2,r2,s2))
        print(q['name'],'next colder point',a['T'][j].round(1),'|',' | '.join(c+' '+P3(x) for c,x in zip(C,o)),flush=True)
    for c in C:print('COUNT below one half',c,'random %d realistic %d worst %d'%tuple((np.array(C[c])<.5).sum(0)))
    z={k:v for k,v in loo.items() if v[0]<.5};print('LEAVE ONE OUT, worst case, of',len(z),'series: survive every removal from 40 K',sum(v[1][0]<.5 for v in z.values()),'; with the colder point added',sum(v[2][0]<.5 for v in z.values()));[print('  ',k,'largest without one point: %.2f (%.0f K) | with the colder point added %.2f (%.0f K)'%(*v[1],*v[2])) for k,v in z.items()]
if sec=='from':   # the four tightest series, realistic errors, by the first temperature used
    for k in KEY[i::n]:
        q=N[k];T=q['T']
        for lab,g in(('from 40 K',T>0),('without the 40 K point',np.arange(len(T))>0),('from 60 K',T>=59.5)):print(k,lab,three(T[g],q['R'][g],q['sg'][g]),flush=True)
if sec=='small':  # single numbers
    q=N['CuTTDPz_Santanni2021_stretched'];T,R,sg=q['T'],q['R'],q['sg'];print('CuTTDPz half-rate energy, harmonic, realistic errors: %.1f'%half(lambda E:all(cannot(H(t,E,100.),r,sg) for t,r in faults(T,R)),tol=.2))
    for k in KEY:
        q=N[k];T,R,sg=q['T'],q['R'],q['sg'];x=p5.M(T).fit(R,sg)[1]
        g=lambda t:np.r_[f(p5.G,t),1,t/100]@(x/np.r_[f(p5.G,100.),1,1.]);print(k,'best harmonic fit: change of T1 per kelvin at 40 K %.1f %%'%(100*(np.log(g(40.5))-np.log(g(39.5)))))
    q=N['VOTPP_Yama2018_TiOTPP_2pct'];T,R,sg=q['T'],q['R'],q['sg'];b=np.interp(T,*BETA[q['name']]);F=gamma(1/b)/b;g=T<=160.6
    for E in(16.13,48.4):print('powder line, integral time, data up to 160 K, modes up to %.1f: worst-case limit at the hottest point (%.0f K) %.2f; half excluded from'%(E,T[g][-1],pq.cap(H(T[g],E,T[g][-1]),(R/F)[g],sg[g],.1)),next((x for x in range(40,int(T[g][-1])+1,5) if cannot(H(T[g],E,float(x)),(R/F)[g],sg[g],.1)),None))
    d=[]
    for q in main:
        T,R,sg=q['T'],q['R'],q['sg'];g=T<=160.6;d.append([abs(pq.cap(p5.M(T),R,sg,e)-pq.cap(p5.M(T[g]),R[g],sg[g],e)) for e in(0.,.1)]+[pq.cap(p5.M(T),R,sg,.1)<.5,pq.cap(p5.M(T[g]),R[g],sg[g],.1)<.5])
    d=np.array(d,float);print('data cut at 160 K: largest change of the harmonic limits, random %.3f worst %.3f; verdicts changed %d'%(d[:,0].max(),d[:,1].max(),(d[:,2]!=d[:,3]).sum()))
