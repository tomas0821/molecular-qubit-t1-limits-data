"""P7: caps against temperature for figure 3 (settings of P5). Args: i n. Columns: series T, harmonic random/realistic/worst, largest random/realistic/worst"""
import sys,numpy as np,frozen
from p5 import two
S=['CrNTPP_Eaton2025_TiOTPP_0p05pct_F1','CuPc_Follmer2020_X_0p1pct_329mT','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuTPP_Kazm2024_perp','VOPc_Lohaus2024_perp','VOTPP_Eaton2025_TiOTPP_0p05pct_F1']
Q={q['name']:q for q in frozen.rows()}
J=[(s,x) for s in S for x in np.unique(np.r_[np.geomspace(Q[s]['T'][0],Q[s]['T'][-1],24),100.])]
for s,Ts in J[int(sys.argv[1])::int(sys.argv[2])]:
    q=Q[s];T,R,sg=q['T'],q['R'],q['sg'];a=two(T,R,sg,Ts=Ts);e=np.zeros(len(T));e[0]=.1;x=np.log(T/T[0])/np.log(T[-1]/T[0])-.5
    w=[a]+[two(T,R*np.exp(z*y),sg,Ts=Ts) for y in(e,.1*(T>=80),.2*x) for z in(1,-1)]
    for dT in(-1,1):T2=T.copy();T2[0]+=dT;w.append(two(T2,R,sg,Ts=Ts))
    b=np.max(w,0);c=two(T,R,sg,.1,Ts);print(s,'%.2f'%Ts,*['%.3f'%v for v in(a[0],b[0],c[0],a[1],b[1],c[1])],flush=True)
