"""Windows of two published claims without the hottest points (all allowances, 100 K; random, realistic, worst case).
VO(TPP) near plane, modes <= 16.1 cm-1 (Garlatti) and CuPc 329 mT, modes <= 50 cm-1 (Lohaus). Arg: 0 or 1."""
import sys;i=int(sys.argv[1]);sys.argv=['p6','none']
import numpy as np,p6
s,E=(('VOTPP_Eaton2025_TiOTPP_0p05pct_F2',16.1),('CuPc_Follmer2020_X_0p1pct_329mT',50.))[i];q=p6.Q[s];T,R,sg=q['T'],q['R'],q['sg']
for lab,g,k in [('all points',T<999,1),('T<=200',T<=200,1),('T<=160',T<=160.6,1)]+([('hot rates +10 %',T<999,1.1)] if i==0 else []):
    r=np.where(1/R<.76,R*k,R) if i==0 else R
    print(s[:34],'modes <= %.1f'%E,lab,g.sum(),*p6.three(T[g],r[g],sg[g],(0,E),100.),flush=True)
