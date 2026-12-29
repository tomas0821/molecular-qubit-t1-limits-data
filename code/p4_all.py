"""P4 step 4: every row behind the two main claims. Caps (harmonic/largest, threshold 6.2) of the published 1/e rate and of the mean rate at fixed orientation weights,
when the echo weight stays fixed, doubles or halves near the axis, or falls 4 times near 45 degrees between the lowest and highest T. Also predictions for Fig. S34 of Kazmierczak 2024 (four fields, 100 K)."""
import numpy as np
from p4_lib import *
import p4_lib
from p4_fix import caps,FR,C,u,t,solve,ang
S['VOTPPt']=(1.961,1.984,480,170,3.5,0,((1.,1.),));S['VOTPPz']=(1.961,1.9845,483,169,3.5,0,((1.,1.),));S['VOOEP']=(1.961,1.9845,478,164,3.5,0,((1.,1.),))
P=[('CuTPP',9740.4,2915,3498,'CuTPP_Kazm2024_par','CuTPP_Kazm2024_perp'),('CuTiPP',9740,2925,3505,'CuTiPP_Kazm2024_par','CuTiPP_Kazm2024_perp'),('CuOEP',9733.2,2910,3491,'CuOEP_Kazm2024_par','CuOEP_Kazm2024_perp'),
 ('CuPc',9490,3060,3290,'CuPc_Follmer2020_X_0p1pct_306mT','CuPc_Follmer2020_X_0p1pct_329mT'),('VOTPPt',9863,2980,3423,'VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_Eaton2025_TiOTPP_0p05pct_F2'),
 ('VOTPPz',9863,2976,3422,'VOTPP_Eaton2025_ZnTPP_0p05pct_F1','VOTPP_Eaton2025_ZnTPP_0p05pct_F2'),('VOOEP',9863,2982,3427,'VOOEP_Eaton2025_ZnOEP_0p05pct_F1','VOOEP_Eaton2025_ZnOEP_0p05pct_F2')]
for sy,nu,B1,B2,f1,f2 in P:
    T1,A1=t.load(C+f1+'.csv');T2,A2=t.load(C+f2+'.csv');k=(T2>=T1[0]-1)&(T2<=T1[-1]+1);T=T2[k];a2=A2[k];a1=np.exp(np.interp(np.log(T),np.log(T1),np.log(A1)));h=(T-T[0])/(T[-1]-T[0])
    e=[FR[f]['base']*np.ones(len(T)) for f in(f1,f2)];w=[weights(sy,nu,B,12,u) for B in(B1,B2)]
    for j,B in enumerate((B1,B2)):print('%s %d G:'%(sy,B),describe(w[j],u),'| published',caps(T,(a1,a2)[j],e[j]),'(%d points)'%len(T))
    for lab,g in(('fixed',lambda x:1+0*u),('axis x2 up',lambda x:1+x*u*u),('axis x2 down',lambda x:1/(1+x*u*u)),('45 deg x4 down',lambda x:1/(1+3*x*4*u*u*(1-u*u)))):
        Z=np.array([solve(w[0]*g(x),w[1]*g(x),p,q) for x,p,q in zip(h,a1,a2)]);ok=np.isfinite(Z[:,0]);m=[np.array([w[j]@ang(z)/w[j].sum() for z in Z[ok]]) for j in(0,1)]
        if lab=='fixed':Z0=Z
        print('   %-15s solved %d of %d | near axis %s | near plane or 2nd peak %s'%(lab,ok.sum(),len(T),*[caps(T[ok],m[j],e[j][ok]) for j in(0,1)]),flush=True)
    if sy in('CuTPP','CuOEP','CuTiPP'):
        i=np.argmin(abs(T-100));F=(2800,3015,3260,3387) if sy!='CuTiPP' else (2920,3130,3390,3505);n0={'CuTPP':9397,'CuOEP':9406,'CuTiPP':9739}[sy]
        print('   100 K, T1 in us predicted at',F,'G:',[round(1/app(weights(sy,n0,B,12,u),u,ang(Z0[i])),2) for B in F],'measured pair',round(1/a1[i],2),round(1/a2[i],2))
