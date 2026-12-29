"""P4 step 1: orientation content of the published field positions; check against the vanadyl prototype first."""
import numpy as np
from p4_lib import *
u=(np.arange(1500)+.5)/1500
print('check, VO(TPP)/TiO(TPP) 9.863 GHz (prototype: 3422 G sin2 0.96, 0.79 within 15 of the plane; 2980 G sin2 0.03; both at 15 G)')
for B in(3422,2980):print(B,describe(weights('VOTPP',9863,B,15,u),u))
t=np.linspace(0,1,40);r=np.exp(np.linspace(0,1,40));w=np.ones(40);x=app(w,t,r);print('1/e solver residual %.1e'%(np.mean(np.exp(-r/x))-np.exp(-1)))
P=[('CuOEP',9733.2,(2910,3491)),('CuTPP',9740.4,(2915,3498)),('CuPc',9490,(3060,3290,3420)),('VOPc',9700,(3130,3370,3439)),('VOPyz',9700,(2944,3368,3439))]
for n,nu,Bs in P:
    G=np.arange(2600,3750,10.);
    for fw in(10,25):
        sp=spectrum(n,nu,G,fw);sp/=sp.max();pk=[(int(G[i]),round(float(sp[i]),2)) for i in range(1,len(G)-1) if sp[i]>sp[i-1] and sp[i]>=sp[i+1]];print('\n%s %.1f GHz, linewidth %d G; echo maxima (G, height): %s'%(n,nu/1e3,fw,pk))
        for B in Bs:print('  %d G (height %.2f):'%(B,np.interp(B,G,sp)),describe(weights(n,nu,B,fw,u),u))
for fw in(18,25):
    G=np.arange(3380,3680,2.);sp=spectrum('CrNTPP',9863,G,fw);b=G[sp.argmax()];z=9863/(1.957*muB);print('\nCrN(TPP) 9.863 GHz, linewidth',fw,'G; maximum at',b)
    for B,k in((b,'F1, maximum'),(z,'F2, axial turning point'),(z+10,'F2, 10 G further out')):print('  %d G (%s):'%(B,k),describe(weights('CrNTPP',9863,B,fw,u),u))
