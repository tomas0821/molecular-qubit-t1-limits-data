"""P7, field-position figure: distribution of the angle between field and molecular axis at each simulated field position. Writes ../results/p7_field.out:
name, linewidth (G), 10/50/90 % angles, then the echo weight per degree in 2-degree bins. Same parameters as p4_all.py, p4_pos.py and p4_crn.py."""
import numpy as np
from p4_lib import *
S['VOTPPt']=(1.961,1.984,480,170,3.5,0,((1.,1.),));S['VOTPPz']=(1.961,1.9845,483,169,3.5,0,((1.,1.),));S['VOOEP']=(1.961,1.9845,478,164,3.5,0,((1.,1.),))
P=[('VOTPP_TiO_axis','VOTPPt',9863,2980),('VOTPP_TiO_plane','VOTPPt',9863,3423),('VOTPP_Zn_axis','VOTPPz',9863,2976),('VOTPP_Zn_plane','VOTPPz',9863,3422),('VOOEP_axis','VOOEP',9863,2982),('VOOEP_plane','VOOEP',9863,3427),
 ('CrN_axis','CrNTPP',9863,'z'),('CrN_plane','CrNTPP',9863,'max'),('CuPc_329','CuPc',9490,3290),('CuPc_306','CuPc',9490,3060),('CuTPP_axis','CuTPP',9740.4,2915),('CuTPP_2nd','CuTPP',9740.4,3498),('CuTiPP_axis','CuTiPP',9740,2925),('CuTiPP_2nd','CuTiPP',9740,3505),
 ('CuOEP_axis','CuOEP',9733.2,2910),('CuOEP_2nd','CuOEP',9733.2,3491),('VOPc_337','VOPc',9700,3370),('VOPc_313','VOPc',9700,3130),('VOPyz_337','VOPyz',9700,3368),('VOPyz_294','VOPyz',9700,2944)]
# grid uniform in theta (finer near the axis than a uniform cos grid); powder measure sin(theta)
th=(np.arange(1800)+.5)/20;s=np.sin(np.radians(th));u=np.cos(np.radians(th));f=open('../results/p7_field.out','w')
for n,sy,nu,B in P:
    for fw in((18,25,40) if sy=='CrNTPP' else (10,15,25)):
        b=B
        if B=='z':b=nu/(1.957*muB)
        if B=='max':G=np.arange(3480,3600,2.);b=G[spectrum(sy,nu,G,fw).argmax()]
        w=weights(sy,nu,b,fw,u)*s;w/=w.sum();c=np.cumsum(w);q=[np.interp(x,c,th) for x in(.1,.5,.9)];h=w.reshape(-1,40).sum(1)/2
        f.write('%s %d %.1f %.2f %.2f %.2f '%(n,fw,b,*q)+' '.join('%.5f'%x for x in h)+'\n');print('%-16s %2d G at %.0f: %3.0f %3.0f %3.0f | within 15 of plane %.2f, within 30 of axis %.2f'%(n,fw,b,*q,w[th>75].sum(),w[th<30].sum()),flush=True)
