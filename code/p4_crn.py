"""P4 step 3: CrN(TPP) near-plane position F1 without using F2 (its field is not given exactly). The true axial rate is set to 0, 0.5 or 1 times the published F2 rate.
Then CuTPP with a second angular law and stronger loss of the intermediate angles (the published 100 K and 293 K spectra of CuTiPP differ there by about 3)."""
import numpy as np
from scipy.optimize import brentq
from p4_lib import *
from p4_fix import caps,FR,C,u,t,solve,ang
q=FR['CrNTPP_Eaton2025_TiOTPP_0p05pct_F1'];T,R=q['T'],q['R'];T2,A=t.load(C+'CrNTPP_Eaton2025_TiOTPP_0p05pct_F2.csv');A=np.exp(np.interp(np.log(T),np.log(T2),np.log(A)))
print('CrN(TPP) F1, as published',caps(T,R,q['sg']));h=(T-T[0])/(T[-1]-T[0])
for nu in(9700,9863):
    for fw in(18,25,40):
        G=np.arange(3300,3680,2.) ;sp=spectrum('CrNTPP',nu,G,fw);B=G[sp.argmax()];w=weights('CrNTPP',nu,B,fw,u)
        for k in(1e-3,.5,1):
            for lab,d in(('fixed',0),('axis x2 up',1),('axis x2 down',-1)):
                if d and k!=1:continue
                W=[w*(1+x*u*u)**d for x in h] if d else [w]*len(T)
                P=np.array([np.exp(brentq(lambda z:np.log(app(v,u,k*a*u*u+np.exp(z)*(1-u*u))/r),np.log(r)-1,np.log(r)+2)) for v,a,r in zip(W,A,R)])
                print('  %.3f GHz, %d G, axial rate x%.1f, weight %s: in-plane/published %.3f to %.3f, caps in-plane %s'%(nu/1e3,fw,k,lab,(P/R).min(),(P/R).max(),caps(T,P,q['sg'])))
q=FR['CuTPP_Kazm2024_perp'];T,R=q['T'],q['R'];T1,A1=t.load(C+'CuTPP_Kazm2024_par.csv');a1=np.exp(np.interp(np.log(T),np.log(T1),np.log(A1)));h=(T-T[0])/(T[-1]-T[0])
w1,w2=weights('CuTPP',9740.4,2915,15,u),weights('CuTPP',9740.4,3498,15,u)
print('CuTPP perpendicular position, as published',caps(T,R,q['sg']))
from scipy.optimize import least_squares
for c in(-.5,0,.5,1.):
    law=lambda z:(np.exp(z[0])*u*u+np.exp(z[1])*(1-u*u))*np.exp(c*4*u*u*(1-u*u))
    for loss in(0,3):
        Z=[];
        for x,a,r in zip(h,a1,R):
            g=1/(1+loss*x*4*u*u*(1-u*u));s=least_squares(lambda z:[np.log(app(w1*g,u,law(z))/a),np.log(app(w2*g,u,law(z))/r)],np.log([a*.9,r*1.1]),diff_step=1e-4);Z.append(s.x if abs(s.fun).max()<1e-3 else [np.nan]*2)
        Z=np.array(Z);ok=np.isfinite(Z[:,0]);m=np.array([w2@law(z)/w2.sum() for z in Z[ok]])
        print('  angles near 45 deg x%.2f, echo loss there x%d: solved %d of %d, pure anisotropy %s, caps fixed weights %s, in-plane %s'%(np.exp(c),1+loss,ok.sum(),len(T),np.exp(Z[ok,1]-Z[ok,0]).round(1),caps(T[ok],m,q['sg'][ok]),caps(T[ok],np.exp(Z[ok,1]),1.2*q['sg'][ok])))
