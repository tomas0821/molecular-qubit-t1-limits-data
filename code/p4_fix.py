"""P4 step 2: pure axial and in-plane rates behind each pair of positions, R(th) = Rpar cos2 + Rperp sin2, and caps (threshold 6.2) for them.
Checks: third positions that were not used; echo weight drifting by 2 with T along the axis (up/down) or at intermediate angles (mid). Args: i n"""
import sys,numpy as np
from scipy.optimize import least_squares
import table as t,frozen
from p3 import M,VAR
from p4_lib import *
D=6.2;u=(np.arange(300)+.5)/300;C='../input/T1/'
Q=[('CuTPP','CuTPP',9740.4,2915,3498,'CuTPP_Kazm2024_par','CuTPP_Kazm2024_perp',{}),('CuOEP','CuOEP',9733.2,2910,3491,'CuOEP_Kazm2024_par','CuOEP_Kazm2024_perp',{}),
 ('CuPc 9.49 GHz','CuPc',9490,3060,3290,'CuPc_Follmer2020_X_0p1pct_306mT','CuPc_Follmer2020_X_0p1pct_329mT',{3420:'CuPc_Follmer2020_X_0p1pct_342mT'}),
 ('CuPc 9.46 GHz','CuPc',9460,3060,3290,'CuPc_Follmer2020_X_0p1pct_306mT','CuPc_Follmer2020_X_0p1pct_329mT',{3420:'CuPc_Follmer2020_X_0p1pct_342mT'}),
 ('CuPc 9.52 GHz','CuPc',9520,3060,3290,'CuPc_Follmer2020_X_0p1pct_306mT','CuPc_Follmer2020_X_0p1pct_329mT',{3420:'CuPc_Follmer2020_X_0p1pct_342mT'}),
 ('CrN(TPP)','CrNTPP',9863,3605,3539,'CrNTPP_Eaton2025_TiOTPP_0p05pct_F2','CrNTPP_Eaton2025_TiOTPP_0p05pct_F1',{}),
 ('VOPc Lohaus','VOPc',9700,3130,3370,'VOPc_Lohaus2024_par','VOPc_Lohaus2024_perp',{3439:'VOPc_Lohaus2024_powderline'}),
 ('VOPc Follmer','VOPcF',9480,3030,3290,'VOPc_Follmer2020_X_0p1pct_303mT','VOPc_Follmer2020_X_0p1pct_329mT',{3356:'VOPc_Follmer2020_X_0p1pct_335p6mT',3860:'VOPc_Follmer2020_X_0p1pct_386mT'}),
 ('VOPyz','VOPyz',9700,2944,3368,'VOPyzPzDIPP_Lohaus2024_par','VOPyzPzDIPP_Lohaus2024_perp',{3439:'VOPyzPzDIPP_Lohaus2024_powderline'})]
ang=lambda z:np.exp(z[0])*u*u+np.exp(z[1])*(1-u*u)
def solve(w1,w2,a1,a2):
    s=least_squares(lambda z:[np.log(app(w1,u,ang(z))/a1),np.log(app(w2,u,ang(z))/a2)],np.log([a1*.9,a2*1.1]),diff_step=1e-4);return s.x if abs(s.fun).max()<1e-3 else np.array([np.nan]*2)
FR={q['name']:q for q in frozen.rows()}
caps=lambda T,R,sg:'%.2f/%.2f'%((lambda v:(v[0],max(v)))([M(T,*x).cap(R,sg,D) for x in VAR]))
if __name__=='__main__':
    for nm,sy,nu,B1,B2,f1,f2,ex in Q[int(sys.argv[1])::int(sys.argv[2])]:
        T1,A1=t.load(C+f1+'.csv');T2,A2=t.load(C+f2+'.csv');k=(T2>=T1[0]-1)&(T2<=T1[-1]+1);T=T2[k];a2=A2[k];a1=np.exp(np.interp(np.log(T),np.log(T1),np.log(A1)))
        sg=(FR[f2]['sg'] if f2 in FR else .1*np.ones(len(T2)))
        if len(sg)!=len(T2):sg=.1*np.ones(len(T2))
        s2=sg[k];s1=np.full(len(T),FR[f1]['base'] if f1 in FR else .1);h=(T-T[0])/(T[-1]-T[0])
        for fw in(10,25):
            w1,w2=weights(sy,nu,B1,fw,u),weights(sy,nu,B2,fw,u);out=[]
            print('== %s, linewidth %d G, T'%(nm,fw),T.round().astype(int),'(%d of %d points)'%(k.sum(),len(k)))
            for lab,dr in(('none',None),('up',lambda d:1+d*u*u),('down',lambda d:1/(1+d*u*u)),('mid',lambda d:1/(1+d*4*u*u*(1-u*u)))):
                W=[(w1*(dr(d) if dr else 1),w2*(dr(d) if dr else 1)) for d in h];Z=np.array([solve(*w,x,y) for w,x,y in zip(W,a1,a2)])
                ok=np.isfinite(Z[:,0])
                if not ok.all():
                    out.append(lab+': no solution at '+str(T[~ok].round().astype(int))+' K, left out below')
                    if ok.sum()<5:continue
                T0,a10,a20,s10,s20=T,a1,a2,s1,s2;T,a1,a2,s1,s2,Z=T[ok],a1[ok],a2[ok],s1[ok],s2[ok],Z[ok];W=[w for w,o in zip(W,ok) if o]
                mean=np.array([w2@ang(z)/w2.sum() for z in Z]);J=np.array([[(solve(*w,x*1.05,y)[1]-z[1])/np.log(1.05),(solve(*w,x,y*1.05)[1]-z[1])/np.log(1.05)] for w,x,y,z in zip(W,a1,a2,Z)]);sp=np.hypot(J[:,0]*s1,J[:,1]*s2)
                if not np.isfinite(sp).all():out.append(lab+': error propagation failed at '+str(T[~np.isfinite(sp)].round().astype(int))+'; caps with 0.2 there');sp=np.where(np.isfinite(sp),sp,.2)
                out.append('%s: caps, position with fixed weights %s, pure in-plane %s'%(lab,caps(T,mean,s2),caps(T,np.exp(Z[:,1]),sp)))
                if lab=='none':
                    print('   published anisotropy',(a2/a1).round(1),'\n   pure anisotropy     ',np.exp(Z[:,1]-Z[:,0]).round(1),'\n   in-plane/published  ',(np.exp(Z[:,1])/a2).round(2),' mean/published',(mean/a2).round(2),' error of ln R in-plane',sp.round(2))
                    for B,f in ex.items():
                        T3,A3=t.load(C+f+'.csv');g=(T3>=T[0]-1)&(T3<=T[-1]+1);w=weights(sy,nu,B,fw,u);p=[app(w,u,ang([np.interp(np.log(x),np.log(T),Z[:,j]) for j in(0,1)])) for x in T3[g]];print('   not used, %d G: predicted/measured'%B,(np.array(p)/A3[g]).round(2))
                T,a1,a2,s1,s2=T0,a10,a20,s10,s20
            print('   as published',caps(T,a2,s2));print('   '+'\n   '.join(out),flush=True)
