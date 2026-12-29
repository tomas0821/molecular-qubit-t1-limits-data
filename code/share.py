"""95 % upper limit on the share of modes<=Ec, free couplings>=0, a+bT (background counted separately); and p_min, the extra power of T low-only modes need."""
import numpy as np,sys
from scipy.optimize import nnls,brentq
import table as t
from iso import crit,stat
k=.695035;Ec=48.4
G=np.r_[np.geomspace(3,48.4,12),np.linspace(56,300,28),np.geomspace(330,1600,10)]
f=lambda E,T:1/(4*np.sinh(E/(2*k*T))**2)
def sig(name,R,base=.1):
    T1=1/R;st=10**(np.floor(np.log10(T1))-1) if 'Follmer' in name else 10**(np.floor(np.log10(T1))-2)
    if 'Follmer' in name:st=np.maximum(st,.1)
    return np.sqrt(base**2+(.29*st*R)**2)
def kern(E,T,s,p):
    q=np.where(E<=100,1-s*T/300,1.);return f(E*q,T)/q**2*(T/100)**(p if E<=Ec else 0)
def cap(T,R,sg,Ts,s=0.,p=0,g=G,d=3.84):
    A=np.array([kern(e,T,s,p) for e in g]+[np.ones_like(T),T/100]).T
    a=np.array([kern(e,np.array([Ts]),s,p)[0] for e in g]+[1.,Ts/100]);w=np.r_[g<=Ec,False,False]
    n=np.linalg.norm(A/(R*sg)[:,None],axis=0);B=A/(R*sg)[:,None]/n;y=1/sg;aa=a/n;aa=aa/aa.max()
    c0=nnls(B,y,maxiter=5000)[1]**2
    def ch(h):return nnls(np.vstack([B,1e3*(w-h)*aa/np.abs(aa).max()]),np.r_[y,0],maxiter=5000)[1]**2-c0-d
    # largest h with ch<=0
    if ch(.999)<=0:return 1.
    hs=np.linspace(.999,0,34);
    for i in range(1,34):
        if ch(hs[i])<=0:return brentq(ch,hs[i],hs[i-1],xtol=.005)
    return np.nan
