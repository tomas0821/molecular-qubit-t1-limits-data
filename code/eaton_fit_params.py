"""Fit of Eaton 2025 (10.1021/jacs.5c01962, Table 2) for VO(TPP) in TiO(TPP), near axis (Eq. 2 there = direct + Debye Raman + local mode) against the free-coupling caps.
Eq. 2 is inside the model class: T^9 J8 = int E^8 n(n+1) dE. Raman share is for modes <= thetaD (50-56 cm-1), so caps are taken at Ec=thetaD."""
import sys,numpy as np,share as h,table as t
from scipy.integrate import quad
k=.695035
P={'VOTPP/TiO par':('VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_Eaton2025_TiOTPP_0p05pct_F5',13,56,.15e5,195,.88e5)}
def J8(z):return quad(lambda x:x**8*np.exp(x)/np.expm1(x)**2,1e-9,z)[0]
def parts(T,A,th,AR,D,AL):
    x=T*k/th;return A*T,AR*x**9*J8(1/x),AL*h.f(D,T)
def avg(a,b):
    T,R=t.load('../input/T1/'+a+'.csv')
    if b:
        U,Q=t.load('../input/T1/'+b+'.csv');m=(T>=U[0])&(T<=U[-1]);T,R=T[m],R[m];R=2/(1/R+1/np.exp(np.interp(np.log(T),np.log(U),np.log(Q))))
    return T,R
