"""Isotonic test. If all modes <=Ec (any couplings>=0, plus a+bT), R/f(Ec,T) is non-increasing in T.
Holds for the 1/e time of any mixture of recoveries: R_i(T2)<=g R_i(T1) => M_T2(t)>=M_T1(g t).
Least favourable null: R=f(Ec) exactly -> flat + noise; critical value by MC."""
import csv,sys,os,numpy as np
from scipy.optimize import brentq
k=.695035
def lf(E,T,p=0,s=0.):
    e=E*(1-s*T/300); x=e/(2*k*T)
    return -2*np.log(2*np.sinh(x))-(2*np.log(1-s*T/300) if s else 0)+p*np.log(T)
def pava_dec(y,w):
    b=[]
    for v,ww in zip(y,w):
        b.append([v,ww,1])
        while len(b)>1 and b[-2][0]<b[-1][0]:
            v2,w2,n2=b.pop();v1,w1,n1=b.pop();b.append([(v1*w1+v2*w2)/(w1+w2),w1+w2,n1+n2])
    return np.concatenate([[v]*n for v,_,n in b])
def stat(y,sg): w=1/sg**2; return (w*(y-pava_dec(y,w))**2).sum()
_c={}
def crit(n,q=.95):
    if n not in _c:
        r=np.random.default_rng(1);o=np.ones(n);_c[n]=np.quantile([stat(r.normal(size=n),o) for _ in range(3000)],q)
    return _c[n]
def emin(T,R,sg,p=0,s=0.):
    c=crit(len(T));g=lambda E:stat(np.log(R)-lf(E,T,p,s),sg)-c
    if g(1.)<=0:return 0.
    if g(1500)>0:return np.inf
    return brentq(g,1.,1500,xtol=.5)
