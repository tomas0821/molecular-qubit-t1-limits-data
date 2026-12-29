"""Energy floors and the reader of the T1 tables. Files: input/T1/<series>.csv with the columns T_K,T1_us.
sigma(ln R)^2 = base^2 + rounding^2, rounding = 0.29*step/T1 (uniform error in one printed step), see roundstep(). Published fit errors are not used.
sdz: isotonic fit with a dead zone, for errors of up to +-d in ln R at every point."""
import csv,glob,numpy as np
from scipy.optimize import brentq
from iso import crit,stat
k=.695035
def lf(E,T,p=0,s=0.,u=3):
    q=1-s*T/300;x=E*q/(2*k*T);return -2*np.log(2*np.sinh(x))-u*np.log(q)+p*np.log(T)
def bl(y,w,d):  # block minimiser of sum w*max(|y-h|-d,0)^2 (derivative is monotone)
    lo,hi=y.min()-1e-9,y.max()+1e-9
    if hi-lo<1e-12:return lo
    for _ in range(45):
        h=(lo+hi)/2;r=h-y
        if (w*np.sign(r)*np.maximum(abs(r)-d,0)).sum()>0:hi=h
        else:lo=h
    return (lo+hi)/2
def sdz(y,sg,d):
    w=1/sg**2;B=[]
    for i in range(len(y)):
        B.append([[i],y[i]])
        while len(B)>1 and B[-2][1]<B[-1][1]:
            j=B[-2][0]+B[-1][0];B=B[:-2]+[[j,bl(y[j],w[j],d)]]
    return sum((w[j]*np.maximum(abs(y[j]-h)-d,0)**2).sum() for j,h in B)
def emin(T,R,sg,p=0,s=0.,d=0.):
    c=crit(len(T));g=lambda E:(sdz(np.log(R)-lf(E,T,p,s),sg,d) if d else stat(np.log(R)-lf(E,T,p,s),sg))-c
    if g(1.)<=0:return 0.
    if g(900)>0:return np.inf
    return brentq(g,1.,900,xtol=1)
def load(f,Tmin=40,Tmax=300):
    a=sorted((float(r['T_K']),float(r['T1_us'])) for r in csv.DictReader(open(f)) if r['T1_us'])
    a=np.array([x for x in a if Tmin<=x[0]<=Tmax and x[1]>=.3]);return a[:,0],1/a[:,1]
def roundstep(name,T1):
    """Printed step (us): Follmer 2 s.f. but never finer than 0.1 us (its tables stop at one decimal); 3 s.f. elsewhere. Same rule as share.sig."""
    fo='Follmer' in name;st=10**(np.floor(np.log10(T1))-(1 if fo else 2))
    return np.maximum(st,.1) if fo else st
