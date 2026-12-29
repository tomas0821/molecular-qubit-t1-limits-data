"""P4: which orientations a field position selects in a powder echo experiment. Exact diagonalisation, axial g and A, 14N of four equal donors as a 9-line pattern, both metal isotopes.
weights(sys,nu,B,fw) returns the echo weight on a grid of u = cos(theta); fw = residual linewidth (FWHM, G) including the pulse bandwidth."""
import numpy as np
muB=1.399624493 # MHz/G
# name: g_par,g_perp,A_par,A_perp (MHz),I,A_N (MHz, 0 = none),((isotope share, A scale),...)
CU=((.6915,1.),(.3085,1.0713))
S={'CuOEP':(2.195,2.047,606,79,1.5,47,CU),'CuTPP':(2.176,2.043,625,86,1.5,48.5,CU),'CuTiPP':(2.16,2.04,638,92,1.5,49,CU),
 'CuPc':(2.172,2.049,646.5,15.2,1.5,45,CU),'CuPc_1pct':(2.185,2.047,655,35.3,1.5,45,CU),
 'CrNTPP':(1.957,1.9955,0,0,0,0,((1.,1.),)),'VOPc':(1.966,1.9864,475,167.6,3.5,0,((1.,1.),)),'VOPcF':(1.968,1.988,478.6,167.6,3.5,0,((1.,1.),)),'VOPyz':(1.965,1.9869,478,170,3.5,0,((1.,1.),)),
 'VOTPP':(1.961,1.984,480,170,3.5,0,((1.,1.),))}
NP=np.array([1,4,10,16,19,16,10,4,1])/81.
def ops(I):
    n=int(2*I+1);m=I-np.arange(n);Ip=np.diag(np.sqrt(I*(I+1)-m[1:]*(m[1:]+1)),1) if n>1 else np.zeros((1,1))
    ix,iy,iz=(Ip+Ip.T)/2,(Ip-Ip.T)/2j,np.diag(m);sx,sy,sz=np.array([[0,.5],[.5,0]]),np.array([[0,-.5j],[.5j,0]]),np.diag([.5,-.5]);e=np.eye(n)
    k=np.kron;return k(sx,e),k(sy,e),k(sz,e),k(sx,ix)+k(sy,iy),k(sz,iz)
def trans(g1,g2,A1,A2,I,B,u):
    """frequencies and intensities of all transitions; arrays over u"""
    X,Y,Z,F,Zz=ops(I);s=np.sqrt(1-u**2);b=muB*B;c=lambda v:np.asarray(v)[:,None,None]
    E,V=np.linalg.eigh(c(b*g2*s)*X+c(b*g1*u)*Z+A2*F+A1*Zz);d=E.shape[1]//2;H=np.conj(np.swapaxes(V,1,2))
    m1=H@(g2*Y)@V;m2=H@(c(g2*u)*X-c(g1*s)*Z)@V;I2=abs(m1)**2+abs(m2)**2
    return E[:,d:,None]-E[:,None,:d],I2[:,d:,:d]
def weights(name,nu,B,fw,u):
    g1,g2,A1,A2,I,AN,iso=S[name];sd=fw/2.355*muB*np.sqrt(g1**2*u**2+g2**2*(1-u**2));w=0
    for sh,sc in iso:
        f,p=trans(g1,g2,A1*sc,A2*sc,I,B,u);x=f-nu
        for k,q in enumerate(NP) if AN else [(4,1.)]:
            w=w+sh*q*(p*np.exp(-.5*((x+(k-4)*AN)/sd[:,None,None])**2)).sum((1,2))/sd
    return w
def spectrum(name,nu,Bs,fw,n=200):
    u=(np.arange(n)+.5)/n;return np.array([weights(name,nu,B,fw,u).mean() for B in Bs])
def app(w,u,R):
    """1/e rate of the summed signal; R = rate at each u"""
    w=w/w.sum();a,b=np.log(R.min()),np.log(R.max())
    for _ in range(50):
        c=(a+b)/2
        if w@np.exp(-R*np.exp(-c))>np.exp(-1):b=c   # signal still above 1/e at t=1/R: true rate is lower
        else:a=c
    return np.exp((a+b)/2)
def describe(w,u):
    w=w/w.sum();th=np.degrees(np.arccos(u));c=np.cumsum(w[::-1]);q=[th[::-1][np.searchsorted(c,x)] for x in(.1,.5,.9)]
    return 'sin2 %.2f | angle from the axis 10/50/90 %%: %.0f %.0f %.0f | within 15 of plane %.2f | within 30 of axis %.2f'%(w@(1-u*u),*q,w[th>75].sum(),w[th<30].sum())
