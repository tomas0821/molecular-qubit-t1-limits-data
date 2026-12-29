"""P7, field-position figure for the paper. Needs ../results/p7_field.out (p7_field.py) and ../figures/field_molecule.png (drawn with OVITO). Writes ../figures/fig1.pdf and .png"""
exec(open('p7_figs.py').read().split('# ---------- figure 2')[0])   # fonts, colours, series names, helpers
from matplotlib.patches import Wedge
GR='#6b7785';H=(5.2*2800/1820,5.2) # half width and half height of the render, in angstrom, metal at the centre
M={'VOTPP_TiO_axis':'VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_TiO_plane':'VOTPP_Eaton2025_TiOTPP_0p05pct_F2','VOTPP_Zn_axis':'VOTPP_Eaton2025_ZnTPP_0p05pct_F1','VOTPP_Zn_plane':'VOTPP_Eaton2025_ZnTPP_0p05pct_F2','VOOEP_axis':'VOOEP_Eaton2025_ZnOEP_0p05pct_F1','VOOEP_plane':'VOOEP_Eaton2025_ZnOEP_0p05pct_F2',
 'CrN_axis':'CrNTPP_Eaton2025_TiOTPP_0p05pct_F2','CrN_plane':'CrNTPP_Eaton2025_TiOTPP_0p05pct_F1','CuPc_329':'CuPc_Follmer2020_X_0p1pct_329mT','CuPc_306':'CuPc_Follmer2020_X_0p1pct_306mT','CuTPP_axis':'CuTPP_Kazm2024_par','CuTPP_2nd':'CuTPP_Kazm2024_perp','CuTiPP_axis':'CuTiPP_Kazm2024_par','CuTiPP_2nd':'CuTiPP_Kazm2024_perp',
 'CuOEP_axis':'CuOEP_Kazm2024_par','CuOEP_2nd':'CuOEP_Kazm2024_perp','VOPc_337':'VOPc_Lohaus2024_perp','VOPc_313':'VOPc_Lohaus2024_par','VOPyz_337':'VOPyzPzDIPP_Lohaus2024_perp','VOPyz_294':'VOPyzPzDIPP_Lohaus2024_par'}
Z={}
for l in open('../results/p7_field.out'):w=l.split();Z.setdefault(w[0],{})[int(w[1])]=np.array([float(x) for x in w[2:]])
assert set(Z)==set(M) and all(v in Q for v in M.values())
W={k:v[18 if k.startswith('CrN') else 15] for k,v in Z.items()}
for k,v in Z.items():
    m=[x[2] for x in v.values()];print('%-16s median %.0f, over linewidths %.0f-%.0f'%(k,W[k][2],min(m),max(m)))
col=lambda k:OR if W[k][2]<30 else BL if W[k][2]>70 else GR
f=plt.figure(figsize=(174*mm,108*mm));a=f.add_axes([.012,.12,.42,.815]);b=f.add_axes([.655,.1,.285,.835])
# (a) molecule
w,h=.42*174,.815*108;x0=-7.2;sc=19.6/w;y0=13.9-19.6/w*h;a.set_xlim(x0,x0+19.6);a.set_ylim(y0,y0+sc*h);a.set_aspect('equal');a.axis('off')
a.plot([0,0],[-4.3,13.2],color=AX,lw=.7,ls=(0,(4,3)),zorder=1);a.plot([-7.1,12.2],[0,0],color=AX,lw=.7,ls=(0,(4,3)),zorder=1)
a.imshow(plt.imread('../figures/field_molecule.png'),extent=(-H[0],H[0],-H[1],H[1]),zorder=3,interpolation='lanczos')
for k,r,lab,dx in(('VOTPP_TiO_axis',12.2,'VO(TPP)\nnear axis',1.2),('CuTPP_2nd',8.9,'CuTPP\nsecond\nmaximum',.3),('VOTPP_TiO_plane',8.9,'VO(TPP)\nnear plane',.3)):
    q=W[k][1:4];c=col(k);a.add_patch(Wedge((0,0),r-.5,90-q[2],90-q[0],color=c,alpha=.16,lw=0,zorder=2));t=np.radians(q[1]);u=np.array([np.sin(t),np.cos(t)])
    a.annotate('',u*r,u*1.0,arrowprops=dict(arrowstyle='-|>,head_width=.22,head_length=.45',color=c,lw=1.3,shrinkA=0,shrinkB=0),zorder=4);a.text(u[0]*r+dx,u[1]*r+{'VOTPP_TiO_axis':0,'CuTPP_2nd':.6,'VOTPP_TiO_plane':.35}[k],lab+', %.0f°'%q[1],fontsize=7,color=INK,va='center' if k!='VOTPP_TiO_axis' else 'top',linespacing=1.15,zorder=5)
a.text(-.3,13.1,'Molecular axis',ha='right',va='top',fontsize=7,color=SEC);a.text(12.2,-.25,'Molecular\nplane',ha='right',va='top',fontsize=7,color=SEC,linespacing=1.15)
a.text(0,1.03,'a',transform=a.transAxes,fontweight='bold',fontsize=9,color=INK,va='bottom')
# (b) distributions
O=sorted(W,key=lambda k:W[k][2]);n=len(O);xb=np.arange(45)*2+1.;g=.82
def row(y,h,q,c,lab,ls='-'):
    h=h/h.max()*g;b.fill_between(xb,y,y+h,color=c,alpha=.28,lw=0,zorder=2);b.plot(xb,y+h,color=c,lw=.8,ls=ls,zorder=3);b.plot([q[0],q[2]],[y,y],color=c,lw=1.6,solid_capstyle='butt',zorder=4);b.plot(q[1],y,'o',color=c,ms=4.2,mec='white',mew=.5,zorder=5)
    b.text(-2.5,y+.28,lab,ha='right',va='center',fontsize=7,color=INK);b.text(92.5,y+.28,'%.0f°'%q[1],ha='left',va='center',fontsize=7,color=INK)
for i,k in enumerate(O):row(n-i,W[k][4:],W[k][1:4],col(k),N[M[k]])
r=np.sin(np.radians(xb));row(-.35,r,[np.degrees(np.arccos(x)) for x in(.9,.5,.1)],'#a8a8a8','No selection (random powder)',(0,(3,2)))
b.axhline(.72,color=GRID,lw=.6);b.set_xlim(0,90);b.set_ylim(-.75,n+1.1);b.set_xticks([0,15,30,45,60,75,90]);b.set_yticks([]);b.spines['left'].set_visible(False);b.grid(axis='x',color=GRID,lw=.5);b.set_axisbelow(True);b.set_xlabel('Angle between field and molecular axis (degrees)')
b.text(101,n+1.15,'Median',fontsize=7,color=SEC,va='bottom',ha='right');f.text(.462,.935+.03*.815,'b',fontweight='bold',fontsize=9,color=INK,va='bottom')
f.legend(handles=[Patch(color=OR,alpha=.5,lw=0,label='Median below 30°'),Patch(color=GR,alpha=.5,lw=0,label='30 to 70°'),Patch(color=BL,alpha=.5,lw=0,label='Above 70°')],loc='lower left',bbox_to_anchor=(.005,.085),ncol=3,columnspacing=1.2,handlelength=1.3,handletextpad=.5)
f.savefig('../figures/fig1.pdf',dpi=600);f.savefig('../figures/fig1.png',dpi=300)
