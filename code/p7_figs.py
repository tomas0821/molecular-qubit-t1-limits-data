"""P7: figures 2 to 5 of the paper, from the P5 and P6 output files (figure 1: p7_field_fig.py). Writes ../figures/figN.pdf and .png"""
import csv,re,numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import frozen
import glob,os
from matplotlib import font_manager
for x in glob.glob(os.path.expanduser('~/.local/share/fonts/arial/*.ttf')):font_manager.fontManager.addfont(x)
BL,OR,AQ='#257de0','#f47230','#00b894';INK,SEC,GRID,AX='#191919','#555555','#e7e7e7','#a8a8a8'
mpl.rcParams.update({'font.family':'Arial','font.size':7.5,'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','axes.edgecolor':AX,'axes.linewidth':.6,'axes.labelcolor':INK,'xtick.color':AX,'ytick.color':AX,'xtick.labelcolor':SEC,'ytick.labelcolor':SEC,
 'xtick.major.width':.6,'ytick.major.width':.6,'xtick.minor.width':.4,'ytick.minor.width':.4,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'lines.linewidth':1.4,'legend.frameon':False,'legend.fontsize':7,'axes.titlesize':7.5,'axes.titlelocation':'left'})
mm=1/25.4;Q={q['name']:q for q in frozen.rows()};D=[r for r in csv.DictReader(open('../limits.csv'))]
N={'VOTPP_Yama2018_TiOTPP_2pct':'VO(TPP) in TiO(TPP), powder line','VOTPP_Eaton2025_TiOTPP_0p05pct_F1':'VO(TPP) in TiO(TPP), near axis','VOTPP_Eaton2025_TiOTPP_0p05pct_F2':'VO(TPP) in TiO(TPP), near plane','VOTPP_Eaton2025_ZnTPP_0p05pct_F1':'VO(TPP) in Zn(TPP), near axis','VOTPP_Eaton2025_ZnTPP_0p05pct_F2':'VO(TPP) in Zn(TPP), near plane',
'VOOEP_Eaton2025_ZnOEP_0p05pct_F1':'VO(OEP), near axis','VOOEP_Eaton2025_ZnOEP_0p05pct_F2':'VO(OEP), near plane','CrNTPP_Eaton2025_TiOTPP_0p05pct_F1':'CrN(TPP), near plane','CrNTPP_Eaton2025_TiOTPP_0p05pct_F2':'CrN(TPP), near axis','CuOEP_Kazm2024_perp':'CuOEP, second maximum','CuOEP_Kazm2024_par':'CuOEP, near axis','CuTPP_Kazm2024_perp':'CuTPP, second maximum','CuTPP_Kazm2024_par':'CuTPP, near axis',
'CuTiPP_Kazm2024_perp':'CuTiPP, second maximum','CuTiPP_Kazm2024_par':'CuTiPP, near axis','Cuacac2_Kazm2024CS_OP1':'Cu(acac)$_2$, OP1','Cuacac2_Kazm2024CS_OP3':'Cu(acac)$_2$, OP3','VOPyzPzDIPP_Lohaus2024_perp':'VOPyzPz-DIPP, near plane','VOPyzPzDIPP_Lohaus2024_par':'VOPyzPz-DIPP, 294.4 mT','VOPc_Lohaus2024_perp':'VOPc, near plane','VOPc_Lohaus2024_par':'VOPc, 313.0 mT',
'CuPc_Follmer2020_X_0p1pct_306mT':'CuPc in ZnPc, 306 mT','CuPc_Follmer2020_X_0p1pct_329mT':'CuPc in ZnPc, 329 mT','CuTTDPz_Santanni2021_stretched':'CuTTDPz (poor fit)','CuPc_Santanni2021_stretched':'CuPc in H$_2$Pc','Cudtsq2_JACS2026_IR_3490G':'[Cu(dtsq)$_2$]$^{2-}$','Cumnt2_JACS2026_SR_3468G':'[Cu(mnt)$_2$]$^{2-}$','CuMesN6_Espinosa2025':'Cu(MesN$_6$)','CuOpenMesN6_Espinosa2025':'Cu(open-MesN$_6$)','Cubdt2_Fataftah2019':'[Cu(bdt)$_2$]$^{2-}$','Cubds2_Fataftah2019':'[Cu(bds)$_2$]$^{2-}$','CuN2E2_Amdur2022_2_solid':'Cu 2$^\\prime$','CuN2E2_Amdur2022_3_solid':'Cu 3$^\\prime$'}
def save(f,n):f.savefig('../figures/%s.pdf'%n);f.savefig('../figures/%s.png'%n,dpi=300);plt.close(f)
def grid(a,ax='y'):a.grid(axis=ax,color=GRID,lw=.5);a.set_axisbelow(True)
def let(a,s,x=-.02):a.text(x,1.03,s,transform=a.transAxes,ha='right',va='bottom',fontweight='bold',fontsize=9,color=INK)
# ---------- figure 2
f,A=plt.subplots(1,2,figsize=(174*mm,72*mm),sharey=True);f.subplots_adjust(.085,.15,.985,.9,wspace=.08)
k=.695035;nn=lambda T:1/(4*np.sinh(48.4/(2*k*T))**2)
for a,L,l in((A[0],(('VOTPP_Eaton2025_TiOTPP_0p05pct_F2',BL,'o','near plane'),('VOTPP_Yama2018_TiOTPP_2pct',AQ,'s','powder line'),('VOTPP_Eaton2025_TiOTPP_0p05pct_F1',OR,'^','near axis')),'a'),(A[1],(('CuPc_Follmer2020_X_0p1pct_329mT',BL,'o','in ZnPc, 329 mT'),('CuPc_Santanni2021_stretched',OR,'^','in H$_2$Pc')),'b')):
    a.axhspan(.3,1,color='#f1f1f1',lw=0);grid(a)
    for s,c,m,lab in L:
        q=Q[s];T,y=q['T'],q['R']/nn(q['T']);y=y/y[0];a.errorbar(T,y,[y*(1-np.exp(-q['sg'])),y*(np.exp(q['sg'])-1)],color=c,marker=m,ms=4.5,mec='white',mew=.5,elinewidth=.8,capsize=0,label=lab);a.annotate(lab,(T[-1],y[-1]),(0,8) if lab=='near plane' else (6,0),textcoords='offset points',ha='center' if lab=='near plane' else 'left',va='center',fontsize=7,color=INK)
    a.axhline(1,color=SEC,lw=.8);a.set_xscale('log');a.set_yscale('log');a.set_xlim(37,520);a.set_ylim(.5,30);a.set_xticks([40,60,100,200,300],['40','60','100','200','300']);a.minorticks_off();a.set_yticks([1,2,5,10,20],['1','2','5','10','20']);a.set_xlabel('Temperature (K)');let(a,l)
A[0].set_ylabel('$R$ / $n$($n$+1), relative to 40 K');A[0].set_title('VO(TPP) in TiO(TPP)');A[1].set_title('CuPc')
A[0].text(39,.56,'Modes up to 6 meV alone can only stay flat or fall',fontsize=7,color=SEC);save(f,'fig2')
# ---------- figure 3
C={}
for p in('a','b'):
    for l in open('../results/p7_curves_%s.out'%p):w=l.split();C.setdefault(w[0],[]).append([float(x) for x in w[1:]])
O=['CrNTPP_Eaton2025_TiOTPP_0p05pct_F1','CuPc_Follmer2020_X_0p1pct_329mT','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuTPP_Kazm2024_perp','VOPc_Lohaus2024_perp','VOTPP_Eaton2025_TiOTPP_0p05pct_F1']
f,A=plt.subplots(2,3,figsize=(174*mm,104*mm),sharex=True,sharey=True);f.subplots_adjust(.075,.105,.985,.875,wspace=.09,hspace=.24)
for a,s,l in zip(A.flat,O,'abcdef'):
    d=np.array(sorted(C[s]));T=d[:,0];grid(a);a.axhline(.5,color=SEC,lw=.8,ls=(0,(4,3)))
    for j,c,z in((4,OR,'--'),(1,BL,'-')):a.fill_between(T,d[:,j],d[:,j+2],color=c,alpha=.18,lw=0);a.plot(T,d[:,j+1],color=c,ls=z)
    a.set_xscale('log');a.set_xlim(38,310);a.set_ylim(0,1.03);a.set_xticks([40,60,100,200,300],['40','60','100','200','300']);a.minorticks_off();a.set_yticks([0,.25,.5,.75,1],['0','0.25','0.5','0.75','1']);a.set_title(N[s]);let(a,l)
for a in A[1]:a.set_xlabel('Temperature (K)')
f.supylabel('Largest share of the rate from modes up to 6 meV',fontsize=7.5,x=.008,color=INK)
f.legend(handles=[Line2D([],[],color=BL,label='Harmonic theory'),Line2D([],[],color=OR,ls='--',label='Every allowance'),Patch(color='#c9c9c9',lw=0,label='Band: random error only to worst case; line: realistic errors'),Line2D([],[],color=SEC,lw=.8,ls=(0,(4,3)),label='One half')],loc='upper center',ncol=4,bbox_to_anchor=(.53,1),handlelength=2,columnspacing=1.6);save(f,'fig3')
# ---------- figure 4
M=sorted([d for d in D if d['role']=='MAIN'],key=lambda d:(float(d['cap100_syst10_harmonic']),float(d['cap100_realistic_largest'])));y=np.arange(len(M))[::-1];g=lambda k:np.array([float(d[k]) for d in M])
f,A=plt.subplots(1,2,figsize=(174*mm,152*mm),sharey=True);f.subplots_adjust(.24,.07,.985,.925,wspace=.1)
def dumb(a,x1,x2,c,dy,m):a.hlines(y+dy,x1,x2,color=c,lw=1.6,alpha=.45);a.plot(x1,y+dy,m,color=c,ms=4.2,mec='white',mew=.4,ls='');a.plot(x2,y+dy,m,color='white',mec=c,ms=3.6,mew=.9,ls='')
for a in A:
    for i in y[::2]:a.axhspan(i-.5,i+.5,color='#f8f8f8',lw=0)
    grid(a,'x');a.tick_params(axis='y',length=0)
def rng(a,lo,mid,hi,c,dy,m):a.hlines(y+dy,lo,hi,color=c,lw=3,alpha=.32);a.plot(mid,y+dy,m,color=c,ms=4.4,mec='white',mew=.4,ls='',clip_on=False)
h=lambda c,m,fl,t:Line2D([],[],color=c,marker=m,ls='',ms=4.5,mfc=c if fl else 'white',mec=c,mew=.9,label=t)
a=A[0];a.axvline(.5,color=SEC,lw=.8,ls=(0,(4,3)))
for k,c,dy,m in(('harmonic',BL,.18,'o'),('largest',OR,-.18,'D')):rng(a,g('cap100_random_'+k),g('cap100_realistic_'+k),g('cap100_syst10_'+k),c,dy,m)
a.set_xlim(0,1.02);a.set_xticks([0,.25,.5,.75,1],['0','0.25','0.5','0.75','1']);a.set_xlabel('Largest share from modes up to 6 meV, 100 K');a.set_yticks(y,[N[d['series']] for d in M],color=INK);a.set_ylim(-.6,len(M)-.4)
a=A[1];a.axvline(48.4,color=SEC,lw=.8,ls=(0,(4,3)));dumb(a,g('floor_random'),g('floor_syst10'),BL,.18,'o');dumb(a,g('floor_soft_syst'),g('floor_all'),OR,-.18,'D');a.set_xlim(-5,225);a.set_xlabel('Some modes must lie above (cm$^{-1}$)');a.text(50,len(M)-.35,'6 meV',fontsize=6.5,color=SEC,va='bottom');A[0].text(.51,len(M)-.35,'one half',fontsize=6.5,color=SEC,va='bottom')
K=dict(loc='lower left',ncol=2,columnspacing=.8,handletextpad=.2,handlelength=1.4,borderaxespad=0,fontsize=6.5)
A[0].legend(handles=[h(BL,'o',1,'Harmonic theory'),h(OR,'D',1,'Every allowance'),Patch(color='#c9c9c9',lw=0,label='Random error to worst case')],bbox_to_anchor=(0,1.03),**K)
A[1].legend(handles=[h(BL,'o',1,'Harmonic, random error'),h(BL,'o',0,'Harmonic, worst case'),h(OR,'D',1,'Softening, worst case'),h(OR,'D',0,'Every allowance, worst')],bbox_to_anchor=(-.02,1.03),**K)
for q_,l in zip(A,'ab'):q_.text(-.035,1.035,l,transform=q_.transAxes,ha='right',va='bottom',fontweight='bold',fontsize=9,color=INK)
save(f,'fig4')
# ---------- figure 5: allowed share of a window, harmonic; from the P6 outputs
R={}
for fn in('p6_garlatti.out','p6_santanni.out','p6_lohaus_a.out','p6_lohaus_b.out'):
    for l in open('../results/'+fn):
        if '| all allowances' not in l:continue
        L_,H,V=re.match(r'(.*?)harmonic ([\d. ]+)\| all allowances ([\d. ]+)$',l.strip()).groups();s_=L_.split()[0];T_=int(re.search(r'(\d+) K',L_)[1]);m=re.search(r'modes <= ([\d.]+)',L_)
        w=m[1]+' largest' if m else ' '.join(L_.split(' K ')[1].split());k_=(s_,w,T_);v=([float(x) for x in H.split()],[float(x) for x in V.split()]);assert R.get(k_,v)==v,k_;R[k_]=v
CP,YA,F1,F2,SA='CuPc_Follmer2020_X_0p1pct_329mT','VOTPP_Yama2018_TiOTPP_2pct','VOTPP_Eaton2025_TiOTPP_0p05pct_F1','VOTPP_Eaton2025_TiOTPP_0p05pct_F2','CuPc_Santanni2021_stretched'
L=[('Garlatti 2023, VO(TPP): modes of 1–2 meV are largely responsible',),('Their comparison powder data',YA,None,'16.1 largest','Contradicted from\n110 or 165 K'),('Near plane',F2,None,'16.1 largest','Contradicted'),('Near axis (direction simulated)',F1,None,'16.1 largest','Undecided'),
 ('Santanni 2021, CuPc: modes near 58 cm$^{-1}$ have the most influence',),('Their data, in H$_2$Pc',SA,None,'58.5 largest','Undecided'),('Follmer 2020, in ZnPc, 329 mT',CP,None,'58.5 largest','Contradicted'),
 ('Lohaus 2026, CuPc: windows tested on Follmer 2020, 329 mT',),('Below 50 cm$^{-1}$: minor',CP,None,'0-50 largest','Supported'),('50–185 cm$^{-1}$: weak',CP,'50-185 smallest','50-185 largest','Not shown'),('Above 185 cm$^{-1}$: dominant',CP,'>185 smallest','>185 largest','Not shown')]
f,A=plt.subplots(1,2,figsize=(174*mm,100*mm),sharey=True);f.subplots_adjust(.255,.1,.865,.885,wspace=.09);n=len(L)
for a,T,l in zip(A,(100,150),'ab'):
    a.spines['left'].set_visible(False);a.set_xlim(0,1);a.set_ylim(-.6,n-.45);a.grid(axis='x',color=GRID,lw=.5);a.set_axisbelow(True);a.axvline(.5,color=SEC,lw=.8,ls=(0,(4,3)),zorder=1);a.set_title('%d K'%T,pad=8);a.text(-.02,1.03,l,transform=a.transAxes,ha='right',va='bottom',fontweight='bold',fontsize=9,color=INK);a.tick_params(axis='y',length=0);a.set_xticks([0,.25,.5,.75,1],['0','0.25','0.5','0.75','1']);a.set_xlabel('Share of the rate that the data allow')
    for i,q_ in enumerate(L):
        if len(q_)==1:a.axhspan(n-1-i-.36,n-1-i+.36,color='white',lw=0,zorder=2);continue
        for j,c,dy in((0,BL,.14),(1,OR,-.14)):
            hi=R[(q_[1],q_[3],T)][j];lo=R[(q_[1],q_[2],T)][j] if q_[2] else (0,0,0);v=n-1-i+dy
            a.plot([0,0],[n-1-i-.42,n-1-i+.42],color=AX,lw=.8,zorder=4);a.barh(v,max(hi[1:])-min(lo[1:]),left=min(lo[1:]),height=.2,color=c,alpha=.32,lw=0,zorder=2);a.barh(v,hi[1]-lo[1],left=lo[1],height=.2,color=c,lw=0,zorder=3)
rows=[i for i in range(n) if len(L[i])>1];A[0].set_yticks([n-1-i for i in rows],[L[i][0] for i in rows],color=INK)
for i,q_ in enumerate(L):
    if len(q_)==1:A[0].text(.008,n-1-i-.05,q_[0],transform=mpl.transforms.blended_transform_factory(f.transFigure,A[0].transData),fontweight='bold',fontsize=7.2,va='center',color=INK,zorder=5)
    else:A[1].text(1.05,n-1-i,q_[4],transform=A[1].get_yaxis_transform(),va='center',fontsize=7.2,color=INK)
A[1].text(1.05,1.03,'Verdict in the\nharmonic theory',transform=A[1].transAxes,va='bottom',fontsize=7,color=SEC)
f.legend(handles=[Patch(color=BL,lw=0,label='Harmonic theory'),Patch(color=OR,lw=0,label='Every allowance'),Patch(color='#c9c9c9',lw=0,label='Pale: added by worst-case errors')],loc='upper left',ncol=3,bbox_to_anchor=(.0,1.0),columnspacing=1.6);save(f,'fig5')
assert sum(float(d['cap100_syst10_harmonic'])<.5 for d in M)==12 and sum(float(d['cap100_realistic_largest'])<.5 for d in M)==3
print('rows in fig 4:',len(M),'claims read:',len(R))
