"""Follow-up to p5_tmax.py: the four tight rows with the hottest points removed, or (VO(TPP)) with the two points of T1 < 0.76 us corrected.
Eaton 2025 SI: such T1 come out too long, so the true rate is higher. Limits at 100 K: harmonic largest, for random / realistic / worst-case errors. Arg: row number 0-3"""
import sys,numpy as np,frozen,p5
q=[x for x in frozen.rows() if x['name']==p5.KEY[int(sys.argv[1])]][0]
def show(lab,T,R,sg):
    c=p5.caps(dict(T=T,R=R,sg=sg,base=q['base'],sig=lambda b:sg),100.)
    print(q['name'][:34],lab,'points',len(T),*['%s %.3f %.3f'%(k,*c[k]) for k in('rand','real','s10')],flush=True)
T,R,sg=q['T'],q['R'],q['sg'];show('all',T,R,sg)
for tm in(200,160.6):
    g=T<=tm
    if g.sum()<len(T):show('T<=%.0f'%tm,T[g],R[g],sg[g])
if 'VOTPP' in q['name']:
    h=1/R<.76;print('T1<0.76 us at',T[h],(1/R)[h])
    for x in(.1,.2,.3):show('hot rates +%d %%'%(100*x),T,np.where(h,R*(1+x),R),sg)
