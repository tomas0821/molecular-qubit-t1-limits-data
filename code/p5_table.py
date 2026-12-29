"""Merge the P5 outputs into ../limits.csv and print the counts and the Markdown tables."""
import csv,numpy as np
rd=lambda f:{l.split()[0]:l.split()[1:] for l in open("../results/"+f) if l.strip()}
C,B,F,TM=rd('p5_caps.out'),rd('p5_best.out'),rd('p5_floors.out'),rd('p5_tmin.out')
info={r['series']:r for r in csv.DictReader(open('../series.csv'))};E=('harmonic','largest')
H=['series','compound','host','doi','role','n','Tmin_K','Tmax_K']+['cap100_%s_%s'%(a,b) for a in('random','random15','realistic','syst5','syst10') for b in E]+['cap%d_%s_%s'%(t,a,b) for t in(60,150) for a in('random','syst10') for b in E]+['bestpossible100_'+b for b in E]+['cap100_Tmin%d_%s'%(t,b) for t in(50,60,80) for b in E]+['floor_'+x for x in('random','random15','soft_m3','soft_m2','syst10','extraT','soft_syst','all')]+['extrapower_'+x for x in('harmonic','random15','soft','syst10','soft_syst')]
dk=[k for k in next(iter(info.values())) if 'doi' in k.lower()][0];W=[]
for s,c in C.items():
    i=info[s];W.append([s,i['compound'],i['host'],i[dk],c[0],*c[2:5],*c[5:],*B[s],*TM[s][2:],*F[s]])
assert all(len(w)==len(H) for w in W),(len(H),{len(w) for w in W})
csv.writer(open('../limits.csv','w')).writerows([H]+W);D=[dict(zip(H,w)) for w in W];m=[d for d in D if d['role']=='MAIN'];g=lambda d,k:float(d[k])
print('main rows',len(m))
for k in H[8:]:
    if k.startswith(('cap','best')):print(k,'below 0.5:',sum(g(d,k)<.5 for d in m),end='; ')
print()
for k in H:
    if k.startswith('floor'):print(k,'above 48.4:',sum(g(d,k)>48.4 for d in m),'median',np.median([g(d,k) for d in m]),end='; ')
print()
z=lambda d,k:'%.2f'%g(d,k);o=sorted(D,key=lambda d:(g(d,'cap100_syst10_harmonic'),g(d,'cap100_random_largest')))
print('largest real minus best possible, harmonic and largest:',*['%.2f'%max(abs(g(d,'cap100_random_'+b)-g(d,'bestpossible100_'+b)) for d in m) for b in E])
for d in o:print('|',' | '.join([d['series'],*[z(d,'cap100_%s_harmonic'%a) for a in('random','syst10')],*[z(d,'cap100_%s_largest'%a) for a in('random','realistic','syst10')],z(d,'bestpossible100_largest'),*[d['floor_'+x] for x in('random','soft_syst','all')],d['extrapower_harmonic'],d['extrapower_soft_syst']]),'|')
