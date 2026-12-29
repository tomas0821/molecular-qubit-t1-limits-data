import numpy as np,glob,collections as C
D=[l.split() for g in sorted(glob.glob('p3_truth.*.tmp')) for l in open(g)]
q=np.array([float(d[5]) for d in D]);z=np.array([float(d[1]) for d in D]);hk=np.array([d[2] for d in D]);mx=np.array([d[4] for d in D]);nm=np.array([d[0] for d in D])
print('TRUTH: %d synthetic data sets on the 33 real temperature grids. Miss rate at 3.84, and the threshold that would give 95 %%'%len(q))
for m,lab in(('0','harmonic truth, harmonic cap'),('1','extra-T truth, extra-T cap')):
    print(lab,'overall %.3f'%np.mean(q[mx==m]>3.84))
    for h in('justabove','narrow','broad','ultra','backgr.'):
        print('  high: %-10s'%h,' | '.join('z=%.2f %.3f %.1f'%(s,np.mean(q[k]>3.84),np.quantile(q[k],.95)) for s in(.1,.35,.5,.8,.95) for k in[(mx==m)&(hk==h)&(z==s)]))
r=[(np.mean(q[(nm==n)&(mx==m)&(z==s)]>3.84),n,m,s,int(((nm==n)&(mx==m)&(z==s)).sum())) for n in set(nm) for m in'01' for s in(.1,.35,.5,.8,.95)]
print('worst row/share cells:',[('%.3f'%a,*b) for a,*b in sorted(r,reverse=True)[:6]])
print('\nBOOT: truth placed exactly at the quoted cap. miss rate at 3.84, 95 % threshold, for: ideal | gauss | understated 1.5x | correlated 0.7 | 10 % step at 80 K | 20 % drift')
B=[l.strip() for g in sorted(glob.glob('p3_boot.*.tmp')) for l in open(g)];V=C.defaultdict(list)
for l in sorted(B,key=lambda l:(l.split()[1],float(l.split()[2]))):
    print(l)
    if '|' in l:V[l.split()[1]].append([[float(y) for y in x.split()[-2:]] for x in l.split(' ',3)[3].split(' | ')])
for a,v in V.items():
    v=np.array(v);print(a,'rows',len(v),'mean miss',v[:,:,0].mean(0).round(3),'max miss',v[:,:,0].max(0).round(3),'max 95 % threshold',v[:,:,1].max(0).round(2))
for s,h in(('null','NULL: floor false-exclusion rate: ideal gauss under corr step drift | modes spread below Ec'),('gof','GOF'),('power','POWER')):
    print('\n'+h);L=[l.strip() for g in sorted(glob.glob('p3_%s.*.tmp'%s)) for l in open(g)];print('\n'.join(L))
    if s=='null':a=np.array([[float(x) for x in l.split()[1:]] for l in L]);print('mean',a.mean(0).round(3),'max',a.max(0).round(3))
