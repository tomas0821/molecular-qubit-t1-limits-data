"""The selected series. rows() yields one dict per MAIN/COMPARISON series: name, label, pos, role, T, R (1/us), sg (sigma of ln R at the adopted error), sig(base)."""
import csv,os,numpy as np,table as t,share as s
H=os.path.dirname(os.path.abspath(__file__))
def rows(roles=('MAIN','COMPARISON'),Tmin=40,Tmax=300):
    out=[]
    for r in csv.DictReader(open(H+'/../series.csv')):
        if r['role'] not in roles:continue
        T,R=t.load(H+'/../input/T1/'+r['series']+'.csv',Tmin,Tmax);k=~np.isin(T,[float(x) for x in r['drop_T'].split()]);T,R=T[k],R[k];b=float(r['base_error'])
        out.append(dict(name=r['series'],label=r['compound']+' / '+r['host'],pos=r['field_position'],role=r['role'],T=T,R=R,base=b,sg=s.sig(r['series'],R,b),sig=lambda x,n=r['series'],R=R:s.sig(n,R,x)))
    return out
