"""Separate paired inference checks for the six binary configurations."""
from pathlib import Path
import csv,sys
import numpy as np
from scipy.stats import rankdata
from statistics import mean,median
from collections import defaultdict
from verifier_robustesse import read
root=Path(__file__).resolve().parent
folder=root/(sys.argv[1] if len(sys.argv)>1 else 'robustesse')
R=read(folder/'verified.csv')
names=['ECCM','Jorge','Boland','O2ES']
def write(f,rows):
    with (folder/f).open('w',encoding='utf8',newline='')as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def holm(x):
    x=np.array(x);o=x.argsort()
    result=np.empty(len(x))
    result[o]=np.minimum(1,np.maximum.accumulate(x[o]*np.arange(len(x),0,-1)))
    return result
def exact(v):
    v=v[v!=0]
    if not len(v):return 1.,0.
    t=np.rint(2*rankdata(abs(v))).astype(int)
    delta=2*t[v>0].sum()-t.sum()
    counts=np.ones(1,np.int64)
    for w in t:counts=np.pad(counts,(w,0))+np.pad(counts,(0,w))
    stat=abs(2*np.arange(len(counts))-t.sum())
    return counts[stat>=abs(delta)].sum()/2**len(v),delta/t.sum()
def summary(group):
    out=[]
    for m in names:
        rows=[r for r in group if r['method']==m]
        times=[float(r['capped_s']) for r in rows]; counts=[int(r['completed'])for r in rows]
        out.append(dict(methode=m,n=len(rows),proofs=sum(int(r['proof'])for r in rows),
            mean_s=mean(times),median_s=median(times),mean_count=mean(counts),count=sum(counts),
            opt_mean=mean(int(r['verified_optimum'])for r in rows)))
    return out
assert len(R)==720 and all(r['proof']=='1' for r in R),'Review incomplete observations separately.'
summ=[]
for p in (0,3,5,8):
    sample=R if not p else [a for a in R if int(a['p'])==p]
    s=summary(sample)
    for q in s:
        print(p,q['methode'],q['proofs'],round(q['mean_s'],5),round(q['median_s'],5),q['count'])
        summ.append(dict(p=p,**q))
write('summary.csv',summ)
data=defaultdict(dict)
for r in R:
    key=tuple(int(r[k]) for k in ['n','m','p','replication'])
    data[key][r['method']]=r
assert len(data)==180
for j,fname in enumerate(['Wilcoxon_Holm.csv','Friedman.csv']):
    prob=[];table=read(folder/fname);assert len(table)==[36,12][j]
    for row in table:
        cfg=tuple(int(row[k]) for k in ['n','m','p'])
        group=[data[cfg+(k,)] for k in range(1,31)]
        assert all(len({r[m]['sha256'] for m in names})==1 for r in group)
        if row['indicateur']=='temps_s':
            x=np.array([[round(1e7*float(r[m]['elapsed_s']))for m in names]for r in group])
        else:x=np.array([[int(r[m]['completed'])for m in names]for r in group])
        if j==0:
            d=x[:,0]-x[:,names.index(row['comparateur'])]
            p,rho=exact(d)
            assert abs(p-float(row['p_exact']))<1e-12 and abs(rho-float(row['r_biserial']))<1e-12
            prob.append(p)
        else:
            mid=rankdata(x,axis=1)-2.5;den=30*np.sum(mid**2)
            W=(mid.sum(0)**2).sum()/den if den else 0
            assert abs(float(row['W_Kendall'])-W)<1e-12 and abs(float(row['Q_Friedman'])-90*W)<1e-10
            prob.append(float(row['p_permutation']))
    assert np.max(abs(holm(prob)-[float(a['p_Holm'])for a in table]))<1e-12
    for m in names[1:] if not j else ['all']:
        for metric in ['temps_s','sous_problemes']:
            group=[x for x in table if x.get('comparateur','all')==m and x['indicateur']==metric]
            lo=sum(float(x['p_Holm'])<=.05 and float(x.get('r_biserial','-1'))<0 for x in group)
            hi=sum(float(x['p_Holm'])<=.05 and float(x.get('r_biserial','-1'))>0 for x in group)
            print(m,metric,lo,len(group)-lo-hi,hi)
print('Numerical checks passed.')
