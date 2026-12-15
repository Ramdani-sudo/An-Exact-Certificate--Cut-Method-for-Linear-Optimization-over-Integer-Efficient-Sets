"""Independent exhaustive validation of binary instances, outside measured time."""
from pathlib import Path
import sys, csv
import numpy as np
from scipy.io import loadmat
from itertools import product
from collections import Counter
root=Path(__file__).resolve().parent
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))
def check(directory='robustesse',pilot=False):
    fold=root/directory
    plan=read(fold/'plan.csv');runs=read(fold/'resultats.csv')
    data=loadmat(fold/'instances.mat',simplify_cells=True,variable_names=['D'])['D']['P']
    assert len(data)==len(plan)==len(set(r['sha256'] for r in plan))==(6 if pilot else 180)
    assert len(runs)==4*len(plan)
    grids={n:np.array(list(product([0,1],repeat=n)),dtype=np.int32) for n in (12,16)}
    checked=[]
    for i,(q,r)in enumerate(zip(data,plan)):
        n,m,p=map(int,[r['n'],r['m'],r['p']])
        A,b,C,d,u=[np.asarray(q[f],dtype=np.int32)for f in ['A','b','C','d','u']]
        assert A.shape==(m,n) and C.shape==(p,n) and not len(q['E']) and np.all(u==1)
        assert (A>0).sum(1).min()==(A>0).sum(1).max()==4 and A.min()==0 and (A>0).any(0).all()
        assert np.all(b==np.maximum(A.max(1),(65*A.sum(1)+99)//100))
        X=grids[n]; X=X[(X@A.T<=b).all(1)]
        Y=X@C.T;v=X@d
        assert len(X)==int(r['feasible']) and X.sum(1).max()==int(r['max_units'])>=7
        assert Y.max(0).sum()>Y.sum(1).max()
        def efficient(z):
            candidates=Y[Y.sum(1)>z.sum()]
            return not (candidates>=z).all(1).any()
        best=next(int(v[j]) for j in np.argsort(-v) if efficient(Y[j]))
        G=runs[4*i:4*i+4]
        assert sorted(a['method'] for a in G)==['Boland','ECCM','Jorge','O2ES']
        for j,a in enumerate(G):
            assert all(a[k]==r[k]for k in ('instance','sha256','n','m','p','replication'))
            assert a['method']==r[['first','second','third','fourth'][j]] and int(a['position'])==j+1
            assert a['status'] in ('OPTIMAL','TIME_LIMIT','LATE_PROOF')
            assert int(a['completed'])<=int(a['calls']) and best<=float(a['upper_bound'])
            has_x=a['decision']!='[]'
            if has_x:
                x=np.fromstring(a['decision'].strip('[]'),sep=' ',dtype=np.int64)
                assert len(x)==n and np.all((x==0)|(x==1)) and np.all(A@x<=b)
                assert efficient(C@x) and d@x==float(a['value'])<=best
            if a['proof']=='1':
                assert has_x and a['status']=='OPTIMAL' and float(a['elapsed_s'])<=300
                assert best==float(a['value'])==float(a['upper_bound']) and float(a['gap'])==0
            a.update(verified_optimum=best,feasible_count=len(X),max_units=int(X.sum(1).max()),
                     unrestricted=int(v.max()),loss=best-int(d@x) if has_x else '',
                     verified_efficient=int(has_x),capped_s=float(a['elapsed_s'])if a['proof']=='1'else 300)
            checked.append(a)
    with (fold/'verified.csv').open('w',newline='',encoding='utf-8')as stream:
        out=csv.DictWriter(stream,fieldnames=checked[0].keys());out.writeheader();out.writerows(checked)
    print('Verified',len(data),'unique problems',len(runs),'runs',Counter(a['status'] for a in checked))
    print('Feasible counts, units',[(min(int(a[f])for a in checked),max(int(a[f])for a in checked))for f in ('feasible_count','max_units')])
if __name__=='__main__':check(*sys.argv[1:])
