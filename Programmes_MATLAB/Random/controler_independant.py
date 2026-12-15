"""Independent validation of the MATLAB experiment. Python 3, NumPy, Numba, SciPy.
No optimization code or witness archive is imported from the timed algorithms.
"""
from pathlib import Path
import csv,hashlib,json,sys
import numpy as np
from numba import njit
from scipy.io import loadmat
base=Path(__file__).resolve().parent

@njit
def enumeration(A,b,C,d,u,N,K):
    # Iterative depth-first enumeration by nondecreasing unit indices.
    n,m=A.shape
    p=C.shape[1]
    nz=np.zeros((n,m),np.int64); sizes=np.zeros(n,np.int64)
    for j in range(n):
        for t in range(m):
            if A[j,t]:
                nz[j,sizes[j]]=t
                sizes[j]+=1
    residual=b.copy()
    state=np.zeros(n,np.int64); objective=np.zeros(p,np.int64)
    Y=np.zeros((N,p),np.int32); val=np.zeros(N,np.int32); sums=np.zeros(N,np.int32)
    stack=np.zeros(K+1,np.int64); j=0; depth=0; k=1; v=0
    while True:
        if j>=n or depth==K:
            if depth==0:break
            depth-=1; j=stack[depth]; state[j]-=1; v-=d[j]
            for h in range(sizes[j]):
                t=nz[j,h];residual[t]+=A[j,t]
            for a in range(p):objective[a]-=C[j,a]
            j+=1
            continue
        if state[j]>=u[j] or A[j,0]>residual[0]:
            j+=1;continue
        ok=True
        for h in range(sizes[j]):
            t=nz[j,h]
            if A[j,t]>residual[t]:
                ok=False;break
        if not ok:
            j+=1;continue
        assert k<N
        for h in range(sizes[j]):
            t=nz[j,h]; residual[t]-=A[j,t]
        for a in range(p):
            objective[a]+=C[j,a]; Y[k,a]=objective[a]; sums[k]+=objective[a]
        state[j]+=1; v+=d[j]; val[k]=v; stack[depth]=j; depth+=1; k+=1
    assert k==N
    return Y,val,sums

@njit
def dominates(Y,S,z):
    s=z.sum()
    for i in range(len(Y)):
        if S[i]<=s:continue
        yes=True
        for k in range(len(z)):
            if Y[i,k]<z[k]:
                yes=False;break
        if yes:return True
    return False

@njit
def optimum(Y,val,S):
    # Bucket order by integer preference. Only a strict dominator rules out
    # a candidate. No optimum, proof or bound from the timed runs is used here.
    ub=val.max()
    for target in range(ub,val.min()-1,-1):
        for i in range(len(val)):
            if val[i]==target and not dominates(Y,S,Y[i]):
                return target,ub
    raise ValueError('empty set')

def main(directory):
    fold=base/directory
    folder=base/'plan30'
    hashes=json.loads((folder/'fixe.json').read_text())
    for key,f in [('empreinte_mat','instances.mat'),('empreinte_csv','plan.csv')]:
        assert hashlib.sha256((folder/f).read_bytes()).hexdigest()==hashes[key]
    plan=list(csv.DictReader((folder/'plan.csv').open(encoding='utf-8-sig')))
    probs=loadmat(folder/'instances.mat',simplify_cells=True,variable_names=['D'])['D']['P']
    records=list(csv.DictReader((fold/'resultats.csv').open(encoding='utf-8-sig')))
    assert len(records)==5400 and len(plan)==4320 and len(probs)==1080
    old={r['sha256']:int(r['optimum']) for r in csv.DictReader((base/'pilot_360.csv').open(encoding='utf-8-sig'))}
    tested=set()
    with (fold/'audit.csv').open('w',encoding='utf-8',newline='') as out:
        w=csv.writer(out)
        w.writerow('instance sha256 n m p replication feasible optimum unconstrained efficient_decisions timely_proofs'.split())
        for i,P in enumerate(probs):
            row=plan[4*i]; sg=row['problem_sha256']; assert sg not in tested
            tested.add(sg)
            A,b,C,d,u=[np.asarray(P[k],dtype=np.int64) for k in ['A','b','C','d','u']]
            K=int(row['K']);N=int(row['cardinal'])
            assert A.min()>=0 and b.min()>=0 and not len(P['E']) and A[0].min()*(K+1)>b[0]
            assert K<=6 and max(np.max(abs(C)),np.max(abs(d)))<=10
            Y,val,S=enumeration(A.T.copy(),b,C.T.copy(),d,u,N,K)
            v,free=optimum(Y,val,S)
            if i<360:assert v==old[sg]
            group=records[5*i:5*i+5];checked={};cert=0
            assert [e['method'] for e in group if e['method']!='ablation']==[e['method'] for e in plan[4*i:4*i+4]]
            for r in group:
                assert r['sha256']==sg and r['instance']==row['id'] and r['replication']==row['replicate']
                assert (r['n'],r['m'],r['p'])==(row['n'],row['m'],row['p'])
                x=np.fromstring(r['decision'].strip('[]'),sep=' ',dtype=np.int64)
                assert x.shape==d.shape and np.all((x>=0)&(x<=u)) and np.all(A@x<=b)
                z=C@x
                if tuple(z) not in checked:checked[tuple(z)]=not dominates(Y,S,z)
                assert checked[tuple(z)] and d@x==int(r['value'])<=v<=int(r['upper_bound'])
                assert int(r['completed'])<=int(r['calls'])
                if r['proof']=='1':
                    assert r['status']=='OPTIMAL' and float(r['elapsed_s'])<=300 and r['gap']=='0'
                    assert int(r['value'])==v==int(r['upper_bound']);cert+=1
            w.writerow([row['id'],sg,*[row[k] for k in ['n','m','p','replicate']],N,v,free,len(group),cert])
            if (i+1)%36==0:out.flush();print(i+1,'/1080',flush=True)
    print('All 5400 solutions verified.')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'mesures30')
