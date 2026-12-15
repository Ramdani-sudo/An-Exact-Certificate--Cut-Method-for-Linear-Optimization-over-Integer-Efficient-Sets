"""Independent biobjective epsilon sweep using 18 integer variables.

The sweep is independent of all four timed methods. Every efficient image is
visited and dividend income is maximized over its complete efficient fiber.
Solver proofs use floating point HiGHS with integer primal verification.
"""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
import hashlib,json,time,warnings
from pathlib import Path
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
CASE=Path(__file__).resolve().parent
NAMES=["ALL","BIO","CPA","BDL","SAI","MST"]
P=[[446,2446,2226,1412,393,717],[318,2501,2300,1402,420,808]]
V=[[1907,6320,26742,357433,11974,60],[133033,1782,468335,578693,400,2700]]
U=[[19,63,267,3574,119,0],[1330,17,4683,5786,4,27]]
Q=[[5,2,1,1,1,167],[1,6,1,1,25,4]]
DIV=[3500,16000,12500,7777,2100,800]
B=1000000
SECTORS=[[2,3],[1,4]]
PUBLISHED=[0,63,179,241,19,0,0,63,173,251,19,0,0,63,179,241,19,0,
           0,0,0,10,0,0,0,0,0,0,0,0,0,0,6,0,0,0,99689,99469]

def dot(a,x):
    return sum(i*j for i,j in zip(a,x,strict=True))

def model():
    def row(d):
        return [d.get(i,0) for i in range(38)]
    A,b=[],[]
    def add(d,v,equal=False):
        A.append(row(d))
        b.append(v)
        if equal:
            A.append([-c for c in A[-1]])
            b.append(-v)
    u=[0]*38
    c=[0]*38
    for t in (0,1):
        budget={36+t:1}
        if t:
            budget[36]=-1
        for j in range(6):
            h=6*t+j
            a,l=h+12,h+24
            hold={h:1,a:-1,l:1}
            if t:
                hold[j]=-1
            add(hold,0,True)
            budget[a]=P[t][j]
            budget[l]=-P[t][j]
            add({a:1,l:1},U[t][j])
            add({h:P[t][j]},400000)
            u[a]=u[l]=U[t][j]
            u[h]=min(400000//P[t][j],sum(U[k][j] for k in range(t+1)))
            c[a]=c[l]=-Q[t][j]
        add(budget,B if not t else 0,True)
        add({36+t:1},100000)
        u[36+t]=100000
        for s in SECTORS:
            add({6*t+j:P[t][j] for j in s},750000)
    wealth=row({6+j:p for j,p in enumerate(P[1])})
    wealth[37]=1
    return dict(A=A,b=b,E=[],h=[],C=[wealth,c],d=row({6+j:d for j,d in enumerate(DIV)}),u=u)

def check(x,p):
    assert len(x)==38 and all(isinstance(v,int) and 0<=v<=u for v,u in zip(x,p["u"]))
    assert all(dot(a,x)<=b for a,b in zip(p["A"],p["b"],strict=True))
    return dict(wealth=dot(p["C"][0],x),liquidity=-dot(p["C"][1],x),preference=dot(p["d"],x))


def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False).encode("ascii")).hexdigest()

def main():
    if not __debug__:
        raise RuntimeError("Assertions needed")
    start=time.perf_counter()
    original=model()
    assert digest(original)==json.loads((CASE/"MATLAB"/"alger_modele.json").read_text())["sha256"]
    I=np.eye(18,dtype=np.int64)
    f,a,l=I[:6],I[6:12],I[12:]
    g=f+a-l
    p,q=np.asarray(P),np.asarray(Q)
    cost=p[0]@f
    paid=cost+p[1]@(a-l)
    gain=(p[1]-p[0])@f
    burden=q[0]@f+q[1]@(a+l)
    div=np.asarray(DIV)@g
    u1=np.minimum(U[0],400000//p[0])
    u2=400000//p[1]
    hi=np.r_[u1,np.minimum(u2,U[1]),np.minimum(u1,U[1])]
    rows=[(cost,B-100000,B),(paid,B-100000,B)]
    for j in range(6):
        rows.extend([(g[j],0,int(u2[j])),(a[j]+l[j],0,U[1][j])])
    for s in SECTORS:
        rows.extend([(p[0,s]@f[s],0,750000),(p[1,s]@g[s],0,750000)])
    calls=[]
    def solve(c,extra,tag,empty_ok=False):
        A,low,up=map(np.asarray,zip(*(rows+extra)))
        for presolve in (True,False):
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore",message="Unrecognized options detected.*")
                t=time.perf_counter()
                r=milp(-c,integrality=np.ones(18),bounds=Bounds(0,hi),constraints=LinearConstraint(A,low,up),
                       options=dict(presolve=presolve,mip_rel_gap=0.,mip_abs_gap=0.,
                                    mip_feasibility_tolerance=1e-8,threads=1,time_limit=30.))
            calls.append(dict(stage=tag,seconds=time.perf_counter()-t,presolve=presolve,status=int(r.status)))
            if not presolve and r.status==2 and empty_ok:
                return None
            if r.status!=0:
                continue
            x=np.rint(r.x).astype(np.int64)
            if (np.all(0<=x) and np.all(x<=hi) and np.all(A@x>=low) and np.all(A@x<=up)
                and np.max(abs(r.x-x))<1e-5 and abs(c@x+r.fun)<1e-4
                and abs(c@x+r.mip_dual_bound)<1e-4):
                calls[-1]["objective"]=int(c@x)
                return x
        raise RuntimeError((tag,r.message))
    points=[]
    limit=int(burden@hi)
    while True:
        # Maximize wealth first, then minimize burden at that wealth level.
        cut=[(burden,0,limit)]
        x=solve(gain,cut,"wealth",empty_ok=True)
        if x is None:
            break
        v=int(gain@x)
        cut.append((gain,v,v))
        x=solve(-burden,cut,"liquidity")
        b=int(burden@x)
        cut.append((burden,b,b))
        x=solve(div,cut,"dividend")
        full=np.r_[f@x,g@x,f@x,a@x,np.zeros(6,dtype=int),l@x,B-cost@x,B-paid@x].tolist()
        score=check(full,original)
        assert score==dict(wealth=B+v,liquidity=b,preference=int(div@x))
        assert b<=limit and (not points or points[-1]["wealth"]>score["wealth"])
        points.append(dict(**score,x=full))
        if len(points)%20==0:
            print("Certified fibers",len(points),flush=True)
        limit=b-1
    value=max(z["preference"] for z in points)
    best=[z for z in points if z["preference"]==value]
    report=dict(scheme="Independent epsilon sweep, 18 integer variables",seconds=time.perf_counter()-start,
                model_sha256=digest(original),code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                images=len(points),calls=len(calls),best=value,
                published_matches=any(check(PUBLISHED,original)=={k:z[k] for k in ("wealth","liquidity","preference")} for z in best),
                winning_images=len(best))
    print(json.dumps(report))
    stored=json.loads((CASE/"reference_alger.json").read_text(encoding="utf-8"))
    def values(ls):
        return [(t["wealth"],t["liquidity"],t["preference"]) for t in ls]
    assert values(stored["points"])==values(points)
    print("Independent enumeration agrees on all 87 image and preference triples.")
if __name__=="__main__":
    main()
