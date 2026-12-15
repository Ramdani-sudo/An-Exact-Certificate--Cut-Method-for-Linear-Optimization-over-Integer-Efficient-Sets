"""Recheck each reported decision and reconstruct the portfolio comparison."""
import json,csv
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
def load(n):
    return json.loads((base/n).read_text(encoding='utf-8'))
model=load('MATLAB/alger_modele.json')
ref=load('reference_alger.json')
assert ref['model_sha256']==model['sha256']
p={name:np.array(val,dtype=np.int64) for name,val in model['problem'].items() if name in ['A','b','u','C','d','E','h']}
def check(x):
    v=np.array(x)
    assert (v==np.round(v)).all() and np.all((v>=0)&(v<=p['u'].flatten()))
    v=v.astype(np.int64)
    assert np.all(p['A']@v<=p['b'].flatten())
    if len(p['E']):assert np.all(p['E']@v==p['h'].flatten())
    w,l=p['C']@v
    return int(w),int(-l),int(p['d'].flatten()@v)
points={}
for q in ref['points']:
    w,l,d=check(q['x'])
    assert (w,l,d)==(q['wealth'],q['liquidity'],q['preference'])
    points[w,l]=d
best=max(points.values())
assert len(points)==87 and best==ref['best']==5162427
assert sorted(k for k,d in points.items() if d==best)==[(1014636,577),(1014814,581)]
assert sorted(points)==sorted(points,key=lambda t:t[1]) and len({x for x,y in points})==len({y for x,y in points})==87
rows=[]
for t in (15,300):
    obj=load('Alger_%d.json'%t)
    assert obj['metadata']['sha256']==ref['model_sha256']
    assert [q['method'] for q in obj['runs']]==['ECCM','Jorge','Boland','O2ES']
    for q in obj['runs']:
        assert q['budget']==t and q['audit']=='EFFICACE'
        x=q['x']; w,l,d=check(x)
        assert q['image']==[w,-l] and d==q['value']<=points[w,l]<=best<=q['ub']
        if q['status']=='OPTIMAL':assert q['seconds']<=t and q['ub']==d==best
        else:assert q['status'] in ['TIME_LIMIT','LATE_PROOF']
        r=[q['method'],q['status'],t,q['seconds'],q['calls'],q['solved'],d/100,q['ub']/100,(q['ub']-d)/100,
           (best-d)/100,w,l,' '.join(map(str,x[:6])),' '.join(map(str,x[6:12])),*x[-2:]]
        print(*r)
        rows.append(r)
with (base/'Alger_avant.csv').open('w',encoding='utf-8',newline='') as dest:
    writer=csv.writer(dest)
    writer.writerow('method status budget_s elapsed_s solver_calls completed_subproblems dividend_DA upper_bound_DA bound_gap_DA actual_loss_DA wealth_DA burden holding_Sep holding_Dec cash_Sep_DA cash_Dec_DA'.split())
    writer.writerows(rows)
