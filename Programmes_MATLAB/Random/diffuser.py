"""Séparer l'expérience principale et le contrôle, après l'audit."""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
base=Path(__file__).resolve().parent / (sys.argv[1] if len(sys.argv)>1 else 'mesures30')
def lire(nom):
    with (base/nom).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
A=lire('audit.csv')
ref={r['sha256']:r for r in A}
R=lire('resultats.csv')
assert len(A)==len(ref)==1080 and len(R)==5400
methods=['ECCM','Jorge','Boland','O2ES','ablation']
groups=defaultdict(list)
order=['p','n','m','replication']
for r in R:
    a=ref[r['sha256']]
    assert all(r[k]==a[k] for k in order+['instance'])
    assert r['value']==r['upper_bound']==a['optimum'] and r['proof']=='1'
    assert r['status']=='OPTIMAL' and float(r['elapsed_s'])<=300 and r['calls']==r['completed']
    assert a['efficient_decisions']==a['timely_proofs']=='5'
    r.update(verified_feasible=1,verified_efficient=1,verified_optimum=a['optimum'],
             feasible_count=a['feasible'],preference_loss=int(a['unconstrained'])-int(a['optimum']))
    assert r['preference_loss']>=0
    groups[r['sha256']].append(r['method'])
assert len(groups)==1080 and all(sorted(l)==sorted(methods) for l in groups.values())
R.sort(key=lambda r: [int(r[k]) for k in order]+[methods.index(r['method'])])
for filename,control in [('mesures_principales.csv',False),('mesures_controle.csv',True)]:
    data=[r for r in R if (r['method']=='ablation')==control]
    counts=Counter((r['p'],r['n'],r['m'],r['method']) for r in data)
    assert len(counts)==(36 if control else 144) and set(counts.values())=={30}
    front='n m p replication instance method status elapsed_s completed value verified_optimum verified_efficient verified_feasible feasible_count preference_loss'.split()
    fields=front+[k for k in data[0] if k not in front]
    with (base/filename).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(data)
    assert len(lire(filename))==len(data)
    print(filename,len(data))
