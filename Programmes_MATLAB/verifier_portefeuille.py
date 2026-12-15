"""Verify the 32 timed observations after the experiment and rebuild S2."""
import csv,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
def load(f):return json.loads((root/f).read_text(encoding='utf-8'))
def read(f):return list(csv.DictReader((root/f).read_text(encoding='utf-8-sig').splitlines()))
def export(name,columns,rows):
    with (root/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(columns.split());w.writerows(rows)
def check():
    a=load('mesures.json')['resultats']
    orig=read('mesures.csv')
    m=load('MATLAB/alger_modele.json')
    ref=load('reference_alger.json')
    assert m['sha256']==ref['model_sha256']
    u={k:np.array(v,dtype=np.int64) for k,v in m['problem'].items()}
    pts={(j['wealth'],j['liquidity']):j['preference'] for j in ref['points']}
    best=max(pts.values())
    assert len(pts)==87 and len(orig)==len(a)==32
    names=['ECCM','Jorge','Boland','O2ES']
    rows=[]
    for r,q in zip(a,orig):
        assert r['method']==q['methode'] and r['status']==q['statut'] and r['budget']==int(q['limite_s'])
        assert abs(r['seconds']-float(q['temps_s']))<1e-6
        assert r['audit']==q['audit']=='EFFICACE' and r['solved']==int(q['resolus'])<=int(q['appels'])==r['calls']
        x=np.asarray(r['x']);assert len(x)==38 and all(x==np.round(x)) and all((0<=x)&(x<=u['u']))
        x=x.astype(np.int64)
        assert np.all(u['A']@x<=u['b'])
        if len(u['E']):assert np.all(u['E']@x==u['h'])
        w,z=u['C']@x;d=u['d']@x
        assert d==r['value']<=pts[w,-z]<=best<=r['ub']
        if r['status']=='OPTIMAL':assert r['ub']==best==d and r['seconds']<=r['budget']
        else:assert r['status']=='TIME_LIMIT'
        if r['method']=='ECCM':
            assert r['status']=='OPTIMAL' and d==best
            assert q['charge']=='581' and (w,-z)==(1014814,581)
            e=r['renfort']; assert e['rounded']==5472 and e['feasible']==1048 and e['images']==87
            assert e['w']==[43,1789] and e['rhs']==-404293
            # Consistency check on every independently established efficient image.
            assert min(43*(W-1000000)-1789*L for W,L in pts)>=e['rhs']
        rows.append([r['method'],r['status'],r['budget'],r['seconds'],r['calls'],r['solved'],d/100,r['ub']/100,(r['ub']-d)/100,
             (best-d)/100,w,-z,' '.join(map(str,x[:6])),' '.join(map(str,x[6:12])),x[-2],x[-1],q['serie'],q['position'],r['iterations'],r['audit']])
    for t in (15,300):
        orders=[[r['methode'] for r in orig if int(r['limite_s'])==t and int(r['serie'])==j]for j in range(1,5)]
        assert all(set(x)==set(names) for x in orders) and all(set(x)==set(names) for x in zip(*orders))
        assert len({(x[i],x[i+1])for x in orders for i in range(3)})==12
    export('S2_portfolio.csv','method status budget_s elapsed_s solver_calls completed_subproblems dividend_DA upper_bound_DA bound_gap_DA actual_loss_DA wealth_DA burden holding_Sep holding_Dec cash_Sep_DA cash_Dec_DA order_block position iterations audit',rows)
    print('Validated all 32 runs, including positions, decisions, bounds and certificates.')
if __name__=='__main__':check()
