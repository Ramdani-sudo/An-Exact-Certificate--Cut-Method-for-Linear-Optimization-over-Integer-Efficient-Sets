"""Match the archived and corrected main runs. No times are imputed."""
from pathlib import Path
import csv
from collections import Counter
from statistics import mean,median
root=Path(__file__).resolve().parent
def load(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]));out.writeheader();out.writerows(rows)
def key(r):return r['sha256'],r['method']
def compare(new,old):
    baseline={key(x):x for x in load(old)}
    fresh=load(new/'resultats.csv')
    assert len(fresh)==len(baseline)==len(set(map(key,fresh)))==5400
    rows=[]
    for x in fresh:
        y=baseline[key(x)]
        assert all(x[k]==y[k] for k in ['instance','position','n','m','p','replication','value','upper_bound','status','proof','iterations'])
        assert x['proof']=='1' and x['completed']==x['calls']
        delta=int(y['completed'])-int(x['completed'])
        if x['method']=='Jorge':
            assert delta==int(y['iterations'])-1
        elif x['method']=='Boland':
            assert 0<=delta<=int(y['iterations'])
        else: assert delta==0
        rows.append(dict(instance=x['instance'],sha256=x['sha256'],method=x['method'],p=x['p'],
                         value=x['value'],before=y['completed'],after=x['completed'],removed=delta))
    save(new/'call_check.csv',rows)
    for method in ['ECCM','Jorge','Boland','O2ES','ablation']:
        s=[r for r in rows if r['method']==method]
        print(method,'before/after/removed/affected',sum(int(r['before']) for r in s),sum(int(r['after']) for r in s),sum(r['removed'] for r in s),sum(r['removed']>0 for r in s))
if __name__=='__main__':compare(root/'mesures30',root/'before_correction.csv')
