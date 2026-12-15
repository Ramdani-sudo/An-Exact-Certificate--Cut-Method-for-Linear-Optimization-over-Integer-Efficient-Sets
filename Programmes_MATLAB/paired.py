"""Supplementary paired analysis on verified MATLAB observations. Requires NumPy and SciPy."""
import math,csv
from pathlib import Path
import numpy as np
from scipy.stats import rankdata,wilcoxon
from scipy.special import ndtr
base=Path(__file__).resolve().parent
methods=['ECCM','Jorge','Boland','O2ES']
def import_data(name,k):
    with (base/name).open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    pairs={}
    for a in rows:
        assert a['value']==a['verified_optimum']==a['upper_bound'] and a['proof']=='1' and a['calls']==a['completed']
        g=tuple(int(a[x]) for x in ('p','n','m','replication'))
        pairs.setdefault(g,{})[a['method']]=a
    assert len(pairs)==k*30 and len(rows)==k*120
    assert len({a['sha256']for a in rows})==k*30
    for g,b in pairs.items():
        assert len(b)==4 and len({a['sha256']for a in b.values()})==1
        assert len({a['value']for a in b.values()})==1
    names=sorted(pairs)
    assert all(g[-1]==i%30+1 and names[i//30*30][:-1]==g[:-1] for i,g in enumerate(names))
    return np.array([[[float(pairs[g][m][a]) for m in methods]for g in names]for a in ['elapsed_s','completed']])
def conditional(rk,y):
    # Twice the midranks are integers. Truncate the dynamic program at the smaller rank sum.
    w=np.rint(2*rk).astype(int)
    assert np.array_equal(w,2*rk)
    w=w//np.gcd.reduce(w)
    tail=min(w[y<0].sum(),w[y>0].sum())
    dist=np.zeros(1+tail)
    dist[0]=1
    last=0
    for r in sorted(w):
        h=min(last+r,tail)
        if h>=r:
            dist[r:h+1]+=dist[:h+1-r].copy()
        dist[:h+1]*=0.5
        last=h
    return min(1.,2*math.fsum(dist))
def study(file,n,label,seed):
    z=import_data(file,n)
    assert np.all(z>0)
    # One shared sample of quadruplets in each stratum. Keep all 30 observations by resampling with replacement.
    rng=np.random.default_rng(seed)
    rows=[]
    samples=np.zeros((10000,2,3,2))
    for first in range(0,10000,200):
        idx=(rng.integers(30,size=(200,n,30))+np.arange(0,30*n,30)[None,:,None]).reshape(200,n*30)
        for im,m in enumerate(methods[1:]):
            for j,metric in enumerate(['time_ms','completed']):
                a,b=z[j,:,0],z[j,:,im+1]
                samples[first:first+200,j,im,0]=np.median((a/b)[idx],axis=1)
                samples[first:first+200,j,im,1]=np.mean((a-b)[idx],axis=1)*(1 if j else 1000)
    for im,m in enumerate(methods[1:]):
        for j,metric in enumerate(['time_ms','completed']):
            a,b=z[j,:,0],z[j,:,im+1]
            ratio=a/b
            d=a-b if j else np.log(ratio)
            y=d[d!=0]
            rk=rankdata(abs(y))
            signed=rk.dot(np.sign(y))
            # Null variance of the signed sum of the nonzero midranks under independent signs.
            zz=signed/np.linalg.norm(rk)
            p=float(2*ndtr(-abs(zz)))
            ref=wilcoxon(y,zero_method='wilcox',correction=False,alternative='two-sided',method='approx')
            assert np.isclose(ref.pvalue,p,rtol=1e-10,atol=1e-295)
            ci=np.percentile(samples[:,j,im,:],[2.5,97.5],axis=0)
            exact=conditional(rk,y)
            assert 0<exact<=1 and (exact<.001)==(p<.001)
            rows.append(dict(sample=label,comparator=m,metric=metric,pairs=len(a),nonzero=len(y),
              lower=sum(a<b),tied=sum(a==b),higher=sum(a>b),median_ratio=float(np.median(ratio)),
              ratio_low=ci[0,0],ratio_high=ci[1,0],mean_difference=np.mean(a-b)*(1 if j else 1000),
              diff_low=ci[0,1],diff_high=ci[1,1],rank_biserial=signed/rk.sum(),z=zz,p_asymptotic=p,p=exact,seed=seed))
    previous=0
    for i,r in enumerate(sorted(rows,key=lambda r:r['p'])):
        previous=min(1,max(previous,(len(rows)-i)*r['p']))
        r['p_Holm']=previous
    for r in rows:
        print(label,r['comparator'],r['metric'],*(f"{r[k]:.5g}" for k in ('median_ratio','ratio_low','ratio_high','mean_difference','diff_low','diff_high','rank_biserial','p_Holm')))
    return rows
if __name__=='__main__':
    rows=study('S1_runs.csv',36,'main',2026121601)+study('S9_binary.csv',6,'binary',2026121602)
    with (base/'S14_paired.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
