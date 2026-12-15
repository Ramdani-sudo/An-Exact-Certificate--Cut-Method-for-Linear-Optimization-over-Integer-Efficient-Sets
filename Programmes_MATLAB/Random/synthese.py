"""Independent checks of paired tests. Generate a reproducible report from the measured CSVs."""
from pathlib import Path
import csv,sys
import numpy as np
from scipy.stats import rankdata
from statistics import median,mean
from collections import Counter,defaultdict
import math
root=Path(__file__).resolve().parent
base=root/(sys.argv[1] if len(sys.argv)>1 else 'mesures30')
def read(f):return list(csv.DictReader(f.open(encoding='utf-8-sig')))
def export(f,fields,rows):
    with (base/f).open('w',encoding='utf-8',newline='')as file:
        w=csv.writer(file);w.writerow(fields.split());w.writerows(rows)
def holm(v):
    x=np.array(v);o=np.argsort(x); res=np.empty_like(x,dtype=float)
    res[o]=np.minimum(1,np.maximum.accumulate(x[o]*np.arange(len(x),0,-1)))
    return res
def signed(v):
    v=v[v!=0]
    if not len(v):return 1.,0
    ranks=np.rint(2*rankdata(abs(v))).astype(int)
    shift=int(np.sum(ranks[v>0]));observed=abs(2*shift-sum(ranks))
    dp=np.ones(1,dtype=np.int64)
    for r in ranks:dp=np.pad(dp,(r,0))+np.pad(dp,(0,r))
    two=abs(2*np.arange(len(dp))-(len(dp)-1))
    return dp[two>=observed].sum()/(2**len(v)),(2*shift-sum(ranks))/sum(ranks)
names=['ECCM','Jorge','Boland','O2ES','ablation']
metrics=['temps_s','sous_problemes']
raw=read(base/'resultats.csv');audit=read(base/'audit.csv')
assert len(raw)==5400 and len(audit)==1080
ref={a['instance']:a for a in audit}
assert len(ref)==1080 and len(set(a['sha256'] for a in audit))==1080
blocks=defaultdict(dict)
for a in raw:
    chk=ref[a['instance']]
    assert chk['sha256']==a['sha256'] and chk['optimum']==a['value'] and a['proof']=='1'
    assert a['calls']==a['completed'] and a['status']=='OPTIMAL' and a['gap']=='0'
    blocks[a['instance']][a['method']]=a
keys=sorted(blocks)
assert len(keys)==1080 and all(set(v)==set(names) for v in blocks.values())
g=np.array([[int(blocks[k]['ECCM'][f])for f in ['n','m','p']]for k in keys])
configs=np.unique(g,axis=0)
Y=np.array([[[float(blocks[k][a][f])for f in ['elapsed_s','completed']]for a in names]for k in keys])
assert len(configs)==36 and all(len(set(blocks[k]['ECCM']['replication']for k,b in zip(keys,g)if all(b==cfg)))==30 for cfg in configs)
B=[read(base/f) for f in ['Wilcoxon_Holm.csv','ablation_Holm.csv','Friedman.csv']]
for j,t in enumerate(B):
    assert len(t)==[216,72,72][j]
    probs=[]
    for r in t:
        cfg=[int(r[a])for a in ['n','m','p']]
        m=metrics.index(r['indicateur'])
        X=Y[(g==cfg).all(axis=1),:,m]
        assert len(X)==30
        if not m:X=np.rint(X*1e7)
        if j<2:
            v=X[:,0]-X[:,names.index(r['comparateur'])]
            p,rb=signed(v)
            assert abs(float(r['p_exact'])-p)<1e-12 and abs(float(r['r_biserial'])-rb)<1e-12
            assert np.sum(v<0)==int(r['ECCM_mieux']) and np.sum(v==0)==int(r['egalites'])
            probs.append(p)
        else:
            rank=rankdata(X[:,:4],axis=1)
            centered=rank-2.5; den=(centered**2).sum()
            kendall=(centered.sum(0)**2).sum()/(den*30) if den else 0.
            assert abs(kendall-float(r['W_Kendall']))<1e-12 and abs(90*kendall-float(r['Q_Friedman']))<1e-10
            probs.append(float(r['p_permutation']))
    assert np.max(abs(holm(probs)-[float(r['p_Holm'])for r in t]))<1e-12
    for r,h in zip(t,holm(probs)):r['adjusted']=h
print('Exact signed rank probabilities, statistics and Holm corrections verified.')
def summary_by_test(sel,metric,a):
    r= [q for q in B[1 if a=='ablation' else 0] if q['comparateur']==a and q['indicateur']==metric and (sel==0 or int(q['p'])==sel)]
    plus=sum(x['adjusted']<=.05 and float(x['r_biserial'])<0 for x in r)
    minus=sum(x['adjusted']<=.05 and float(x['r_biserial'])>0 for x in r)
    return [plus,len(r)-plus-minus,minus]
s=[];stat=[]
for p in [0,3,5,8]:
    mv=Y if p==0 else Y[g[:,2]==p]
    for i,a in enumerate(names):
        v=mv[:,i,:]
        s.append([p if p else 'all',a,len(v),v[:,0].mean(),np.median(v[:,0]),v[:,0].sum(),v[:,1].mean(),np.median(v[:,1]),int(v[:,1].sum())])
        if not i:continue
        for b,metric in enumerate(metrics):
            delta=mv[:,0,b]-v[:,b]
            q=summary_by_test(p,metric,a)
            stat.append([p if p else 'all',a,metric,*q, np.count_nonzero(delta<0),np.count_nonzero(delta==0),np.count_nonzero(delta>0),np.median(delta)])
export('bilan.csv','p methode preuves temps_moyen temps_median temps_total nb_moyen nb_median nb_total',s)
export('bilan_tests.csv','p comparateur critere triplets_ECCM_mieux triplets_non_significatifs triplets_ECCM_moins_bien instances_mieux instances_egalites instances_moins_bien mediane_ecarts',stat)
print('Overall')
for q in s[:5]:print(q[1],round(q[3],5),round(q[6],2),q[-1])
for q in stat[:8]:print(*q[1:9])
legacy=read(root/'pilot_360.csv')
comp=[]
for m in names[:4]:
    old=[r for r in legacy if r['method']==m]
    new=[blocks[a['instance']][m]for a in old]
    assert all(u['sha256']==v['sha256']and u['optimum']==v['value'] for u,v in zip(old,new))
    comp.append([m,len(old),sum(int(a['proof_in_time'])for a in old),len(new),mean(float(a['capped_s'])for a in old),
        mean(float(a['capped_s'])for a in new),sum(int(a['completed_subproblems'])for a in old if a['all_four_proved']=='1'),
        sum(int(b['completed'])for a,b in zip(old,new) if a['all_four_proved']=='1')])
export('historique_360.csv','methode n preuves_avant preuves_apres temps_avant temps_apres appels_350_avant appels_350_apres',comp)
print('Old cases',comp[0])
print('Friedman',[(m,sum(r['adjusted']<=.05 and r['indicateur']==m for r in B[2]))for m in metrics])
print('Activation',Counter(r['p'] for r in raw if r['method']=='ECCM' and int(r['witnesses'])>0))
