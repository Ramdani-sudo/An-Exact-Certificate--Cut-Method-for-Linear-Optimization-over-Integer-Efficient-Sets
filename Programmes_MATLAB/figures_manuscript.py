"""Run with Python 3, NumPy and Matplotlib. All inputs are local to this folder."""
from pathlib import Path
import json, csv
from statistics import mean
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator, FormatStrFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
base=Path(__file__).resolve().parent
out=base.parent / 'manuscript_figures'
out.mkdir(exist_ok=True)
def data(name):
    with (base/name).open(encoding='utf-8-sig',newline='') as src:
        return list(csv.DictReader(src))
runs=data('S1_runs.csv')
methods=['ECCM','Jorge','Boland','O2ES']
light=['#75C6F5','#FFB562','#BFA9F5','#77D8B1']
ink=['#006AA7','#BB5300','#7452B3','#008262']
marks=['o','s','^','D']
lines=['-','--','-.',':']
color='#192C40'
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','text.color':color,'axes.labelcolor':color,
 'axes.edgecolor':'#96A5B3','xtick.color':color,'ytick.color':color,'axes.spines.top':False,
 'axes.spines.right':False,'axes.linewidth':.6,'pdf.fonttype':42,'xtick.major.size':2,
 'ytick.major.size':2,'axes.axisbelow':True,'legend.frameon':False,'axes.labelsize':10})
def save(fig,name):
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def grid(ax):
    ax.grid(axis='y',color='#DAE3EA',lw=.65)
def legend(fig,bars=False):
    handles=[Patch(facecolor=light[i],edgecolor=ink[i]) if bars else Line2D([0],[0],color=ink[i],ls=lines[i],
             lw=1.5,marker=marks[i],ms=5,mfc=light[i]) for i in range(4)]
    fig.legend(handles,methods,loc='upper center',ncol=4,handlelength=1.75,columnspacing=1.45,handletextpad=.42,borderaxespad=.15)
assert len(runs)==4320 and all(r['proof']=='1' for r in runs)
ns=sorted({int(r['n']) for r in runs})
ps=[3,5,8]
def avg(m,c,k,f):
    x=[float(r[f]) for r in runs if r['method']==m and int(r[c])==k]
    assert len(x)==(90 if c=='n' else 360)
    return mean(x)*(1000 if f=='elapsed_s' else 1)
mpl.rcParams.update({'font.size':8.6,'axes.labelsize':8.8,'xtick.labelsize':8,'ytick.labelsize':8})
for i,f in enumerate(['elapsed_s','completed']):
    fig,(ax,ay)=plt.subplots(1,2,figsize=(5.3,2.32),gridspec_kw={'width_ratios':[1.50,1]})
    fig.subplots_adjust(left=.112,right=.985,bottom=.29,top=.824,wspace=.31)
    for a in [ax,ay]:grid(a)
    if not i:
        ax.set_yscale('log')
        ax.set_ylim(9,1300)
        ax.set_yticks([10,30,100,300,1000],['10','30','100','300','1000'])
        ax.yaxis.set_minor_locator(NullLocator())
        ay.set_ylim(0,235)
    else:
        ax.set_ylim(0,90)
        ay.set_ylim(0,90)
        for a in [ax,ay]:a.set_yticks([0,20,40,60,80])
    ax.set_xlim(-.35,11.35)
    ax.set_ylabel(['Mean time (ms)','Mean subproblems'][i],labelpad=2)
    for k,m in enumerate(methods):
        y=[avg(m,'n',n,f) for n in ns]
        ax.plot(range(12),y,lines[k],c=ink[k],lw=1.22,marker=marks[k],mfc=light[k],ms=4,mec=ink[k],zorder=7-k)
        x=np.arange(3)+(k-1.5)*.21
        ay.bar(x,[avg(m,'p',p,f) for p in ps],facecolor=light[k],edgecolor=ink[k],width=.189,linewidth=.65)
    ax.set_xticks(range(12),ns,rotation=48,ha='right',rotation_mode='anchor')
    ay.set_xticks(range(3),ps)
    ax.set_xlabel('(a)  Variables, $n$',labelpad=1.4)
    ay.set_xlabel('(b)  Objectives, $p$',labelpad=9.6)
    legend(fig)
    save(fig,'fig'+str(i+1))
fig,axes=plt.subplots(1,2,figsize=(5.30,2.26))
fig.subplots_adjust(left=.12,right=.976,top=.93,bottom=.26,wspace=.395)
xdata=sorted({r['sha256']for r in runs})
assert len(xdata)==1080
for ax,k,ticks,lim,lab in zip(axes,['elapsed_s','completed'],[[5,20,100,500],[2,5,10,20,50]],[(3,1510),(1.65,90)],['time (ms)','subproblems']):
    h={(r['sha256'],r['method']):float(r[k])*(1000 if k=='elapsed_s' else 1)for r in runs}
    x=np.array([[h[t,m] for m in ('ECCM','Jorge')]for t in xdata])
    assert x.min()>lim[0] and x.max()<lim[1]
    spots,num=np.unique(x,axis=0,return_counts=True)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xticks(ticks,[str(i)for i in ticks])
    ax.set_yticks(ticks,[str(i)for i in ticks])
    for u in [ax.xaxis,ax.yaxis]:u.set_minor_locator(NullLocator())
    grid(ax)
    ax.scatter(*spots.T,s=5+np.log(num)*6,c=ink[0],lw=0,alpha=.46 if k=='elapsed_s' else .64)
    ax.plot(lim,lim,'--',lw=1.05,c='#9A322F')
    ax.set_xlabel('ECCM '+lab,labelpad=2)
    ax.set_ylabel('Jorge '+lab,labelpad=2)
save(fig,'fig3')
s=data('S14_paired.csv')
fig,axes=plt.subplots(1,2,figsize=(5.30,1.83),sharey=True)
fig.subplots_adjust(left=.135,right=.98,top=.815,bottom=.30,wspace=.14)
for j,ax in enumerate(axes):
    ax.axvline(1,ls='--',lw=.9,c='#9A322F')
    ax.set_xlim(.13,1.22)
    ax.set_xticks([.25,.5,.75,1],['0.25','0.50','0.75','1.00'])
    ax.set_ylim(-.52,2.52)
    ax.set_yticks([2,1,0],methods[1:])
    ax.grid(axis='x',color='#D8E0E7',lw=.6)
    ax.set_title(['Time ratio','Subproblem ratio'][j],fontsize=9,pad=4)
    for i,tag in enumerate(['main','binary']):
        for a,m in enumerate(methods[1:]):
            r=next(u for u in s if u['sample']==tag and u['comparator']==m and u['metric']==['time_ms','completed'][j])
            q,l,h=map(float,[r['median_ratio'],r['ratio_low'],r['ratio_high']])
            ax.errorbar(q,2-a+.123*(1-2*i),xerr=[[q-l],[h-q]],fmt=['o','s'][i],ms=4.8,lw=1.3,c=ink[[0,2][i]],mfc=light[[0,2][i]],capsize=2.4,label=(['Main (1,080)','Binary (180)'][i] if not a else None))
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,fontsize=8.4,borderaxespad=.02)
save(fig,'stat')
mpl.rcParams.update({'font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9})

alger=data('Alger_avant.csv')
ref=json.loads((base/'reference_alger.json').read_text())
q=ref['points']
assert len(q)==87
top=[z for z in q if z['preference']==ref['best']]
assert len(top)==2
a=next(r for r in alger if r['method']=='ECCM' and int(r['budget_s'])==15)
b=next(r for r in data('S2_portfolio.csv') if r['method']=='ECCM' and int(r['budget_s'])==15)
assert float(b['dividend_DA'])==ref['best']/100 and int(b['burden'])==581
# Figure 5. The archive stores wealth in DA and dividend scores in centimes.
points = sorted(q, key=lambda r: r['liquidity'])
opt = [r for r in points if r['preference'] == ref['best']]
assert len(points) == 87 and len(opt) == 2
with mpl.rc_context({'font.size':9.1, 'axes.labelsize':10.4, 'xtick.labelsize':9.1,
                     'ytick.labelsize':9.1, 'xtick.major.size':2.5, 'ytick.major.size':2.5}):
    fig, ax = plt.subplots(figsize=(5.8, 3.07))
    fig.subplots_adjust(left=.168, right=.98, bottom=.182, top=.965)
    ax.grid(axis="y", color="#DAE3EA", lw=.65)
    ax.scatter([r["liquidity"] for r in points], [r["wealth"]/1_000_000 for r in points],
               s=9.3, c="#425F78", lw=0, label="Efficient image")
    ax.scatter([r["liquidity"] for r in opt], [r["wealth"]/1_000_000 for r in opt],
               s=120, marker="*", facecolor="#FFD869", edgecolor="#974B00",
               lw=.88, zorder=5, label="Maximum dividend")
    ax.scatter(int(a["burden"]), int(a["wealth_DA"])/1_000_000,
               s=56, marker="o", facecolor="#9BE1FA", edgecolor="#006AA7",
               lw=1.25, zorder=4, label="Before strengthening")
    ax.set_ylim(1.01394, 1.01812)
    ax.set_xlim(563, 658)
    ax.set_xticks(range(570, 656, 15))
    ax.set_yticks([1.014, 1.015, 1.016, 1.017, 1.018])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax.set_xlabel("Liquidity burden, $L$", labelpad=3.7)
    ax.set_ylabel("Terminal wealth (million DA)")
    ax.legend(loc="lower right", fontsize=8.8, handletextpad=.33, markerscale=1.02, borderaxespad=.45)
    ax.text(.036, .826, f"{ref['best']/100:,.2f} DA", transform=ax.transAxes, fontsize=11.1, weight="bold")
    first, second = (r["liquidity"] for r in opt)
    ax.text(.036, .760, f"Maximum dividend at $L={first}$ and {second}", transform=ax.transAxes, fontsize=9.1)
    save(fig,'fig4')

# Figure 6. A shared label indicates equal holdings.
    fig,axes = plt.subplots(1,2,figsize=(5.8,2.44),sharey=True)
    fig.subplots_adjust(left=.115,right=.989,bottom=.135,top=.75,wspace=.085)
    for ax,month,title in zip(axes,['Sep','Dec'],['September 2025','December 2025']):
        ax.grid(axis='y',color='#DAE3EA',lw=.65)
        ax.set_title(title,fontsize=9.7,weight='bold',pad=5)
        ax.set_ylim(0,295)
        ax.set_yticks(range(0,251,50))
        ax.set_xticks(range(4),['BIO','CPA','BDL','SAI'])
        for i,s in enumerate([a,b]):
            y=list(map(int,s['holding_'+month].split()))
            assert y[0]==y[-1]==0
            x=np.arange(4)+(.199 if i else -.199)
            ax.bar(x,y[1:5],width=.358,facecolor=['#A5D8F5','#FFDF89'][i],edgecolor=['#006AA7','#974B00'][i],
                   lw=.75,label=['Before strengthening','After strengthening'][i])
            for j,(t,v) in enumerate(zip(x,y[1:5])):
                shared=a['holding_'+month].split()[j+1]==b['holding_'+month].split()[j+1]
                if shared and i: continue
                ax.annotate(str(v),(j if shared else t,v),xytext=(0,2.7),textcoords='offset points',
                            ha='center',fontsize=8.3)
    axes[0].set_ylabel('Shares held')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,fontsize=9.2,
               handlelength=1.5,borderaxespad=.13)
    save(fig,'fig5')
