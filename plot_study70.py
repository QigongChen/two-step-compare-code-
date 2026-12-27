"""Run after main.py study. Pass the study output directory as the first argument."""
from pathlib import Path
import os,sys,csv
base=Path(sys.argv[1])
out=Path(sys.argv[2]) if len(sys.argv)>2 else base/'figures'
out.mkdir(exist_ok=True,parents=True)
os.environ.setdefault('MPLCONFIGDIR',str((out.parent/'.plot-cache').resolve()))
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
from collections import defaultdict
groups=defaultdict(list)
with (base/'summary.csv').open(encoding='utf-8-sig') as f:
 for r in csv.DictReader(f):
  groups[int(r['n']),r['mode'],r['algorithm']].append(r)
for d in groups.values():d.sort(key=lambda r:int(r['x']))
styles=[('twostep_no_repair','No repair','#d47309','s'),('twostep','Two-step','#0054a1','o'),('chen','Chen','#008469','^'),('zhang','Zhang','#8549ac','D'),('guo','Guo','#ce324e','v')]
ink='#15344b'
mpl.rcParams.update({'font.family':'Arial','font.size':11,'text.color':ink,'axes.labelcolor':ink,'ytick.color':'#34566c','xtick.color':'#34566c','pdf.fonttype':42,'axes.titleweight':'bold','axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#abc0ce'})
def head(fig,title,desc,small=False):
 fig.text(.065,.954 if small else .965,title,fontsize=18,weight='bold',va='center')
 fig.text(.065,.908 if small else .939,desc,fontsize=11,color='#43637a',va='center')
 fig.legend(handles=[Line2D([],[],lw=2,marker=m,color=c,label=l,ms=5) for _,l,c,m in styles],ncol=5,loc='upper right',bbox_to_anchor=(.988,.981),frameon=False,columnspacing=1.05,handletextpad=.45,handlelength=1.6)
def draw(ax,n,mode,metric,detail=False):
 ratio=mode=='ratio'
 pct=metric=='cdr'
 ymax=0
 xmax=70 if ratio else (2*n-1 if detail else len(groups[n,mode,'twostep'])-1)
 for i,(a,l,c,m) in enumerate(styles):
  d=[r for r in groups[n,mode,a] if int(r['x'])<=xmax]
  x=np.array([int(r['x']) for r in d])
  y,lo,hi=[np.array([float(r[metric+k]) for r in d])*(100 if pct else 1) for k in ('','_lo','_hi')]
  ymax=max(ymax,hi.max())
  ax.fill_between(x,lo,hi,color=c,lw=0,alpha=.27)
  step=1 if ratio or detail else max(1,len(x)//11)
  idx=np.arange(i%step,len(x),step)
  ax.plot(x,y,color=c,lw=1.65 if ratio or detail else 1.2,ls='--' if not i else '-',zorder=3+i*.01)
  ax.errorbar(x[idx],y[idx],yerr=[y[idx]-lo[idx],hi[idx]-y[idx]],fmt=m,ms=2.8 if not detail else 3.2,color=c,elinewidth=1.1,capsize=2.5,capthick=1.1,mfc='white' if i!=1 else c,mew=1,zorder=4)
 ax.grid(axis='y',color='#dfe7ed',lw=.7)
 ax.set_xlim(-.015*xmax,1.015*xmax)
 if pct:ax.set(ylim=(-2,105),yticks=[0,25,50,75,100])
 else:
  ax.set_ylim(0,ymax*1.07)
  ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
 if ratio:ax.set_xticks(range(0,71,10))
 else:
  step=5 if detail else (20 if xmax<=160 else 40)
  ticks=list(range(0,xmax+1,step))
  if ticks[-1]!=xmax:
   if xmax-ticks[-1]<.62*step:ticks.pop()
   ticks.append(xmax)
  ax.set_xticks(ticks)
 if detail and pct:
  ax.axvline(n-1,c=styles[2][2],ls=':',lw=1.3)
 ax.tick_params(length=3,labelsize=10)
def save(fig,name,pdf):
 pdf.savefig(fig)
 fig.savefig(out/(name+'.png'),dpi=160)
 plt.close(fig)
with PdfPages(out/'S8-S12.pdf') as pdf:
 for metric in ['cdr','mean_us']:
  pct=metric=='cdr'
  fig,axes=plt.subplots(5,2,figsize=(11.8,12.8))
  fig.subplots_adjust(left=.085,right=.974,top=.89,bottom=.058,wspace=.16,hspace=.26)
  head(fig,'CDR (%)' if pct else 'Mean runtime (μs)',('95% Wilson intervals' if pct else '95% bootstrap intervals')+'  /  Shading at every point, capped bars at selected points.   5,000 trials per point.')
  for i,n in enumerate(range(8,13)):
   for j,mode in enumerate(['count','ratio']):
    ax=axes[i,j];draw(ax,n,mode,metric)
    if not j:ax.set_ylabel(f'S{n}',rotation=0,labelpad=22,va='center',fontsize=14,fontweight='bold')
    if i==0:ax.set_title(['1.1    Number of faulty nodes','1.2    Requested fault percentage (%)'][j],pad=10)
    if i==4:ax.set_xlabel(['Faulty nodes','Fault percentage (%)'][j],labelpad=5)
  save(fig,'CDR' if pct else 'Time',pdf)
 fig,axes=plt.subplots(1,5,figsize=(12,6.3),sharey=True)
 fig.subplots_adjust(left=.077,right=.985,top=.795,bottom=.135,wspace=.14)
 head(fig,'CDR at 70% faults','Experiment 1.2    /    Each point shows 5,000 trials. Bars show the unscaled 95% Wilson interval.',True)
 for ax,(a,l,c,m) in zip(axes,styles):
  d=[groups[n,'ratio',a][-1] for n in range(8,13)]
  y,lo,hi=[np.array([float(r['cdr'+k]) for r in d])*100 for k in ('','_lo','_hi')]
  ax.errorbar(range(8,13),y,[y-lo,hi-y],fmt=m+'-',lw=1.5,capsize=4,color=c)
  ax.set_title(l,color=c,pad=10)
  ax.set_xticks(range(8,13));ax.set_xlim(7.5,12.5)
  ax.grid(axis='y',color='#dfe7ed')
  for x,v in enumerate(y,8):ax.text(x,v+(1.9 if v<97 else -3.1),f'{v:.1f}',color=c,ha='center',fontsize=9)
 axes[0].set_ylabel('CDR (%)')
 fig.text(.5,.045,'Star graph dimension',ha='center')
 axes[0].set_ylim(100*min(float(groups[n,'ratio',a][-1]['cdr_lo']) for n in range(8,13) for a,*_ in styles)-3,101)
 save(fig,'CI70',pdf)
 fig,axes=plt.subplots(1,5,figsize=(12,5.6),sharey=True)
 fig.subplots_adjust(left=.085,right=.98,top=.79,bottom=.14,wspace=.12)
 head(fig,'CDR at 5 faults','Experiment 1.1    /    Enlarged vertical scale. Capped lines show pointwise 95% Wilson intervals.',True)
 low=100
 for ax,(a,l,c,m) in zip(axes,styles):
  d=[groups[n,'count',a][5] for n in range(8,13)]
  y,lo,hi=[np.array([float(r['cdr'+k]) for r in d])*100 for k in ('','_lo','_hi')]
  low=min(low,min(lo))
  ax.errorbar(range(8,13),y,[y-lo,hi-y],fmt=m,ms=4,lw=1.6,capsize=5,color=c)
  ax.set_title(l,color=c);ax.set_xticks(range(8,13));ax.set_xlim(7.5,12.5)
  ax.grid(axis='y',color='#dfe7ed')
 axes[0].set_ylim(low-.012,100.01)
 axes[0].set_ylabel('CDR (%)')
 axes[0].ticklabel_format(useOffset=False)
 fig.text(.53,.038,'Star graph dimension',ha='center')
 save(fig,'CI5faults',pdf)
 for n in range(8,13):
  for mode in ['count','ratio']:
   count=mode=='count'
   fig=plt.figure(figsize=(11.8,7.9))
   gs=fig.add_gridspec(2,2 if count else 1,width_ratios=[2,1] if count else [1],left=.08,right=.972,top=.82,bottom=.115,wspace=.14,hspace=.34)
   head(fig,f'S{n}    /    '+('Fault count' if count else 'Fault percentage'),'5,000 trials per point. Shading and caps show 95% intervals (Wilson for CDR, bootstrap for time).',True)
   for i,metric in enumerate(['cdr','mean_us']):
    for j in range(1+count):
     ax=fig.add_subplot(gs[i,j]);draw(ax,n,mode,metric,bool(j))
     ax.set_title(('(a)   Correct diagnosis rate' if not i else '(b)   Mean diagnosis time') if not j else 'Detail: 0–'+str(2*n-1)+' faults',pad=8)
     if not j:ax.set_ylabel('Mean runtime (μs)' if i else 'CDR (%)')
     if i:ax.set_xlabel('Number of faulty nodes' if count else 'Requested fault percentage (%)')
     if count and not i and not j:ax.axvline(3*(n-1)-4,color=styles[1][2],ls=':',lw=1.25)
   fig.text(.08,.015,(f'Dotted references: Two-step {3*(n-1)-4} (left), Chen {n-1} (detail).   ' if count else '')+'Guo: h = 1, shortened paths, uniform faults.   Zhang: p = 0.5.',fontsize=10)
   save(fig,f'{mode}_S{n}',pdf)
