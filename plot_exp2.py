"""Render experiment 2 results without re-running the timing trials."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


def render(out):
    with (out/'summary.csv').open(encoding='utf-8-sig') as stream:
        rows = {(int(r['n']), r['algorithm']):r for r in csv.DictReader(stream)}
    cfg = json.loads((out/'config.json').read_text(encoding='utf8'))
    dims = sorted(cfg['dims'])
    colors = {'TwoStep':'#12609a', 'Chen':'#008373', 'Zhang':'#8650aa',
              'Liu':'#ce571c', 'Zheng':'#93344d'}
    plt.rcParams.update({'font.family':'Microsoft YaHei', 'font.size':10,
        'text.color':'#153047','axes.spines.top':False,'axes.spines.right':False,
        'axes.edgecolor':'#bed0db','axes.labelcolor':'#476077',
        'xtick.color':'#476077','ytick.color':'#476077'})

    def values(name, key):
        return [float(rows[n,name][key]) for n in dims]

    def panel(ax, title, unit):
        ax.set_title(title,loc='left',fontsize=13,pad=12,weight='bold')
        ax.set_xticks(dims)
        ax.set_xticklabels([f'S{n}' for n in dims])
        ax.set_ylabel(unit)
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e1eaf0')
        ax.tick_params(length=0,pad=6)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))

    def bars(ax,names,key,scale=1):
        width = .72/len(names)
        for i,name in enumerate(names):
            x = [n+(i-(len(names)-1)/2)*width for n in dims]
            y = [v/scale for v in values(name,key)]
            ax.bar(x,y,width*.89,color=colors[name],label=name)
        ax.set_ylim(0,ax.get_ylim()[1]*1.18)
        ax.legend(frameon=False,ncol=len(names),loc='upper left',fontsize=9)

    fig,axes=plt.subplots(2,2,figsize=(12,8.2))
    fig.subplots_adjust(left=.09,right=.97,top=.80,bottom=.115,hspace=.45,wspace=.28)
    fig.text(.055,.93,'实验二    星图网络中的诊断开销',fontsize=20,weight='bold')
    fig.text(.055,.885,f"每个维度 {cfg['repeats']} 次配对试验    /    局部诊断针对单个目标，全局诊断覆盖全网    /    横轴为网络维度",color='#476077')
    for ax,key,title,unit in zip(axes[0],['NT','cost'],['平均测试次数','平均总成本'],['次数（对数轴）','成本单位（对数轴）']):
        ax.set_yscale('log')
        panel(ax,title,unit)
        ax.set_xlim(min(dims)-.25,max(dims)+.98)
        ax.set_ylim(5,600000)
        for name,label in [('TwoStep','TwoStep'),('Chen','Chen / Zhang'),('Liu','Liu / Zheng')]:
            y=values(name,key)
            ax.plot(dims,y,'o-',lw=2,color=colors[name])
            ax.text(max(dims)+.08,y[-1],label,color=colors[name],va='center',fontsize=9)
    panel(axes[1,0],'平均总延迟  ·  局部诊断','毫秒')
    bars(axes[1,0],['TwoStep','Chen','Zhang'],'total_ms')
    panel(axes[1,1],'平均总延迟  ·  全局诊断','秒')
    bars(axes[1,1],['Liu','Zheng'],'total_ms',1000)
    fig.text(.055,.036,'同值曲线合并标注。总延迟按测试与修复次数逐次累加，再加实测计算时间。单次测试 1 ms，单次修复 10 ms。',color='#476077')
    for ext in ('svg','png'):
        fig.savefig(out/('overview.'+ext),dpi=180)
    fig.savefig(out/'preview.png',dpi=85)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4.5))
    fig.subplots_adjust(left=.11,right=.97,top=.82,bottom=.14)
    panel(ax,'实测诊断计算时间（均值）','毫秒（对数轴）')
    for i,name in enumerate(colors):
        ax.bar([n+(i-2)*.15 for n in dims],values(name,'DA_ms'),.135,
               label=name,color=colors[name])
    ax.set_yscale('log')
    ax.set_ylim(.001,10000)
    ax.legend(frameon=False,ncol=5,loc='upper right',bbox_to_anchor=(1,1.19))
    fig.savefig(out/'runtime.png',dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    render(Path(sys.argv[1] if len(sys.argv)>1 else 'output/exp2'))
