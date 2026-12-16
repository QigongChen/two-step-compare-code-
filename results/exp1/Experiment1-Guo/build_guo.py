import csv
from pathlib import Path
from win32com.client import DispatchEx
base=Path(__file__).resolve().parent
source=base/'baseline'
def read(path):
    with path.open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))
rows=read(source/'cdr_percent.csv')
counts=read(source/'counts.csv')
for key in ('guo','guo_cond'):
    extra=read(base/(key+'_counts.csv'))
    assert [int(r['f']) for r in extra]==[i for i in range(227) if i!=1 or key=='guo']
    counts.extend(extra)
    for r in rows: r[key]=''
    for r in extra:
        assert int(r['trials'])==int(r['correct'])+int(r['errors'])==10000
        rows[int(r['f'])][key]=str(int(r['correct'])/100)
for name,data in [('counts',sorted(counts,key=lambda r:int(r['f']))),('cdr_percent',rows)]:
    with (base/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)
keys=['f','twostep','twostep_no_repair','chen','zhang','lin','guo','guo_cond']
labels=['Number of faulty vertices','PMC-TSLD (with repair)','PMC-TSLD (without repair)','Chen et al.','Zhang et al.','Lin (1-good-neighbor)','Guo (random)','Guo (1-extra, clustered)']
for r in csv.DictReader((base/'counts.csv').open(encoding='utf-8-sig')):
    assert abs(float(rows[int(r['f'])][r['algorithm']])/100-int(r['correct'])/int(r['trials']))<1e-9
a=DispatchEx('Origin.Application')
def lt(s):
    if not a.Execute(s): raise RuntimeError(s)
try:
    assert a.Load(str(source/'Experiment1-Lin-Conditional.opju'))
    def check(scale):
        data=a.GetWorksheet('CDR',0,0,226,7)
        for i,r in enumerate(rows):
            for j,k in enumerate(keys[:6] if scale==1 else keys):
                if r[k]: assert abs(data[i][j]-float(r[k])/(100 if j else 1))<1e-8
    check(1)
    a.NewProject()
    assert a.CreatePage(2,'CDR','Origin',2)
    lt('win -a CDR;wks.ncols=8;')
    assert a.PutWorksheet('CDR',[[i] for i in range(227)],0,0)
    for j,k in enumerate(keys):
        if k=="guo_cond":
            assert a.PutWorksheet("CDR",[[1.0]],0,j)
            assert a.PutWorksheet("CDR",[[float(r[k])/100] for r in rows[2:]],2,j)
        elif j: assert a.PutWorksheet('CDR',[[round(float(r[k])/100,6)] for r in rows if r[k]],0,j)
        lt(f'wks.col{j+1}.lname$="{labels[j]}";')
    for name,end,step in [('Detail',20,2),('Overview',160,20),('FullRange',240,20)]:
        lt(f'win -a CDR; plotxy iy:=(1,2:8) plot:=202 ogl:=<new template:=line>;')
        lt(f'win -r %H {name};layer -gu;')
        lt(f'layer.x.from={-1 if end==20 else -5};layer.x.to={end};layer.x.inc={step};layer.y.from={0.3 if end==20 else 0};layer.y.to=1.05;layer.y.inc=0.1;')
        lt('layer.x.showaxes=3;layer.y.showaxes=3;layer.x.showgrids=1;layer.y.showgrids=1;')
        for axis in ['x','y']:
            lt(f'layer.{axis}.grid=1;layer.{axis}.grid.majorColor=color(170,170,170);layer.{axis}.grid.majorType=2;')
        lt(r'xb.text$="\f:Times New Roman(The number of faulty vertices within the structure)";yl.text$="\f:Times New Roman(CDR)";xb.background=0;yl.background=0;')
        lt('xb.fsize=23;yl.fsize=24;')
        lt('layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);layer.x.label.fsize=18;layer.y.label.fsize=18;')
        for j,(color,shape) in enumerate(zip(['122,182,255','238,118,80','163,218,76','138,99,189','0,135,130','190,49,82','24,65,122'],[4,1,2,3,5,6,7])):
            ds='CDR_'+chr(66+j)
            for opt in ['-c color('+color+')','-w 2200','-d '+str(int(j==1)),'-k '+str(shape),'-z '+str([14,9,10,8,9,8,9][j])]:
                lt(f'set {ds} {opt};')
            if end!=20 and j in (0,1,4,5,6): lt(f'set {ds} -skip 7;')
        lt('legend -r;legend.font=font(Times New Roman);legend.fsize=14;')
        lt(f'legend.x={4.8 if end==20 else (94 if end==160 else 105)};legend.y={0.58 if end==20 else (0.48 if end==160 else 0.41)};')
        
        if end!=20: lt(f'legend.fsize={11 if end==160 else 9};')
        for fmt in ['eps','png','pdf']:
            lt(f'expGraph type:={fmt} path:="{base}" filename:="Origin{name}" overwrite:=replace;')
    out=base/'Experiment1-Guo.opju'
    assert a.Save(str(out))
    a.NewProject()
    assert a.Load(str(out))
    check(100)
    print('verified')
finally:a.Exit()









