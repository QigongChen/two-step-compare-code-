import csv
from pathlib import Path
from win32com.client import DispatchEx
base=Path(__file__).resolve().parent
rows=list(csv.DictReader((base/'cdr_percent.csv').open(encoding='utf-8-sig')))
app=DispatchEx('Origin.Application')
def lt(s):
    if not app.Execute(s): print('command failed',s,flush=True)
try:
    app.NewProject()
    book=app.CreatePage(2,'CDR','Origin',2)
    print('book',book,flush=True)
    lt(f'win -a {book}; wks.ncols=5;')
    for j,(key,label) in enumerate(zip(('f','twostep','twostep_no_repair','chen','zhang'),('故障节点数','TwoStep (带修复)','TwoStep (无修复)','Chen (2025)','Zhang (p=0.5)'))):
        vals=[round(float(r[key]),2) for r in rows if r[key]]
        print(j,app.PutWorksheet(book,[[v] for v in vals],0,j),flush=True)
        lt(f'wks.col{j+1}.lname$="{label}";')
    for name,end,step in [('Detail',19,2),('Overview',160,20)]:
        lt(f'win -a {book}; plotxy iy:=(1,2:5) plot:=200 ogl:=<new template:=line>;')
        lt(f'win -r %H {name};')
        print(name,app.Execute('layer.n=;'),flush=True)
        lt(f'layer.x.from=0;layer.x.to={end};layer.x.inc={step};layer.y.from=30;layer.y.to=105;layer.y.inc=10;')
        lt('label -xb 故障节点数;label -yl CDR (%);')
        lt("layer -gu;")
        for j,color in enumerate(['28,92,165','231,98,21','0,135,108','138,60,166'],1):
            lt(f'set CDR_{chr(65+j)} -c color({color});set CDR_{chr(65+j)} -w 1500;')
        lt('set CDR_C -d 1;')
        lt('legend -r;')
        lt(f'legend.fsize=20;legend.x={end*0.38 if end==160 else 5};legend.y=60;')
        lt(f'expGraph type:=png path:="{base}" filename:="Origin{name}" overwrite:=replace;')
    path=str(base/'Experiment1.opju')
    assert app.Save(path)
    app.NewProject()
    assert app.Load(path)
    data=app.GetWorksheet('CDR',0,0,154,4)
    assert len(data)==155
    for i,r in enumerate(rows):
        for j,key in enumerate(('f','twostep','twostep_no_repair','chen','zhang')):
            if r[key]: assert abs(data[i][j]-float(r[key]))<1e-8
    print('verified',data[19],data[-1],flush=True)
finally:
    app.Exit()
