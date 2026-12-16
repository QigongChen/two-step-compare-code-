import csv
from pathlib import Path
from win32com.client import DispatchEx
base=Path(__file__).resolve().parent
source=base.parent
rows=list(csv.DictReader((source/'cdr_percent.csv').open(encoding='utf-8-sig')))
keys=['f','twostep','twostep_no_repair','chen','zhang']
labels=['Number of faulty vertices','PMC-TSLD (with repair)','PMC-TSLD (without repair)','Chen et al.','Zhang et al.']
for r in csv.DictReader((source/'counts.csv').open(encoding='utf-8-sig')):
    assert abs(float(rows[int(r['f'])][r['algorithm']])/100-int(r['correct'])/int(r['trials']))<1e-9
a=DispatchEx('Origin.Application')
def lt(s):
    if not a.Execute(s): raise RuntimeError(s)
try:
    assert a.Load(str(source/'Experiment1.opju'))
    def check(scale):
        data=a.GetWorksheet('CDR',0,0,154,4)
        for i,r in enumerate(rows):
            for j,k in enumerate(keys):
                if r[k]: assert abs(data[i][j]-float(r[k])/(scale if j else 1))<1e-8
    check(1)
    a.NewProject()
    assert a.CreatePage(2,'CDR','Origin',2)
    lt('win -a CDR;wks.ncols=5;')
    assert a.PutWorksheet('CDR',[[i] for i in range(155)],0,0)
    for j,k in enumerate(keys):
        if j: assert a.PutWorksheet('CDR',[[round(float(r[k])/100,6)] for r in rows if r[k]],0,j)
        lt(f'wks.col{j+1}.lname$="{labels[j]}";')
    for name,end,step in [('Detail',20,2),('Overview',160,20)]:
        lt(f'win -a CDR; plotxy iy:=(1,2:5) plot:=202 ogl:=<new template:=line>;')
        lt(f'win -r %H {name};layer -gu;')
        lt(f'layer.x.from={-1 if end==20 else -5};layer.x.to={end};layer.x.inc={step};layer.y.from=0.30;layer.y.to=1.05;layer.y.inc=0.1;')
        lt('layer.x.showaxes=3;layer.y.showaxes=3;layer.x.showgrids=1;layer.y.showgrids=1;')
        for axis in ['x','y']:
            lt(f'layer.{axis}.grid=1;layer.{axis}.grid.majorColor=color(170,170,170);layer.{axis}.grid.majorType=2;')
        lt(r'xb.text$="\f:Times New Roman(The number of faulty vertices within the structure)";yl.text$="\f:Times New Roman(CDR)";xb.background=0;yl.background=0;')
        lt('xb.fsize=23;yl.fsize=24;')
        lt('layer.x.label.font=font(Times New Roman);layer.y.label.font=font(Times New Roman);layer.x.label.fsize=18;layer.y.label.fsize=18;')
        for j,(color,shape) in enumerate(zip(['122,182,255','238,118,80','163,218,76','138,99,189'],[4,1,2,3])):
            ds='CDR_'+chr(66+j)
            for opt in ['-c color('+color+')','-w 2200','-d '+str(int(j==1)),'-k '+str(shape),'-z '+str([14,9,10,8][j])]:
                lt(f'set {ds} {opt};')
            if end==160 and j<2: lt(f'set {ds} -skip 7;')
        lt('legend -r;legend.font=font(Times New Roman);legend.fsize=17;')
        lt(f'legend.x={4.4 if end==20 else 63};legend.y=0.46;')
        
        for fmt in ['eps']:
            lt(f'expGraph type:={fmt} path:="{base}" filename:="Origin{name}" overwrite:=replace;')
    out=base/'Experiment1-paper.opju'
    assert a.Save(str(out))
    a.NewProject()
    assert a.Load(str(out))
    check(100)
    print('verified')
finally:a.Exit()


import re,subprocess
for name in ['Detail','Overview']:
    stem='Origin'+name
    eps=base/(stem+'.eps')
    raw=eps.read_bytes().replace(b'\r\n',b'\n')
    pos=raw.index(b'(CDR)[')
    clean,n=re.subn(rb'( xs\n1 -1 sc\n(?:gr\n)?)\d+ \d+ m\n\d+ \d+ l\n(?:\d+ (?:sw|sj|scap)\n)*st\n',rb'\1',raw[pos:])
    assert n==10,n
    eps.write_bytes(raw[:pos]+clean)
    subprocess.run(['epstopdf',str(eps),'--outfile='+str(base/(stem+'-full.pdf'))],check=True)
    subprocess.run(['pdfcrop','--margins','4',stem+'-full.pdf',stem+'.pdf'],cwd=base,check=True)
    subprocess.run(['pdftoppm','-singlefile','-scale-to','3200','-png',stem+'.pdf',stem],cwd=base,check=True)

