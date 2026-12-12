"""Create two 174-mm vector figures from the checked aggregate tables only."""
import json
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm

root=Path(__file__).resolve().parent
data=json.loads((root/'aggregates.json').read_text())
fonts=Path(reportlab.__file__).resolve().parent/'fonts'
for label,name in [('regular','Vera.ttf'),('bold','VeraBd.ttf')]:
    pdfmetrics.registerFont(TTFont(label,str(fonts/name)))

W=174*mm
ink='#152B35'
gray='#445963'
grid='#D5DDE0'
link='#748D98'
teal='#00766B'
blue='#28486C'
rust='#B64D1C'
gold='#F0BA68'
white='#FFFFFF'
def begin(name,h):
    global c,H
    H=h
    c=Canvas(str(root/(name+'.pdf')),pagesize=(W,H),invariant=1,pageCompression=1,initialFontName='regular')
    c.setTitle(name)
    c.setAuthor('')
    c.setCreator('ReportLab')
    c.setLineCap(0)

def t(x,y,s,sz=9,weight='regular',color=ink,align='left'):
    d=pdfmetrics.stringWidth(s,weight,sz)
    start=x-({'left':0,'center':0.5,'right':1}[align]*d)
    assert start>=0 and start+d<W and y+4<=H and y>=sz,(s,start+d,y)
    c.setFillColor(HexColor(color))
    c.setFont(weight,sz)
    c.drawString(start,H-y,s)

def line(x1,y1,x2,y2,color=grid,width=.55):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x1,H-y1,x2,H-y2)

def rect(x,y,w,h,col):
    c.setFillColor(HexColor(col))
    c.rect(x,H-y-h,w,h,fill=1,stroke=0)

def mark(x,y,kind,col,size=3.4,fill=None):
    c.setStrokeColor(HexColor(col))
    c.setFillColor(HexColor(fill or col))
    c.setLineWidth(1.2)
    if kind=='circle':
        c.circle(x,H-y,size,stroke=1,fill=1)
    else:
        c.rect(x-size,H-y-size,2*size,2*size,stroke=1,fill=1)

def center(x,y,s,sz=9,weight='regular',color=ink):
    t(x,y,s,sz,weight,color,'center')

def right(x,y,s,sz=9,weight='regular',color=ink):
    t(x,y,s,sz,weight,color,'right')

def panel(x,y,s):t(x,y,s,12,'bold')

def legend(x,y,s,kind,col,fill=None):
    mark(x,y,kind,col,3,fill)
    t(x+9,y+3,s,8.8,'regular',ink)

def finish():
    c.showPage()
    c.save()

# Fig. 1. A shared cluster of calls and a separate calibration experiment.
begin('Fig1',298)
panel(3,15,'a')
for x,txt,color in [(42,'Shared, supported',blue),(193,'Patch only, supported',teal),(368,'Patch only, weak',gold)]:
    rect(x,7.5,9,9,color)
    t(x+14,15,txt,9)
for x,s in [(364,'Calls'),(411,'Weak'),(464,'Donor keys')]:
    center(x,40,s,8.6,'bold',gray)
left=50
span=282
ax=lambda a:left+span*a/100
for q in range(0,101,20):
    line(ax(q),43,ax(q),111)
    center(ax(q),124,str(q),8.8,'regular',gray)
line(left,111,ax(100),111,link,.8)
center(left+span/2,140,'Calls at nominal 95% confidence',9,'regular',ink)
for model,y in [('Patch',59),('IDW',91)]:
    t(4,y+3,model,9.6,'bold')
    row=data['threshold'][model]
    for x,val in [(364,row['calls']),(411,row['weak']),(465,row['called_donors'])]:
        center(x,y+3,str(val),9.4)
    shared=data['threshold']['IDW']['calls']
    extra=data['additional_patch_calls']
    stack=[(shared,blue,white)]
    if model=='Patch':
        stack.extend([(extra['supported'],teal,white),(extra['weak'],gold,ink)])
    a=0
    for n,col,fg in stack:
        rect(ax(a),y-9,ax(n)-left,18,col)
        center(ax(a+n/2),y+3.2,str(n),9.3,'bold',fg)
        a+=n
    assert a==row['calls']
panel(3,168,'b')
legend(141,165,'Original calibration','circle',rust,white)
legend(309,165,'Expanded calibration','square',blue)
ax=lambda a:138+289*a/320
for q in [0,50,100,150,200,250,300]:
    line(ax(q),181,ax(q),267)
    center(ax(q),279,str(q),8.8,'regular',gray)
line(ax(0),267,ax(320),267,link,.8)
center(281,294,'Calls (weak measurements in parentheses)',9)
for y,model,fit,label in [(194,'Patch','original','Patch, original fit'),(224,'Patch','expanded','Patch, expanded fit'),(254,'IDW','expanded','IDW, either fit')]:
    t(4,y+3,label,9.1)
    rows=[a for a in data['calibration'] if a['model']==model and a['parameters']==fit]
    assert [r['calibration'] for r in rows]==['original','expanded']
    x1,x2=[ax(r['calls']) for r in rows]
    line(x1,y,x2,y,link,1.4)
    mark(x1,y,'circle',rust,3.6,white)
    mark(x2,y,'square',blue,3.25)
    for r,x,leftside in zip(rows,[x1,x2],[False,True]):
        label=f"{r['calls']} ({r['weak']})"
        width=pdfmetrics.stringWidth(label,'bold',8.9)
        rect(x-8-width if leftside else x+6,y-5.5,width+2,10.75,white)
        if leftside:right(x-7,y+3,label,8.9,'bold',blue)
        else:t(x+7,y+3,label,8.9,'bold',rust)
finish()

# Fig. 2. Donor-paired forest plot and panel-specific detection.
def fmt(x):
    return ('−' if x<0 else '+' if x>0 else '')+f'{abs(x):.2f}'
begin('Fig2',357)
center(188,10,'Unsupported',8.6,'bold',gray)
line(144,14,232,14,grid,.7)
c.translate(0,-14)
panel(3,15,'a')
t(24,15,'Ranking',8.6,'bold',gray)
for x,s in [(120,'Slots'),(166,'Patch'),(211,'IDW')]:
    center(x,15,s,8.6,'bold',gray)
center(388,15,'Difference [95% interval]',8.6,'bold',gray)
ax=lambda v:243+133*(1+v)/3
for x in [-1,0,1,2]:
    line(ax(x),24,ax(x),129,gray if x==0 else grid,.9 if x==0 else .55)
    center(ax(x),142,('−1' if x<0 else str(x)),8.7,'regular',gray)
line(ax(-1),129,ax(2),129,link,.8)
center(309,158,'Patch − IDW (percentage points)',9)
for y,row in zip([37,62,87,112],data['budgets']):
    q=row['quota']
    main=row['ranking']=='confidence' and q==10
    bold='bold' if main else 'regular'
    col=teal if main else ink
    lab=f"{q}% by score" if row['ranking']=='confidence' else '10% magnitude'
    t(24,y+3,lab,8.8,bold,col)
    for x,n in [(120,row['slots']),(166,row['Patch']['unsupported']),(211,row['IDW']['unsupported'])]:
        center(x,y+3,f'{n:,}',8.9,bold,col)
    m,lo,hi=[row[k]*100 for k in ['difference','lo','hi']]
    line(ax(lo),y,ax(hi),y,col,1.35 if main else 1.15)
    for v in [lo,hi]:line(ax(v),y-3.6,ax(v),y+3.6,col,1.15)
    mark(ax(m),y,'square' if main else 'circle',col,3.1 if main else 2.8,col if main else white)
    t(386,y+3,fmt(m),8.6,bold,col)
    t(419,y+3,'['+fmt(lo)+', '+fmt(hi)+']',8.35,bold,col)
panel(3,188,'b')
legend(27,185,'Patch','square',teal)
legend(92,185,'IDW','circle',blue,white)
center(231,188,'Detected / measured signals',8.5,'bold',gray)
center(395,188,'Patch',8.7,'bold',teal)
center(460,188,'IDW',8.7,'bold',blue)
ax=lambda a:107+244*a/60
for q in range(0,61,10):
    line(ax(q),199,ax(q),310)
    center(ax(q),323,str(q),8.7,'regular',gray)
line(ax(0),310,ax(60),310,link,.8)
center(228,338,'Measured signals detected (%)',9)
for j,(label,y) in enumerate(zip(['Myelin','Synaptic','Astroglial','GABA-related'],[211,239,267,295])):
    t(4,y+3,label,9)
    for index,x,off,kind,col in [(j,395,-4,'square',teal),(j+4,460,4,'circle',blue)]:
        r=data['panels'][index]
        assert r['model']==('Patch' if off<0 else 'IDW')
        val=100*r['supported']/r['signals']
        line(ax(0),y+off,ax(val),y+off,col,1.3)
        mark(ax(val),y+off,kind,col,2.9,white if kind=='circle' else col)
        center(x,y+3,f"{r['supported']} / {r['signals']}",8.8,'regular',col)
finish()
