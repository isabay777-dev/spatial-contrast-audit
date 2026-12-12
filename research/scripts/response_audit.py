"""Verify finite-input LM response banks from visible input and the stored raw logits."""
from pathlib import Path
import csv,hashlib,math,itertools,sys
import numpy as np
from lockdata import filetable,save,sha,whole
def logits():
 choices={};q=[]
 weights=filetable('audit/weights_verified.tsv')
 assert len(weights)==5
 for r in weights:
  m=r['model'];p='models/'+m+'.tsv'
  assert sha(p)==r['logits_sha256']
  rows=filetable(p);assert len(rows)==125
  grid=list(itertools.product(range(-2,3),repeat=3))
  def expectation(z):
   prob=[math.exp(float(z[t])) for t in 'ABCDE']
   return sum(x*p for x,p in zip([-2,-1,0,1,2],prob))/sum(prob)
  lookup=dict(zip(grid,map(expectation,rows)))
  choices[m]={x:.375*(lookup[x]-lookup[tuple(-i for i in x)]) for x in grid}
  assert max(map(abs,choices[m].values()))<.5
  for x in grid:q.append(dict(method=m,top=x[0],middle=x[1],bottom=x[2],contrast=choices[m][x]))
 save('audit/finite_predictions.tsv',q)
 return choices
def audit(role,bank):
 cases=filetable('results/'+role+'_cases.tsv')
 with np.load('results/'+role+'.npz') as f:a=dict(f)
 index={r['section']:{} for r in cases}
 for i,r in enumerate(cases):index[r['section']][int(r['center'])]=i
 path=filetable('design/'+role+'_sections.tsv')[0]['source']
 used=set();errs=[];checked=0
 for sec,d,rc,z in whole(path):
  for center,i in index.get(sec,{}).items():
   r,c=(rc-rc[center]).T
   dist=np.maximum(abs(r),(abs(r)+abs(c))//2)
   v=(dist>=6)&(dist<=8)
   x=z[v];rr,cc=r[v],c[v]
   y=np.log2(1+10000*x[:,1:].reshape(len(x),4,3).sum(2)/x[:,0,None])
   def middle(b,t):
    x=y[(cc*t>0)&b]
    if not len(x):x=y[cc*t>0]
    if not len(x):x=y
    return x.mean(0)
   q=[]
   for b in [rr<-2,abs(rr)<=2,rr>2]:
    q.append([max(-2,min(2,round(value/.75))) for value in middle(b,1)-middle(b,-1)])
   for j,input_x in enumerate(zip(*q)):
    used.add(input_x)
    assert sum(input_x)/4==a['band_mean'][i,j]
    for name,mapping in bank.items():
     val=a['mu'][i,list(a['methods']).index(name),j]
     errs.append(abs(val-mapping[input_x]))
    checked+=1
 assert checked==len(cases)*4 and max(errs)<1e-12
 res=dict(role=role,contrasts=checked,language_model_predictions=len(errs),unique_encodings=len(used),max_abs_error=max(errs))
 print(res)
 return res
if __name__=='__main__':
 b=logits()
 save('audit/LM_visible_check.tsv',[audit(k,b) for k in sys.argv[1:]])
