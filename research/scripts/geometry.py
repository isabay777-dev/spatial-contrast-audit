"""Geometry-only sampling. Array row-col steps are (0,2), (1,+/-1) and their negatives."""
import csv,hashlib,sys,os
from pathlib import Path
import numpy as np
from collections import Counter
from itertools import product
NBR=[(0,2),(1,1),(1,-1),(0,-2),(-1,-1),(-1,1)]
def hd(rc):
 r,c=abs(rc).T
 return np.maximum(r,(r+c)//2)
def xy(rc):
 return np.column_stack([rc[:,1]/2,rc[:,0]*(3**.5/2)])
def seed(*keys):
 return int(hashlib.sha256('|'.join(map(str,keys)).encode()).hexdigest()[:8],16)
def filetable(p):
 with open(p) as f: return list(csv.DictReader(f,delimiter='\t'))
def save(p,rows):
 rows=list(rows)
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,delimiter='\t',fieldnames=rows[0].keys(),lineterminator='\n')
  w.writeheader()
  w.writerows(rows)
def components(rc):
 rest=set(map(tuple,rc))
 sizes=[]
 while rest:
  todo=[rest.pop()]
  n=0
  while todo:
   r,c=todo.pop()
   n+=1
   for i,j in NBR:
    if (r+i,c+j) in rest:
     rest.remove((r+i,c+j));todo.append((r+i,c+j))
  sizes.append(n)
 return sorted(sizes,reverse=True)
def read(p,geometry=False):
 blocks={}
 with open(p) as f:
  reader=csv.reader(f,delimiter='\t')
  names=next(reader)
  assert names[:6]==['section','donor','barcode','row','col','total'],names
  assert names[6:]==[g[k] for g in filetable('design/panel.tsv') for k in ('gene1','gene2','gene3')],names
  for row in reader:
   blocks.setdefault(row[0],[]).append(row[:5] if geometry else row)
 for name,rows in sorted(blocks.items()):
  rows.sort(key=lambda x:(int(x[3]),int(x[4])))
  assert len(set(r[1] for r in rows))==1
  assert len(set(r[2] for r in rows))==len(rows)
  rc=np.array([r[3:5] for r in rows],int)
  assert len(set(map(tuple,rc)))==len(rows)
  assert len(set(rc.sum(1)%2))==1
  yield name,rows[0][1],rc,None if geometry else np.array([r[5:] for r in rows],int)
def indices(rc,c,mode,radius,seednum):
 delta=rc-rc[c]
 dist=hd(delta)
 if mode=='random':
  # Equal number of scattered targets within a radius-seven disk. No guard for this comparator.
  eligible=np.flatnonzero(dist<=7)
  rng=np.random.default_rng(seednum)
  target=np.sort(rng.choice(eligible,size=61,replace=False))
  visible=np.setdiff1d(np.flatnonzero(dist<=9),target)
 else:
  target=np.flatnonzero(dist<=radius)
  visible=np.flatnonzero((dist>radius+1)&(dist<=radius+4))
 return target,visible
def build(s,donor,rc):
 rng=np.random.default_rng(seed(327010,s))
 records=[]; wide=[]
 for mode,limit in [('interior',18),('edge',6)]:
  count=0; centers=[]; available=np.ones(len(rc),bool)
  for c in rng.permutation(len(rc)):
   if not available[c]: continue
   dist=hd(rc-rc[c])
   if mode=='interior':
    if (dist<=5).sum()!=91 or (dist<=8).sum()<184: continue
   else:
    if not (36<=(dist<=4).sum()<=53 and (dist<=8).sum()<179): continue
   if len(components(rc[dist<=4]))>1: continue
   if min((rc[dist<=4,1]<rc[c,1]).sum(),(rc[dist<=4,1]>rc[c,1]).sum())<9: continue
   centers.append(c);count+=1
   available[dist<=13]=False
   far=not wide or min(hd(rc[wide]-rc[c]))>17
   if far:wide.append(c)
   for kind,r in ([(mode,4),('small',2),('large',6),('random',4)] if mode=='interior' else [(mode,4)]):
    if kind in ("large","random") and not far:continue
    ns=seed(327011,s,c,kind)
    u,v=indices(rc,c,kind,r,ns)
    if len(v)<30 or min((rc[u,1]<rc[c,1]).sum(),(rc[u,1]>rc[c,1]).sum())<4:continue
    records.append(dict(section=s,donor=donor,mask=kind,radius=r,center=c,row=rc[c,0],col=rc[c,1],seed=ns,hidden=len(u),visible=len(v),sha256=hashlib.sha256(np.r_[u,-1,v].astype('<i4').tobytes()).hexdigest()))
   if count==limit:break
 return records
if __name__=='__main__':
 masks=[]; stats=[]; donor_set=set()
 for label,p in [('core','derived/core.tsv'),('pilot','data/external/pilot.tsv'),('transfer','data/external/transfer.tsv')]:
  if label=='transfer':continue
  assert Path(p).exists()
  ds=set()
  for name,d,rc,_ in read(p,True):
   assert d not in donor_set
   ds.add(d)
   b=build(name,d,rc);masks.extend(b)
   comp=components(rc);areas=Counter(x['mask'] for x in b)
   hold=np.concatenate([np.empty(0,int)]+[indices(rc,int(x['center']),'interior',4,x['seed'])[0] for x in b if x['mask']=='interior'])
   assert len(set(hold))==len(hold)
   stats.append(dict(source=label,section=name,donor=d,spots=len(rc),components=len(comp),largest=max(comp),isolates=comp.count(1),primary=len(hold)//61,edge=areas['edge'],row_min=rc[:,0].min(),row_max=rc[:,0].max(),col_min=rc[:,1].min(),col_max=rc[:,1].max()))
  donor_set|=ds
  if label=='core':
   assert len(ds)==10 and len(stats)==30
   order=sorted(ds,key=lambda d:seed(327012,d))
   splits=[dict(donor=d,role=r) for d,r in zip(order,['train']*2+['tune']+['cal']*2+['test']*5)]
  else:
   assert len(ds)==(3 if label=='pilot' else 58)
   splits.extend(dict(donor=d,role=label) for d in sorted(ds))
 save('design/masks.tsv',masks)
 save('design/split.tsv',splits)
 save('audit/geometry.tsv',stats)
 print(Counter(x['mask'] for x in masks))
