"""Independent recomputation. This checker does not import the prediction, masking, calibration or summary code."""
from pathlib import Path
import numpy as np, math, csv, sys, itertools, gzip, hashlib, json
def read(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def assert_eq(a,b,tol=1e-11):
 assert np.allclose(a,b,atol=tol,rtol=0,equal_nan=True),(a,b)
def fresh(path):
 with open(path) as f:
  it=csv.reader(f,delimiter='\t');next(it)
  for sec,rs in itertools.groupby(it,lambda z:z[0]):
   rows=list(rs)
   arr=np.array([r[3:] for r in rows],int)
   yield sec,rows[0][1],arr
def ground_truth(role,meta,e):
 if role in ('test','pilot','transfer'):
  # Recheck raw hidden counts for each interior outcome, without using v1 results or contrast code.
  p={'test':'../derived/core.tsv','pilot':'../data/external/pilot.tsv','transfer':'../data/external/transfer.tsv'}[role]
  m=read('design/'+('transfer_' if role=='transfer' else '')+'masks.tsv')
  sq=False
 else:
  sq=role.startswith('SQ')
  m=read('design/'+role+'_masks.tsv')
  if not sq:p=read('design/'+role+'_sections.tsv')[0]['source']
 def squares():
  for sec in sorted(set(r['section'] for r in m)):
   path='data/cellx/'+sec+'_panel.tsv.gz'
   z=np.loadtxt(path,skiprows=1,usecols=range(3,18),delimiter='\t',dtype=int)
   with gzip.open(path,'rt') as f: next(f);d=next(f).split('\t')[1]
   yield sec,d,z
 by_key={(r['section'],int(r['center'])):(int(r['row']),int(r['col'])) for r in m if r['mask']=='interior'}
 ids={}
 for j,r in enumerate(meta):
  if r['mask']=='interior':ids.setdefault(r['section'],[]).append((j,r))
 count=0;maxerr=0
 for sec,d,z in (squares() if sq else fresh(p)):
  if sec not in ids:continue
  # Reconstruct only from held-out raw sites and an independently constructed hex/square disk.
  lookup={tuple(x[:2]):x[2:] for x in z}
  assert len(lookup)==len(z),sec
  for j,r in ids[sec]:
   assert r['donor']==d
   i0,j0=by_key[(sec,int(r['center']))]
   y=np.zeros((2,4));n=np.zeros(2)
   for dy in range(-4,5):
    for dx in range(-8,9):
     if not dx:continue
     if sq and dy*dy+dx*dx>16:continue
     if not sq and ((dy+dx)%2 or abs(dx)+abs(dy)>8):continue
     a=lookup[i0+dy,j0+dx];side=int(dx>0);n[side]+=1
     for k in range(4):
      y[side,k]+=math.log2(1+10000*int(sum(a[1+k*3:4+k*3]))/int(a[0]))
   val=y[1]/n[1]-y[0]/n[0]
   maxerr=max(maxerr,np.max(abs(val-e[j])));count+=1
 assert maxerr<1e-10 and count==sum(r['mask']=='interior' for r in meta),(count,maxerr)
 return count,maxerr
def check(role):
 meta=read('results/'+role+'_cases.tsv')
 with np.load('results/'+role+'.npz',allow_pickle=False) as data:a=dict(data)
 y=a['actual']
 count,err=ground_truth(role,meta,y)
 summ=read('results/'+role+'_summary.tsv');matched=read('results/'+role+'_matched.tsv')
 validated=0
 for label,types,field in [('primary',list(a['methods']),''),('scale_sensitivity',list(a['compressed']),'scaled_')]:
  for j,method in enumerate(types):
   mu=a[field+'mu'][:,j];sd=a[field+'sd'][:,j]
   for mask in set(r['mask'] for r in meta):
    I=[k for k,r in enumerate(meta) if r['mask']==mask];n=len(I)*4
    sr,=[r for r in summ if r['analysis']==label and r['method']==method and r['mask']==mask]
    calls=bad=opp=cover=0
    ranks={}
    for k in I:
     d=meta[k]['donor'];L=ranks.setdefault(d,[])
     for w in range(4):
      pred=mu[k,w];s=sd[k,w];truth=y[k,w]
      p=math.erfc((.5-abs(pred))/(s*math.sqrt(2)))/2
      ok=(pred>0 and truth>=.5) or (pred<0 and truth<=-.5)
      reversed_sign=(pred<0 and truth>=.5) or (pred>0 and truth<=-.5)
      if pred and p>=.95:
       calls+=1;bad+=int(not ok);opp+=int(reversed_sign)
      if pred-1.95996398454*s<=truth<=pred+1.95996398454*s:cover+=1
      L.append((p,ok,pred!=0))
    for fieldname,expected in [('eligible',n),('calls',calls),('bad',bad),('opposite',opp),('coverage',cover/n),('risk',bad/calls if calls else np.nan)]:
     assert_eq(float(sr[fieldname]),expected)
    if method!='Mean':
     quota=filled=good=0
     for L in ranks.values():
      k=len(L)//10;quota+=k
      chosen=sorted((r for r in L if r[2]),key=lambda t:-t[0])[:k]
      filled+=len(chosen);good+=sum(t[1] for t in chosen)
     row,=[r for r in matched if r['analysis']==label and r['method']==method and r['mask']==mask and r['rate']=='0.1' and r['ranking']=='confidence']
     assert [int(row[k]) for k in ('quota','filled','unsupported','unfilled')]==[quota,filled,filled-good,quota-filled],(role,method,mask)
    validated+=n
 info=dict(cohort=role,patches=len(meta),interior_truths=count*4,max_error=float(err),method_outcomes=validated,verdict='PASS')
 Path('audit/'+role+'_check.json').write_text(json.dumps(info,indent=2)+'\n')
 print(info,flush=True)
if __name__=='__main__':
 for key in sys.argv[1:]:check(key)
