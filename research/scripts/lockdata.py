"""Seal a whole out-of-development count table before any scoring. No outcome metrics."""
from geometry import *
import datetime, itertools
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for x in iter(lambda:f.read(2<<20),b''):h.update(x)
 return h.hexdigest()
def seal(name,paths):
 p=Path(name)
 assert not p.exists(),name
 p.write_text(''.join(f'{sha(x)}  {x}\n' for x in paths))
 p.with_suffix('.time').write_text(datetime.datetime.now().astimezone().isoformat()+'\n')
def verify(p):
 for line in Path(p).read_text().splitlines():
  h,s=line.split('  ',1)
  assert sha(s)==h,s
def whole(p):
 with open(p) as f:
  it=csv.reader(f,delimiter='\t');names=next(it);seen=set()
  assert names==['section','donor','barcode','row','col','total']+[g[k] for g in filetable('design/panel.tsv') for k in ['gene1','gene2','gene3']]
  for s,rows in itertools.groupby(it,lambda r:r[0]):
   assert s not in seen and s
   seen.add(s);rows=list(rows)
   d=rows[0][1]
   assert len({r[2] for r in rows})==len(rows) and d and all(r[1]==d and len(r)==18 for r in rows)
   z=np.array([r[3:] for r in rows],np.int64);z=z[np.lexsort((z[:,1],z[:,0]))]
   rc=z[:,:2].copy();a=z[:,2:].copy()
   assert len(set(map(tuple,rc)))==len(rows) and np.all((rc.sum(1)-rc[0].sum())%2==0)
   assert (a[:,0]>0).all() and (a>=0).all() and np.all(a[:,1:].sum(1)<=a[:,0])
   yield s,d,rc,a
def interior(s,d,rc):
 # Same seeded order and decisions as geometry.build, using lattice lookups for sparse arrays.
 rng=np.random.default_rng(seed(327010,s));out=[]
 R,C=rc.min(0)-20
 a=rc-[R,C];grid=np.zeros(tuple(a.max(0)+21),bool)
 grid[tuple(a.T)]=1
 offsets=np.array([(i,j) for i in range(-5,6) for j in range(-10,11) if (i+j)%2==0 and abs(i)+abs(j)<=10])
 assert len(offsets)==91
 good=np.ones(len(a),bool)
 for i,j in offsets:good &= grid[a[:,0]+i,a[:,1]+j]
 for c in rng.permutation(len(rc)):
  if not good[c]:continue
  dist=hd(rc-rc[c])
  if (dist<=8).sum()<184:continue
  ns=seed(327011,s,c,'interior')
  u,v=indices(rc,c,'interior',4,ns)
  assert len(u)==61 and len(v)>=93
  out.append(dict(section=s,donor=d,mask='interior',radius=4,center=c,row=rc[c,0],col=rc[c,1],seed=ns,hidden=len(u),visible=len(v),sha256=hashlib.sha256(np.r_[u,-1,v].astype('<i4').tobytes()).hexdigest()))
  good[dist<=13]=False
  if len(out)==18:break
 return out
def masks(cohort,p):
 v1={r['donor'] for r in filetable('design/split.tsv')+filetable('design/external_eligibility.tsv')}
 stats=[];allrows=[];fingerprints=set()
 for s,d,rc,z in whole(p):
  assert d not in v1,d
  h=hashlib.sha256(np.c_[rc,z].astype('<i8').tobytes()).hexdigest()
  assert h not in fingerprints;fingerprints.add(h)
  q=interior(s,d,rc)
  if not stats:assert q==[m for m in build(s,d,rc) if m['mask']=='interior']
  hidden=set();visible=set()
  for m in q:
   c=m['center'];dist=hd(rc-rc[c])
   prot=set(np.flatnonzero(dist<=5))
   assert hidden.isdisjoint(prot);hidden.update(prot)
   visible.update(np.flatnonzero((dist>5)&(dist<=8)))
  assert hidden.isdisjoint(visible)
  allrows+=q
  cc=components(rc)
  stats.append(dict(cohort=cohort,source=p,role='external',section=s,donor=d,spots=len(rc),holes=len(q),components=len(cc),largest=cc[0],isolates=cc.count(1),target=61*len(q),guard=30*len(q),context=len(visible),median_total=np.median(z[:,0]),profile_sha256=h))
 a='design/'+cohort+'_sections.tsv';b='design/'+cohort+'_masks.tsv'
 assert allrows
 save(a,stats);save(b,allrows)
 seal('design/'+cohort+'.sha256',[p,a,b])
 print(cohort,len(set(r['donor'] for r in stats)),len(stats),sum(r['spots'] for r in stats),len(allrows))
if __name__=='__main__':masks(*sys.argv[1:])
