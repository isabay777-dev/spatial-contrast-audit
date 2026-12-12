"""Separate exploratory native HD stress check. Reuse prediction code with square grid physical coordinates."""
from score import *
import baseline,gzip
from lockdata import seal,sha
def squares(a):
 return np.column_stack((a[:,1],a[:,0])).astype(float)
lattice=np.array([(i,j) for i in range(-8,9) for j in range(-8,9)])
dist=(lattice*lattice).sum(1)
u=np.flatnonzero(dist<=16);g=np.flatnonzero((dist>16)&(dist<=25));v=np.flatnonzero((dist>25)&(dist<=64))
assert (len(u),len(g),len(v))==(49,32,116)
def data(s):
 p=Path('data/cellx/'+s+'_panel.tsv.gz')
 v=Path('data/cellx/'+s+'_coverage.tsv.gz')
 with gzip.open(p,'rt') as f:next(f);sec,d,*_=next(f).split('\t')
 assert sec==s
 a=np.loadtxt(p,dtype=np.int64,skiprows=1,usecols=range(3,18),delimiter='\t')
 b=np.loadtxt(v,dtype=np.int64,skiprows=1,delimiter='\t')
 assert np.array_equal(a[:,:2],b[:,:2]) and (a[:,2]>0).all() and (b[:,3]>0).all()
 n,m=a[:,:2].max(0)+1
 grid=np.full((n,m),-1,int)
 grid[tuple(a[:,:2].T)]=np.arange(len(a))
 assert (grid>=0).sum()==len(a)
 return grid,a[:,2:],b[:,3],d
def lock(role,sections):
 cases=[];inputs=[];qa=[]
 for s in sections:
  grid,counts,weights,d=data(s)
  n,m=grid.shape
  cum=np.zeros(3,int);start=len(cases)
  used=np.zeros(len(counts),bool)
  for i in range(8,n-8,17):
   for j in range(8,m-8,17):
    z=grid[i-8:i+9,j-8:j+9].ravel()
    if z.min()<0:continue
    assert not used[z].any();used[z]=True
    cum+=[weights[z[x]].sum() for x in (u,g,v)]
    cases.append(dict(section=s,donor=d,mask='interior',row=i,col=j,center=i*m+j,sha256=hashlib.sha256(z.astype('<i8').tobytes()).hexdigest()))
  inputs.extend(['data/cellx/'+s+'_'+t+'.tsv.gz' for t in ('panel','coverage')])
  qa.append(dict(section=s,donor=d,positive8=len(counts),native=weights.sum(),holes=len(cases)-start,native_target=cum[0],native_guard=cum[1],native_context=cum[2]))
 save('audit/'+role+'_native.tsv',qa)
 if not cases:raise ValueError('No complete positive tiles')
 path='design/'+role+'_masks.tsv';save(path,cases)
 seal('design/'+role+'.sha256',inputs+[path,'scripts/square.py','design/HD_SQUARE.md'])
 print(role,len(cases))
def squares_external(role):
 verify('design/'+role+'.sha256')
 for s,rows in itertools.groupby(filetable('design/'+role+'_masks.tsv'),lambda r:r['section']):
  grid,a,weights,d=data(s)
  for r in rows:
   i,j=int(r['row']),int(r['col']);z=grid[i-8:i+9,j-8:j+9].ravel()
   assert r['donor']==d and r['sha256']==hashlib.sha256(z.astype('<i8').tobytes()).hexdigest()
   alt=a[z].copy();alt[np.r_[u,g]]=0;alt[np.r_[u,g],0]=1
   t,twin=[setup(inputs(lattice,arr,u,v,g,144)) for arr in (a[z],alt)]
   assert all(np.array_equal(t[k],twin[k]) for k in t)
   yield dict(role=role,donor=d,section=s,mask='interior',center=int(r['center'])),t,twin,a[z[u]]
if __name__=='__main__':
 import score as engine
 role=sys.argv[1];assert role.startswith('SQ')
 if sys.argv[2:] and sys.argv[2]!='score':lock(role,sys.argv[2:])
 else:
  for file in ['fit','fitted','score']:verify('design/'+file+'.sha256')
  baseline.xy=squares
  engine.external=squares_external
  old,new=[json.loads(Path('results/'+p+'.json').read_text()) for p in ('checkpoint','additional')]
  evaluate(role,old,new)
