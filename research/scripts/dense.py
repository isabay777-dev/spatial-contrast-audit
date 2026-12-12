"""Use all naturally separated training centers. No extension of test masks."""
from expand import *
import expand,full_geometry
def prepare_dense():
 verify('expanded/design/locked.sha256')
 verify('expanded/design/fitted.sha256')
 verify('density/design/plan.sha256')
 for f in ['panel.tsv','split.tsv']:
  Path('density/design/'+f).write_bytes(Path('expanded/design/'+f).read_bytes())
 meta=filetable('expanded/design/sections.tsv')
 by={r['section']:r for r in meta}
 q={}
 for m in filetable('expanded/design/masks.tsv'):q.setdefault(m['section'],[]).append(m)
 rows=[];counts=[]
 def token(x):return x['mask'],int(x['center']),x['sha256']
 for src,p in paths.items():
  for sec,d,rc,z in whole(p):
   if sec not in by:continue
   r=by[sec];original=q.get(sec,[])
   if r['role']=='train':
    a=full_geometry.build(sec,d,rc)
    assert set(map(token,original))<=set(map(token,a))
    assert len(set(map(token,a)))==len(a)
    assert [token(x) for x in original if x['mask']=='edge']==[token(x) for x in a if x['mask']=='edge']
   else:a=original
   observed=set();targets=set()
   for k in sorted({m['mask'] for m in a}):
    protected=set();context=set()
    for m in a:
     if m['mask']!=k:continue
     c=int(m['center']);rr=int(m['radius']);u,v=indices(rc,c,k,rr,int(m['seed']))
     gu=np.flatnonzero(hd(rc-rc[c])==rr+1) if k!='random' else []
     assert protected.isdisjoint(u)
     protected.update(u);protected.update(gu);context.update(v)
     targets.update(u);observed.update(v);observed.update(u if r['role']=='train' else u[rc[u,1]!=rc[c,1]])
    assert protected.isdisjoint(context)
   counts.append(dict(source=src,section=sec,role=r['role'],eligible=len(rc),before=len(original),after=len(a),union=len(observed),targets=len(targets)))
   rows.extend(a);r['holes']=len(a);r['primary']=sum(m['mask']=='interior' for m in a)
 save('density/design/sections.tsv',meta)
 save('density/design/masks.tsv',rows)
 save('density/design/coverage.tsv',counts)
 seal('density/design/locked.sha256',['density/design/plan.sha256','expanded/design/locked.sha256','density/design/sections.tsv','density/design/split.tsv','density/design/panel.tsv','density/design/masks.tsv','density/design/coverage.tsv'])
 print([sum(x[k] for x in counts if x['role']=='train') for k in ['eligible','before','after','union','targets']],flush=True)
def train_dense():
 for p in ['design/fit.sha256','density/design/plan.sha256','density/design/locked.sha256','expanded/design/locked.sha256']:verify(p)
 os.chdir('density')
 ref.records=development;plus.records=development
 ref.train();plus.fit_new()
 os.chdir(root)
 seal('density/design/fitted.sha256',['density/results/'+k for k in ('checkpoint.json','additional.json','tuning.tsv')])
def evaluate_dense():
 for p in ['design/fit.sha256','density/design/plan.sha256','density/design/locked.sha256','density/design/fitted.sha256','design/Atlas.sha256']:verify(p)
 role='DenseAtlas'
 for label in ['masks','sections']:
  Path('design/'+role+'_'+label+'.tsv').write_bytes(Path('design/Atlas_'+label+'.tsv').read_bytes())
 seal('design/'+role+'.sha256',[filetable('design/Atlas_sections.tsv')[0]['source'],'design/'+role+'_sections.tsv','design/'+role+'_masks.tsv','density/design/fitted.sha256'])
 fit=[json.loads(Path('density/results/'+k+'.json').read_text()) for k in ['checkpoint','additional']]
 def fixed(key,*tokens):
  assert key==327016 and tokens[0]==role
  return seed(key,'Atlas',*tokens[1:])
 engine.seed=fixed
 try:engine.evaluate(role,*fit)
 finally:engine.seed=seed
 assert Path('results/DenseAtlas_cases.tsv').read_text().replace(role+'\t','Atlas\t')==Path('results/Atlas_cases.tsv').read_text()
 with np.load('results/DenseAtlas.npz') as x,np.load('results/Atlas.npz') as y:
  for k in ['actual','half1','half2','band_mean','methods','panels']:assert np.array_equal(x[k],y[k])
def remaining():
 sweep={r['section'] for r in filetable('design/Sweep_sections.tsv')}
 results=[]
 for name in ['Atlas','BigAtlas','DenseAtlas']:
  rows=filetable('results/'+name+'_cases.tsv')
  ids=[i for i,r in enumerate(rows) if r['section'] not in sweep]
  donors=np.repeat([rows[i]['donor'] for i in ids],4)
  with np.load('results/'+name+'.npz') as f:a=dict(f)
  truth=a['actual'][ids].ravel()
  for j,k in enumerate(a['methods']):
   m=a['mu'][ids,j].ravel();s=a['sd'][ids,j].ravel()
   u=(abs(m)-.5)/s
   conf=np.array([.5*math.erfc(-v/math.sqrt(2)) for v in u])
   call=(conf>=.95)&(m!=0);bad=np.sign(m)*truth<.5
   slots=loss=0
   if k!='Mean':
    for d in sorted(set(donors)):
     idx=np.flatnonzero(donors==d);n=len(idx)//10
     idx=idx[m[idx]!=0];order=idx[np.argsort(-conf[idx],kind='stable')[:n]]
     slots+=n;loss+=n-len(order)+int(bad[order].sum())
   results.append(dict(fit=name,method=k,donors=len(set(donors)),scored_sections=len(set(rows[i]['section'] for i in ids)),eligible=len(m),calls=int(call.sum()),unsupported=int((bad&call).sum()),slots=slots,bad10=loss,mae=np.mean(abs(truth-m)),coverage=np.mean(abs(truth-m)<=1.95996398454*s)))
 save('results/remaining_sections.tsv',results)
if __name__=='__main__':
 for op in sys.argv[1:]:{'prepare':prepare_dense,'fit':train_dense,'score':evaluate_dense,'remaining':remaining}[op]()
