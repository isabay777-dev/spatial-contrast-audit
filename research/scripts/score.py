"""Test-time endpoint generation. All predictors are frozen, both with authentic and destroyed protected counts."""
from additions import *
from lockdata import verify,whole
import datetime
REPLAY=['test','pilot','transfer']
def external(role):
 verify('design/'+role+'.sha256')
 qa=filetable('design/'+role+'_sections.tsv')
 q={}
 for m in filetable('design/'+role+'_masks.tsv'):q.setdefault(m['section'],[]).append(m)
 assert len(set(r['source'] for r in qa))==1
 for s,d,rc,counts in whole(qa[0]['source']):
  for m in q.get(s,[]):
   c=int(m['center'])
   assert m['donor']==d and m['mask']=='interior'
   u,v=indices(rc,c,'interior',4,int(m['seed']))
   g=np.flatnonzero(hd(rc-rc[c])==5)
   assert m['sha256']==hashlib.sha256(np.r_[u,-1,v].astype('<i4').tobytes()).hexdigest()
   t=setup(inputs(rc,counts,u,v,g,c))
   altered=counts.copy()
   altered[np.r_[u,g]]=0;altered[np.r_[u,g],0]=1
   twin=setup(inputs(rc,altered,u,v,g,c))
   assert all(np.array_equal(t[k],twin[k]) for k in t)
   yield dict(role=role,donor=d,section=s,mask='interior',center=c),t,twin,counts[u]
def evaluate(role,old,new):
 out=Path('results')/(role+'.npz')
 if out.exists():raise FileExistsError(out)
 entries=records([role]) if role in REPLAY else external(role)
 ref=None
 if role in REPLAY:
  fh=open('../results/'+role+'.tsv')
  ref=csv.DictReader(fh,delimiter='\t')
 meta=[];z=[]
 for info,t,twin,h in entries:
  mask=info['mask']
  mu,sd,maps=predict_all(t,mask,old,new)
  recheck=predict_all(twin,mask,old,new)
  assert all(np.array_equal(x,y) for x,y in zip((mu,sd,maps),recheck))
  # Slopes are a pre-specified supplementary analysis, not additional checkpoints.
  sm=np.array([mu[ALL.index(k)]*new['slopes'][k] for k in COMPRESSED])
  ss=np.array([t['scale']*new['calibration']['slope_'+k+'/'+mask] for k in COMPRESSED])
  assert np.isfinite([mu,sd]).all() and np.all(sd>0)
  assert np.array_equal(mu[[ALL.index(k) for k in COMPRESSED]],compress(encode(t,radius(info))))
  measured=norm(h);y=t['w']@measured
  sse=np.array([[np.sum((measured[:,j]-m[:,j])**2) for j in range(4)] for m in maps])
  a,b,n=half(h,np.random.default_rng(seed(327016,*info.values())))
  aa=t['w']@a;bb=t['w']@b
  if ref is not None:
   for i,k in enumerate(METHODS):
    for j,p in enumerate(PANELS):
     r=next(ref)
     assert all(r[f]==str(v) for f,v in info.items()) and r['method']==k and r['panel']==p
     assert all(float(r[f])==v for f,v in zip(['actual','mu','sd','half1','half2','sse'],[y[j],mu[i,j],sd[i,j],aa[j],bb[j],sse[i,j]])), (r['section'],k,p)
     assert tuple(float(r[f]) for f in ['confidence','call','supported','opposite','weak'])==score(mu[i,j],sd[i,j],y[j])
  meta.append(dict(**info,hidden=len(h),empty_half=n))
  z.append((mu,sd,sm,ss,y,sse,aa,bb,compress(encode(t,radius(info)))[0]))
  if len(z)%500==0:log([role,len(z)])
 if ref is not None:
  assert next(ref,None)==None
  fh.close()
 assert len(z)
 save('results/'+role+'_cases.tsv',meta)
 arrays={k:np.array(v) for k,v in zip(['mu','sd','scaled_mu','scaled_sd','actual','sse','half1','half2','band_mean'],zip(*z))}
 np.savez_compressed(out,methods=ALL,panels=PANELS,compressed=COMPRESSED,**arrays)
 log([datetime.datetime.now().astimezone().isoformat(timespec='seconds'),role,len(z),'invariant',len(z)*4*6 if ref is not None else 0,'v1 forecasts matched'])
if __name__=='__main__':
 for file in ['fit','fitted','score']:verify('design/'+file+'.sha256')
 old,new=[json.loads(Path('results/'+p+'.json').read_text()) for p in ('checkpoint','additional')]
 for key in sys.argv[1:]:evaluate(key,old,new)
