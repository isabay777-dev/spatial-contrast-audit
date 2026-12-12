import os,sys,time,resource,json,hashlib,math,itertools
from geometry import *
from baseline import *
start=time.perf_counter()
def log(msg):
 print(round(time.perf_counter()-start,3),'s',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'rss',msg,flush=True)
def records(accept):
 roles={r['donor']:r['role'] for r in filetable('design/split.tsv')}
 paths={'core':'derived/core.tsv','pilot':'data/external/pilot.tsv','transfer':'data/external/transfer.tsv'}
 for source,p in paths.items():
  if source=='transfer':
   if 'transfer' not in accept:continue
   roles.update({r['donor']:'transfer' for r in filetable('design/external_eligibility.tsv') if r['status']=='transfer'})
  if source=='pilot' and 'pilot' not in accept:continue
  if source=='core' and not set(accept)&{'train','tune','cal','test'}: continue
  index={}
  for m in filetable('design/transfer_masks.tsv' if source=='transfer' else 'design/masks.tsv'):
   index.setdefault(m['section'],[]).append(m)
  for s,d,rc,counts in read("../"+p):
   if roles[d] not in accept:continue
   log([roles[d],s])
   for m in index.get(s,[]):
    assert m['donor']==d
    c,r=int(m['center']),int(m['radius'])
    u,v=indices(rc,c,m['mask'],r,int(m['seed']))
    g=np.flatnonzero(hd(rc-rc[c])==r+1) if m['mask']!='random' else np.empty(0,int)
    assert m['sha256']==hashlib.sha256(np.r_[u,-1,v].astype('<i4').tobytes()).hexdigest()
    t=setup(inputs(rc,counts,u,v,g,c))
    # Stress-test the exact preparation path including raw totals and guard.
    altered=counts.copy()
    altered[np.r_[u,g]]=0
    altered[np.r_[u,g],0]=1
    twin=setup(inputs(rc,altered,u,v,g,c))
    assert all(np.array_equal(t[k],twin[k]) for k in t)
    yield dict(role=roles[d],donor=d,section=s,mask=m['mask'],center=c),t,twin,counts[u]
def train():
 powers=[1,2,4];ranges=[2,4,8];penalties=[.001,.1,10.]
 xx=np.zeros((4,5,5));xy0=np.zeros((4,5))
 trainrows=[]
 for info,t,_,h in records(['train']):
  f=t['features'];y=norm(h)-t['base']
  xx+=np.einsum('npj,npk->pjk',f,f)
  xy0+=np.einsum('npj,np->pj',f,y)
  trainrows.append((f,t['dd'],y))
 def coef(l):return np.linalg.solve(xx+l*np.eye(5),xy0[...,None])[...,0]
 scores={m:{k:[] for k in grid} for m,grid in [('IDW',powers),('GP',ranges),('Patch',penalties)]}
 for info,t,_,h in records(['tune']):
  if info['mask']!='interior':continue
  y=norm(h)
  for method,grid in scores.items():
   for k in grid:
    if method=='IDW':pred=mix(t['d']**-k,t['y'])
    if method=='GP':pred=gp(t,k)[0]
    if method=='Patch':pred=patch(t,coef(k))
    grid[k].append(float(np.mean((t['w']@(pred-y))**2)))
 best={m:min(scores[m],key=lambda k:np.mean(scores[m][k])) for m in scores}
 save('results/tuning.tsv',[dict(method=m,parameter=k,contrast_mse=np.mean(v),patches=len(v),selected=int(k==best[m])) for m in scores for k,v in scores[m].items()])
 beta=coef(best['Patch'])
 nm=0;nv=0;sq=0;cross=0
 for f,dd,y in trainrows:
  e=y-np.einsum('npj,pj->np',f,beta)
  i,j=np.where((dd>.99)&(dd<1.01))
  sq+=(e**2).sum(0);nv+=len(e)
  cross+=(e[i]*e[j]).sum(0);nm+=len(i)
 variance=sq/nv;rho=np.clip(cross/nm/variance/math.exp(-1/3),0,.95)
 fit=dict(power=best['IDW'],range=best['GP'],ridge=best['Patch'],variance=variance.tolist(),rho=rho.tolist(),beta=beta.tolist(),train_patches=len(trainrows),train_spots=nv)
 assert np.isfinite(variance).all() and min(variance)>0
 log(['fit',best,rho])
 acc={}
 for info,t,_,h in records(['cal']):
  predictions=predict(t,fit)
  truth=t['w']@norm(h)
  for k,(m,C) in predictions.items():
   mu,s,_=raw(m,C,t)
   acc.setdefault(k+'/'+info['mask'],[]).append(((truth-mu)/s)**2)
 fit['calibration']={k:np.sqrt(np.mean(v,axis=0)).tolist() for k,v in acc.items()}
 assert all(all(np.isfinite(u) and u>0 for u in v) for v in fit['calibration'].values())
 Path('results/checkpoint.json').write_text(json.dumps(fit,indent=2,sort_keys=True)+'\n')
 log('calibration complete')
def draws(info,t,method,m,C,scale):
 rows=[]
 for j,panel in enumerate(PANELS):
  rng=np.random.default_rng(seed(327013,info['donor'],method,panel))
  z=rng.standard_normal((4096,len(m)))
  L=np.linalg.cholesky(C[j])*scale[j]
  joint=m[:,j]+z@L.T
  diag=m[:,j]+z*np.sqrt(np.diag(C[j]))*scale[j]
  w=t['w'];analytic=np.linalg.norm(w@L)
  emp=(joint@w).std(ddof=1)
  rows.append(dict(**info,method=method,panel=panel,analytic=analytic,empirical=emp,independent=(diag@w).std(ddof=1),relative_error=abs(emp/analytic-1)))
 return rows
def half(counts,rng):
 a=counts[:,1:].reshape(-1,4,3).sum(2)
 b=np.column_stack([a,counts[:,0]-a.sum(1)])
 c=rng.binomial(b,.5)
 def transform(z):
  return np.log2(1+1e4*z[:,:4]/np.maximum(1,z.sum(1))[:,None])
 return transform(c),transform(b-c),int(((c.sum(1)==0)|((b-c).sum(1)==0)).sum())
