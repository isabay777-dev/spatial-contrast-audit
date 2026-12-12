"""Additional spatial predictors and fixed language model response curves."""
from ref import *
LM=['LFM','Qwen','DeepSeek','Ministral','Gemma']
SPATIAL=['Neighbors','Huber','Spline','BandMean','JointRidge','Trees']
ALL=METHODS+SPATIAL+LM
def bank():
 out=[];stats=[]
 codes=np.array(list(product(range(-2,3),repeat=3)))
 for m in LM:
  rows=filetable('models/'+m+'.tsv')
  assert list(map(lambda r:int(r['id']),rows))==list(range(125))
  L=np.array([[float(r[c]) for c in 'ABCDE'] for r in rows])
  P=np.exp(L-L.max(1,keepdims=True));P/=P.sum(1,keepdims=True)
  f=P@np.arange(-2,3);q=.375*(f-f[::-1])
  assert np.isfinite(q).all() and np.array_equal(q,-q[::-1]) and q[62]==0
  out.append(q)
 return np.array(out)
LOOK=bank()
def bands(t,r):
 y,b=t['y'],t['b']
 def side(a,i):
  use=(b[:,1]*i>0)
  if np.any(use&a):return y[use&a].mean(0)
  return y[use].mean(0) if np.any(use) else y.mean(0)
 groups=[2*b[:,0]<-r,abs(2*b[:,0])<=r,2*b[:,0]>r]
 return np.array([side(g,1)-side(g,-1) for g in groups])
def encode(t,r):
 return np.r_[bands(t,r).ravel(),t['base'],t['y'].std(0,ddof=1),r]
def mirror(x):
 y=x.copy();y[...,:12]*=-1
 return y
def tree(X,Y,ids,rng,depth=0):
 y=Y[ids]
 if len(ids)<12 or depth==7:return [y.mean(0).tolist()]
 j=rng.integers(X.shape[1],size=12)
 Z=X[ids][:,j]
 cut=rng.uniform(Z.min(0),Z.max(0))
 left=Z<cut
 n=left.sum(0);v=(n>=6)&(len(ids)-n>=6)
 if not v.any():return [y.mean(0).tolist()]
 a=left.T@y
 q=(a*a).sum(1)/np.maximum(n,1)+((y.sum(0)-a)**2).sum(1)/np.maximum(1,len(ids)-n)
 k=int(np.argmax(np.where(v,q,-np.inf)))
 return [int(j[k]),float(cut[k]),tree(X,Y,ids[left[:,k]],rng,depth+1),tree(X,Y,ids[~left[:,k]],rng,depth+1)]
def regress(X,Y):
 X=np.vstack((X,mirror(X)));Y=np.vstack((Y,-Y))
 center=X.mean(0);scale=np.maximum(X.std(0),1e-6);Z=(X-center)/scale
 beta=np.linalg.solve(Z.T@Z+25*np.eye(X.shape[1]),Z.T@Y)
 rng=np.random.default_rng(3270)
 return dict(center=center.tolist(),scale=scale.tolist(),beta=beta.tolist(),trees=[tree(X,Y,np.arange(len(X)),rng) for _ in range(48)])
def trees(x,fit):
 yy=[]
 for t in fit['trees']:
  while len(t)>1:t=t[2 if x[t[0]]<t[1] else 3]
  yy.append(t[0])
 return np.mean(yy,0)
def huber(t):
 X=np.c_[np.ones(len(t['z'])),t['z']]
 Y=t['y'];b=np.linalg.lstsq(X,Y,rcond=None)[0]
 for _ in range(6):
  e=Y-X@b
  med=np.median(e,axis=0)
  limit=1.345*np.maximum(.1,1.4826*np.median(abs(e-med),axis=0))
  w=np.minimum(1,limit/np.maximum(abs(e),1e-12)).T[:,:,None]
  A=X.T@(w*X);rhs=X.T@(w*Y.T[:,:,None])
  b=np.linalg.solve(A,rhs)[:,:,0].T
 return np.c_[np.ones(len(t['x'])),t['x']]@b
def spline(t):
 def phi(d):return d*d*np.log(np.maximum(1e-12,d))
 z=t['z'];P=np.c_[np.ones(len(z)),z];D=phi(distance(z,z))
 A=np.block([[D+4*np.eye(len(z)),P],[P.T,np.zeros((3,3))]])
 b=np.linalg.solve(A,np.vstack([t['y'],np.zeros((3,4))]))
 return np.c_[phi(t['d']),np.ones(len(t['x'])),t['x']]@b
def radius(info):return {'small':2,'large':6}.get(info['mask'],4)
def extra(t,r,fit):
 d=t['d'];y=t['y']
 pred={'Neighbors':mix((d<=np.partition(d,5,axis=1)[:,5,None]+1e-9).astype(float),y),'Huber':huber(t),'Spline':spline(t)}
 mu={key:raw(mat,None,t)[0] for key,mat in pred.items()}
 x=encode(t,r);rev=mirror(x)
 mu['JointRidge']=((x-rev)*.5/fit['scale'])@np.array(fit['beta'])
 mu['Trees']=.5*(trees(x,fit)-trees(rev,fit))
 q=np.clip(np.rint(x[:12].reshape(3,4)/.75),-2,2).astype(int)
 mu['BandMean']=.25*q.sum(0)
 index=np.array([25,5,1])@(q+2)
 mu.update(zip(LM,LOOK[:,index]))
 assert len(mu)==11
 return mu,pred
COMPRESSED=['BandMean']+LM
def compress(x):
 q=np.clip(np.rint(x[:12].reshape(3,4)/.75),-2,2).astype(int)
 return np.vstack([.25*q.sum(0),LOOK[:,np.array([25,5,1])@(q+2)]])
def fit_new():
 X=[];Y=[]
 for info,t,_,h in records(['train']):
  X.append(encode(t,radius(info)));Y.append(t['w']@norm(h))
 fit=regress(np.array(X),np.array(Y))
 pred=np.array([compress(x) for x in X])
 slopes=(pred*np.array(Y)[:,None,:]).sum((0,2))/(pred**2).sum((0,2))
 fit['slopes']=dict(zip(COMPRESSED,slopes.tolist()))
 acc={}
 for info,t,_,h in records(['cal']):
  truth=t['w']@norm(h)
  for key,mu in extra(t,radius(info),fit)[0].items():
   if key in COMPRESSED:
    acc.setdefault('slope_'+key+'/'+info['mask'],[]).append(((truth-fit['slopes'][key]*mu)/t['scale'])**2)
   acc.setdefault(key+'/'+info['mask'],[]).append(((truth-mu)/t['scale'])**2)
 fit['calibration']={k:np.sqrt(np.mean(v,axis=0)).tolist() for k,v in acc.items()}
 assert len(acc)==85 and all(all(np.isfinite(u) and u>0 for u in v) for v in fit['calibration'].values())
 Path('results/additional.json').write_text(json.dumps(fit,sort_keys=True)+'\n')
 log(['added',len(X),len(acc)])
def predict_all(t,mask,old,new):
 means={};sds={};maps={}
 for k,(m,C) in predict(t,old).items():
  means[k],s,_=raw(m,C,t)
  sds[k]=s*old['calibration'][k+'/'+mask];maps[k]=m
 m,p=extra(t,radius(dict(mask=mask)),new)
 means.update(m);maps.update(p)
 for k in m:sds[k]=t['scale']*new['calibration'][k+'/'+mask]
 return np.array([means[k] for k in ALL]),np.array([sds[k] for k in ALL]),np.array([maps[k] for k in ALL[:9]])
def toy():
 rc=np.array([[i,j] for i in range(-8,9) for j in range(-16,17) if (i+j)%2==0])
 c=np.flatnonzero((rc==0).all(1))[0]
 u,v=indices(rc,c,'interior',4,1);g=np.where(hd(rc)==5)[0]
 rng=np.random.default_rng(3270)
 x=rc[:,1];y=np.stack([np.ones(len(rc)),np.sign(x),x/4,np.sign(x)+rng.normal(0,.75,len(x))],1)+4
 t=setup((rc[u],rc[v],rc[g],y[v]))
 flip=setup((rc[u],rc[v],rc[g],2*t['base']-y[v]))
 assert score(1,.2,0)[1:]==(1,0,0,1) and score(1,.2,-1)[1:]==(1,0,1,0) and score(0,.1,1)[1]==0
 assert (bands(t,4)[:,0]==0).all() and (bands(t,4)[:,1]==2).all()
 rows=[]
 for m,f in zip(LM,LOOK):
  a=np.array(list(product(range(-2,3),repeat=3))).mean(1)*.75
  rows.append(dict(model=m,constant_plus_2=f[-1],constant_plus_1=f[93],zero=f[62],max_abs=abs(f).max(),same_sign_on_nonzero=np.mean(np.sign(f[a!=0])==np.sign(a[a!=0])),correlation_to_mean=np.corrcoef(a,f)[0,1]))
 save('audit/control_responses.tsv',rows)
 if Path('results/additional.json').exists():
  fits=[json.loads(Path('results/'+p+'.json').read_text()) for p in ('checkpoint','additional')]
  m,s,p=predict_all(t,'interior',*fits)
  assert np.max(abs(m[:9,0]))<1e-8 and np.max(abs(m[9:,0][[0,3,4,5,6,7]]))==0
  assert np.allclose(m[[ALL.index(k) for k in COMPRESSED]],compress(encode(t,4)))
  save('audit/surfaces.tsv',[dict(model=k,**dict(zip(['flat','step','slope','noisy_step'],a))) for k,a in zip(ALL+['measured'],[*m,t['w']@y[u]])])
if __name__=='__main__':
 toy()
 if 'fit' in sys.argv:
  train();assert Path('results/checkpoint.json').read_bytes()==Path('../results/checkpoint.json').read_bytes()
  fit_new();toy()
