"""Prediction-only library. Inputs contain geometry and measured context. No metadata."""
import numpy as np, math
from geometry import xy,hd,NBR
METHODS=['Mean','IDW','Plane','Harmonic','GP','Patch']
PANELS=['myelin','synaptic','astroglial','GABA_related']
def norm(counts):
 assert (counts[:,0]>0).all()
 return np.log2(1+1e4*counts[:,1:].reshape(-1,4,3).sum(2)/counts[:,0,None])
def distance(x,y):
 return np.sqrt(np.maximum(0,(x*x).sum(1)[:,None]+(y*y).sum(1)[None,:]-2*x@y.T))
def mix(weights,y):
 return (weights/weights.sum(axis=1,keepdims=True))@y
def inputs(rc,counts,u,v,g,c):
 # Only the visible slice is normalized, never the entire array.
 assert not np.intersect1d(u,v).size
 a,b,h=rc[u]-rc[c],rc[v]-rc[c],rc[g]-rc[c]
 return a,b,h,norm(counts[v])
def setup(info):
 a,b,h,y=info
 x,z=xy(a),xy(b)
 d=distance(x,z)
 assert d.min()>.99
 w=(x[:,0]>0).astype(float);minus=(x[:,0]<0).astype(float)
 w=w/w.sum()-minus/minus.sum()
 base=y.mean(0);cy=y-base
 coef=np.linalg.lstsq(z-z.mean(0),cy,rcond=None)[0]
 plane=base+x@coef-(z.mean(0)@coef)
 features=np.stack([cy[d.argmin(1)],mix(d**-2,cy),mix(d**-4,cy),plane-base,mix(np.exp(-(d**2)/8),cy)],axis=2)
 return dict(a=a,b=b,h=h,y=y,x=x,z=z,d=d,w=w,base=base,cy=cy,plane=plane,features=features,dd=distance(x,x),scale=np.sqrt(np.maximum(.05,y.std(0,ddof=1))))
def harmonic(t):
 # All unknown sites (including guards) are connected where physical neighbors exist.
 a,b,h=t['a'],t['b'],t['h'];u=np.vstack([a,h]);n=len(u)
 dist=distance(xy(u),xy(u))
 hh=((dist>.9)&(dist<1.01)).astype(float)
 hv=(distance(xy(u),t['z'])<1.01).astype(float)
 L=np.diag(hh.sum(1)+hv.sum(1)+1e-6)-hh
 return t['base']+np.linalg.solve(L,hv@t['cy'])[:len(a)]
def gp(t,l):
 A=np.exp(-distance(t['z'],t['z'])/l)+np.eye(len(t['z']))*.5
 B=np.exp(-t['d']/l)
 W=np.linalg.solve(A,B.T).T
 C=np.exp(-t['dd']/l)+np.eye(len(t['x']))*.5-W@B.T
 return t['base']+W@t['cy'],(C+C.T)*.5
def patch(t,beta):
 return t['base']+np.einsum('npj,pj->np',t['features'],beta)
def predict(t,fit):
 n=len(t['x'])
 out={'Mean':(np.broadcast_to(t['base'],(n,4)),None),
      'IDW':(mix(t['d']**-fit['power'],t['y']),None),
      'Plane':(t['plane'],None),'Harmonic':(harmonic(t),None)}
 m,C=gp(t,fit['range'])
 out['GP']=(m,np.broadcast_to(C,(4,n,n)))
 rho=np.asarray(fit['rho'])[:,None,None]
 cov=np.asarray(fit['variance'])[:,None,None]*((1-rho)*np.eye(n)+rho*np.exp(-t['dd']/3))
 out['Patch']=(patch(t,np.asarray(fit['beta'])),cov)
 return out
def raw(m,C,t):
 w=t['w']
 contrast=w@m
 if C is None:sd=indep=np.ones(4)
 else:
  sd=np.sqrt((C@w)@w)
  indep=np.sqrt(np.diagonal(C,axis1=1,axis2=2)@(w*w))
 if C is None and np.all(m==m[0]): contrast=np.zeros(4)
 return contrast,sd*t['scale'],indep*t['scale']
def score(m,s,actual,margin=.5):
 assert math.isfinite(s) and s>0 and math.isfinite(m) and math.isfinite(actual)
 direction=int(np.sign(m))
 confidence=.5*math.erfc((margin-abs(m))/(s*math.sqrt(2)))
 call=int(direction!=0 and confidence>=.95)
 aligned=direction*actual
 supported=int(aligned>=margin)
 opposite=int(aligned<=-margin)
 weak=int(abs(actual)<margin)
 return confidence,call,supported,opposite,weak
