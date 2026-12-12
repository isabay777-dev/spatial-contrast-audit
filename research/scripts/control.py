"""Exploratory falsification, no model selection. No biological training or testing records."""
from additions import *
def run(version):
 path=Path('expanded/results') if version=='expanded' else Path('results')
 fit=[json.loads((path/(p+'.json')).read_text()) for p in ('checkpoint','additional')]
 rc=np.array([[i,j] for i in range(-8,9) for j in range(-16,17) if (i+j)%2==0 and abs(i)+abs(j)<=16])
 c=np.flatnonzero((rc==0).all(1))[0]
 u,v=indices(rc,c,'interior',4,1);g=np.where(hd(rc)==5)[0]
 side=np.sign(rc[:,1])[:,None];tab=[]
 for kind in ('independent_noise','step','one_flat'):
  rng=np.random.default_rng(seed(327024,kind))
  mu=[];sd=[];y=[]
  for rep in range(256):
   error=.3*rng.normal(size=(len(rc),1))+.6*rng.normal(size=(len(rc),4))
   d=np.array([1,1,1,1]) if rep%2 else np.array([-1,-1,-1,-1])
   values=4+error
   if kind=='step':values+=side*d
   if kind=='one_flat':
    values+=1.5*side*d
    values[:,rep%4]=4
   t=setup((rc[u],rc[v],rc[g],values[v]))
   m,s,_=predict_all(t,'interior',*fit)
   sl=[rep%4] if kind=='one_flat' else list(range(4))
   mu.append(m[:,sl]);sd.append(s[:,sl]);y.extend((t['w']@values[u])[sl])
  y=np.array(y)
  for name,m,s in zip(ALL,np.concatenate(mu,axis=1),np.concatenate(sd,axis=1)):
   call=(abs(m)-.5>=1.6448536269514722*s)&(m!=0)
   bad=call&(np.sign(m)*y<.5)
   tab.append(dict(fit=version,scenario=kind,method=name,eligible=len(y),calls=int(call.sum()),unsupported=int(bad.sum()),above_margin=int((abs(m)>=.5).sum()),mae=float(np.mean(abs(m-y))),max_abs=float(max(abs(m))),coverage=float(np.mean(abs(m-y)<=1.95996398454*s))))
 save('audit/control_'+version+'.tsv',tab)
 print('PASS',version,len(tab),'rows')
if __name__=='__main__':
 for v in sys.argv[1:]:run(v)
