"""Post-sweep calibration-source diagnostic for the pre-existing Patch–IDW pair only."""
from expand import *
def refactors():
 old,new=[json.loads(Path(q+'results/checkpoint.json').read_text()) for q in ('','expanded/')]
 assert old['power']==new['power']==2
 allf={}
 for cohort in ['original','expanded']:
  stream=ref.records(['cal']) if cohort=='original' else development(['cal'])
  if cohort=='expanded':os.chdir(root/'expanded')
  vals={}
  for meta,t,_,h in stream:
   if meta['mask']!='interior':continue
   y=t['w']@norm(h)
   for name,fit in [('original',old),('expanded',new)]:
    p=predict(t,fit)
    for k in ['IDW','Patch']:
     mu,s,_=raw(*p[k],t)
     vals.setdefault((name,cohort,k),[]).append(((y-mu)/s)**2)
  os.chdir(root)
  for (name,c,k),mat in vals.items():
   mult=np.sqrt(np.mean(mat,axis=0))
   if name==c:assert np.allclose(mult,(old if c=='original' else new)['calibration'][k+'/interior'],atol=1e-13,rtol=0)
   allf[name,c,k]=mult
 return allf
def evaluate_cross(role,allf):
 rows=[]
 for name,r in [('original',role),('expanded','Big'+role)]:
  donors=np.repeat([r['donor'] for r in filetable('results/'+r+'_cases.tsv')],4)
  with np.load('results/'+r+'.npz') as f:a=dict(f)
  y=a['actual'].ravel()
  for k in ['IDW','Patch']:
   j=list(a['methods']).index(k);mu=a['mu'][:,j].ravel()
   good=np.sign(mu)*y>=.5
   for c in ['original','expanded']:
    m=allf[name,c,k]/allf[name,name,k]
    s=(a['sd'][:,j]*m).ravel()
    q=(abs(mu)-.5)/s;call=(q>=1.6448536269514722)&(mu!=0)
    p=np.array([.5*math.erfc(-v/math.sqrt(2)) for v in q])
    cx=unfilled=bad=0
    for d in sorted(set(donors)):
     v=np.flatnonzero(donors==d);cnt=len(v)//10
     z=v[mu[v]!=0];order=z[np.argsort(-p[z],kind='stable')[:cnt]]
     cx+=cnt;bad+=cnt-int(good[order].sum());unfilled+=cnt-len(order)
    failed=int((call&~good).sum())
    if c==name:
     row,=[f for f in filetable('results/'+r+'_summary.tsv') if f['method']==k and f['analysis']=='primary']
     assert (int(row['bad']),int(row['calls']))==(failed,call.sum())
     rank,=[f for f in filetable('results/'+r+'_matched.tsv') if f['method']==k and f['analysis']=='primary' and f['rate']=='0.1' and f['ranking']=='confidence']
     assert int(rank['quota'])==cx and int(rank['unsupported'])+int(rank['unfilled'])==bad
    rows.append(dict(role=role,model=k,parameters=name,calibration=c,calls=call.sum(),bad=failed,risk=failed/call.sum() if call.any() else np.nan,mean_width=np.mean(3.919927969*s),coverage=np.mean(abs(mu-y)<=1.95996398454*s),slots=cx,bad10=bad,unfilled=unfilled))
 save('results/'+role+'_crossed.tsv',rows)
if __name__=='__main__':
 f=refactors()
 save('audit/crossed_factors.tsv',[dict(fit=n,cal=c,model=k,**dict(zip(PANELS,z))) for (n,c,k),z in f.items()])
 for role in sys.argv[1:]:evaluate_cross(role,f)
