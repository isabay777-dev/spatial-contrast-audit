"""Compute risks, abstention, coverage, sensitivity and donor-cluster comparisons."""
from additions import *
import collections
SQ2=np.sqrt(2.)
Z=1.6448536269514722
def ratio(b,n):return float(b/n) if n>0 else np.nan
def quant(a):
 b=a[np.isfinite(a)]
 return dict(lo=np.quantile(b,.025) if len(b) else np.nan,hi=np.quantile(b,.975) if len(b) else np.nan,undefined=int(len(a)-len(b)))
def pct(a):
 n=int(np.isfinite(a).sum())
 return float(np.nansum(a)/n) if n else np.nan
def metrics(role):
 cases=filetable('results/'+role+'_cases.tsv')
 with np.load('results/'+role+'.npz',allow_pickle=False) as f:a={k:f[k] for k in f}
 assert list(a['methods'])==ALL and list(a['panels'])==PANELS and len(a['actual'])==len(cases)
 out=collections.defaultdict(list)
 for mask in sorted(set(r['mask'] for r in cases)):
  take=np.array([r['mask']==mask for r in cases])
  donors=np.repeat([r['donor'] for r in cases if r['mask']==mask],4)
  ds=sorted(set(donors));nd=len(ds);ix=[np.flatnonzero(donors==d) for d in ds]
  valid=np.repeat([int(r['empty_half'])==0 for r in cases if r['mask']==mask],4)
  spots=np.repeat([int(r['hidden']) for r in cases if r['mask']==mask],4)
  yy,aa,bb=(a[k][take].ravel() for k in ['actual','half1','half2'])
  panels=np.tile(PANELS,take.sum())
  k=len(yy);B=10000 if nd>=3 else 0
  draws=np.random.default_rng(seed(327014,role,mask)).integers(nd,size=(B,nd))
  for mode,names,prefix,base in [('primary',ALL,'','IDW'),('scale_sensitivity',COMPRESSED,'scaled_','BandMean')]:
   pairs={};matches={}
   for i,name in enumerate(names):
    p=dict(cohort=role,mask=mask,analysis=mode,method=name)
    m=a[prefix+'mu'][take,i].ravel();s=a[prefix+'sd'][take,i].ravel()
    assert np.isfinite([m,s]).all() and (s>0).all()
    u=np.sign(m);marg=.5;support=u*yy>=marg;opp=u*yy<=-marg
    strong=abs(yy)>=marg
    q=(abs(m)-marg)/s
    call=(q>=Z)&(m!=0)
    err=call&~support
    def counts(x):
     num=int(call[x].sum());bad=int(err[x].sum());op=int((call[x]&opp[x]).sum())
     assert bad==op+int((call[x]&~strong[x]).sum())
     return dict(eligible=len(x),calls=num,bad=bad,weak=bad-op,opposite=op,risk=ratio(bad,num),call_rate=num/len(x),bad_per_eligible=bad/len(x),signals=int(strong[x].sum()),detection=ratio(num-bad,int(strong[x].sum())),mae=np.mean(abs(m[x]-yy[x])),coverage=np.mean(abs(m[x]-yy[x])<=1.95996398454*s[x]),width=np.mean(3.919927969*s[x]),zero=int((m[x]==0).sum()))
    tabs=[]
    for d,x in zip(ds,ix):
     info=counts(x);tabs.append(info)
     out['donors'].append(dict(**p,donor=d,**info))
    for panel in PANELS:out['panels'].append(dict(**p,panel=panel,**counts(np.flatnonzero(panels==panel))))
    allc=counts(np.arange(k))
    num=np.array([t['calls'] for t in tabs]);bad=np.array([t['bad'] for t in tabs]);formed=num>0
    with np.errstate(invalid='ignore',divide='ignore'):
     boots=bad[draws].sum(1)/num[draws].sum(1)
     loo=(sum(bad)-bad)/(sum(num)-num)
    pairs[name]=(allc['risk'],boots,loo)
    thin=valid&call;ca=(u*aa>=marg);cb=(u*bb>=marg)
    rmse=np.sqrt(a['sse'][take,i].sum()/spots.sum()) if mode=='primary' and i<9 else np.nan
    out['summary'].append(dict(**p,**allc,donors=nd,called_donors=int(formed.sum()),macro_risk=pct(np.array([t['risk'] for t in tabs])),spot_rmse=rmse,thin_valid=thin.sum(),thin_changed=(thin&(ca!=cb)).sum(),both_support=(thin&ca&cb).sum(),neither_support=(thin&~ca&~cb).sum(),boot=B,**quant(boots)))
    for delta in [.25,1.]:
     c=((abs(m)-delta)/s>=Z)&(m!=0);e=c&(u*yy<delta)
     out['sensitivity'].append(dict(**p,margin=delta,calls=c.sum(),bad=e.sum(),risk=ratio(e.sum(),c.sum()),opposite=(c&(u*yy<=-delta)).sum()))
    if name=='Mean':continue
    conf=np.array([.5*math.erfc(-v/SQ2) for v in q])
    for rate,ranking in [(.05,'confidence'),(.1,'confidence'),(.2,'confidence'),(.1,'magnitude')]:
     rank=conf if ranking=='confidence' else abs(m)
     temp=[]
     for d,x in zip(ds,ix):
      quota=int(len(x)*rate);idx=x[m[x]!=0]
      pick=idx[np.argsort(-rank[idx],kind='stable')[:quota]]
      good=int(support[pick].sum());filled=len(pick);wrong=int(opp[pick].sum())
      temp.append([quota,filled,good,wrong])
      if rate==.1 and ranking=='confidence':
       out['matched_donors'].append(dict(**p,donor=d,quota=quota,filled=filled,unsupported=filled-good,unfilled=quota-filled,failure=ratio(quota-good,quota)))
     tab=np.array(temp);cnt,filled,good,wrong=tab.sum(0)
     with np.errstate(invalid='ignore',divide='ignore'):
      draws_t=tab[draws].sum(1);fr=1-draws_t[:,2]/draws_t[:,0]
     v=ratio(cnt-good,cnt)
     out['matched'].append(dict(**p,rate=rate,ranking=ranking,quota=cnt,filled=filled,unsupported=filled-good,opposite=wrong,unfilled=cnt-filled,risk_filled=ratio(filled-good,filled),failure=v,**quant(fr)))
     if rate==.1 and ranking=='confidence':matches[name]=(v,fr)
   for name,(v,b,loo) in pairs.items():
    ref='BandMean' if name in LM else base
    vr,br,lref=pairs[ref]
    out['paired'].append(dict(**dict(p,method=name),endpoint='threshold',reference=ref,difference=v-vr,**quant(b-br)))
    for d,val,valref in zip(ds,loo,lref):
     out['delete'].append(dict(**dict(p,method=name),omitted=d,risk=val,reference=ref,difference=val-valref))
    if name in matches:
     v,b=matches[name];vr,br=matches[ref]
     out['paired'].append(dict(**dict(p,method=name),endpoint='budget10',reference=ref,difference=v-vr,**quant(b-br)))
 for n,tab in out.items():save('results/'+role+'_'+n+'.tsv',tab)
 print(role,len(cases),len(ALL),len(out['summary']),flush=True)
if __name__=='__main__':
 for r in sys.argv[1:]:metrics(r)
