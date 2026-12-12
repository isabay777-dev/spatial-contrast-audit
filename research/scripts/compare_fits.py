"""Paired donor comparison of original and expanded fits with exactly identical test cases."""
from geometry import *
from pathlib import Path
def stats(val):
 out=val[np.isfinite(val)]
 return dict(lo=np.quantile(out,.025) if len(out)>0 else np.nan,hi=np.quantile(out,.975) if len(out)>0 else np.nan,undefined=len(val)-len(out))
def compare(role):
 a=role;b='Big'+role
 assert Path('results/'+a+'_cases.tsv').read_text()==Path('results/'+b+'_cases.tsv').read_text().replace(b+'\t',a+'\t')
 with np.load('results/'+a+'.npz') as x,np.load('results/'+b+'.npz') as y:
  for k in ['actual','half1','half2','band_mean','methods','panels']:assert np.array_equal(x[k],y[k])
  for key in ['Mean','Neighbors','Huber','Spline','BandMean','Qwen','DeepSeek','LFM','Ministral','Gemma','Plane','Harmonic']:
   j=list(x['methods']).index(key)
   assert np.array_equal(x['mu'][:,j,:],y['mu'][:,j,:])
 rows=[]
 for suffix in ['donors','matched_donors']:
  recs=[filetable('results/'+n+'_'+suffix+'.tsv') for n in (a,b)]
  ids=sorted({r['donor'] for r in recs[0]});n=len(ids)
  assert n==45 and set(ids)=={r['donor'] for r in recs[1]}
  boot=np.random.default_rng(seed(327018,role)).integers(0,n,size=(10000,n))
  keys=sorted(set((r['analysis'],r['method']) for r in recs[0]))
  for analysis,m in keys:
   for metric in (['risk','coverage','call_rate','mae','bad_rate'] if suffix=='donors' else ['failure10']):
    deltas=[]
    for z in recs:
     lookup={r['donor']:r for r in z if r['analysis']==analysis and r['method']==m}
     def vals(r):
      if metric=='failure10':return [int(r['unsupported'])+int(r['unfilled']),int(r['quota'])]
      if metric=='risk':return [int(r['bad']),int(r['calls'])]
      if metric=='call_rate':return [int(r['calls']),int(r['eligible'])]
      if metric=='bad_rate':return [int(r['bad']),int(r['eligible'])]
      return [float(r[metric])*int(r['eligible']),int(r['eligible'])]
     t=np.array([vals(lookup[d]) for d in ids])
     u=t[boot].sum(1)
     with np.errstate(divide='ignore',invalid='ignore'):
      deltas.append((t[:,0].sum()/t[:,1].sum(),u[:,0]/u[:,1]))
    rows.append(dict(cohort=role,analysis=analysis,method=m,endpoint=metric,original=deltas[0][0],expanded=deltas[1][0],difference=deltas[1][0]-deltas[0][0],**stats(deltas[1][1]-deltas[0][1])))
 save('results/'+role+'_fit_comparison.tsv',rows)
 print(role,'paired endpoints',len(rows))
if __name__=='__main__':
 for key in sys.argv[1:]:compare(key)
