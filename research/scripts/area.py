"""Prespecified BA44/45 and BA46 descriptive strata. Same subjects can contribute to both."""
from geometry import *
def assess(role):
 lookup={r['section']:r for r in filetable('audit/atlas_donor_keys.tsv')}
 meta=filetable('results/'+role+'_cases.tsv')
 with np.load('results/'+role+'.npz') as f:a=dict(f)
 rows=[]
 for region in ['BA44','BA46']:
  idx=[i for i,m in enumerate(meta) if lookup[m['section']]['area']==region]
  donor=np.array([meta[i]['donor'] for i in idx]);ds=sorted(set(donor))
  blocks=len(set(lookup[meta[i]['section']]['block'] for i in idx))
  for j,k in enumerate(a['methods']):
   m=a['mu'][idx,j];s=a['sd'][idx,j];y=a['actual'][idx]
   call=abs(m)>=.5+1.6448536269514722*s
   bad=call&(np.sign(m)*y<.5)
   opp=call&(np.sign(m)*y<=-.5)
   rows.append(dict(cohort=role,area=region,method=k,donors=len(ds),blocks=blocks,eligible=call.size,calls=call.sum(),bad=bad.sum(),opposite=opp.sum(),risk=bad.sum()/call.sum() if call.any() else np.nan,coverage=np.mean(abs(m-y)<=1.95996398454*s),mae=np.mean(abs(m-y))))
 save('results/'+role+'_area.tsv',rows)
if __name__=='__main__':
 for role in sys.argv[1:]:assess(role)
