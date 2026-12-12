"""Compact, aggregate tables for local inspection. Never joins independent source series."""
from geometry import *
from pathlib import Path
def pr(x):
 if x=='NA':return '—'
 p=float(x);return '—' if not np.isfinite(p) else f'{100*p:.1f}%'
def loadtab(role,name):
 return [r for r in filetable(f'results/{role}_{name}.tsv') if r['mask']=='interior' and r['analysis']=='primary']
def tab(role):
 m={r['method']:r for r in loadtab(role,'matched') if r['ranking']=='confidence' and r['rate']=='0.1'}
 for r in loadtab(role,'summary'):
  k=r['method'];v=m.get(k)
  yield dict(fit=role,method=k,donors=r['donors'],eligible=r['eligible'],calls=r['calls'],donors_with_calls=r['called_donors'],unsupported=r['bad'],opposite=r['opposite'],risk=r['risk'],risk_lo=r['lo'],risk_hi=r['hi'],undefined=r['undefined'],coverage=r['coverage'],MAE=r['mae'],width=r['width'],slots=v['quota'] if v else 'NA',unfilled=v['unfilled'] if v else 'NA',failed_slots=int(v['unsupported'])+int(v['unfilled']) if v else 'NA',failure=v['failure'] if v else 'NA',failure_lo=v['lo'] if v else 'NA',failure_hi=v['hi'] if v else 'NA')
if __name__=='__main__':
 out=[];allrows=[]
 for role,title in [('BigAtlas','Expanded development'),('Atlas','Original development'),('DenseAtlas','Higher-density training sensitivity'),('BigSweep','Expanded development, one section per donor'),('Sweep','Original development, one section per donor')]:
  if not Path('results/'+role+'_summary.tsv').exists():continue
  rows=list(tab(role));assert len(rows)==17
  allrows+=rows;n=rows[0]['eligible'];budget=rows[1]['slots']
  out.extend(['## '+title,'',f'Each method received {int(n):,} panel contrasts. The ranking budget was {int(budget):,} slots after per-donor rounding.','', '| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |','|---|---:|---:|---:|---:|---:|---:|---:|---:|'])
  for r in rows:
   out.append('| '+' | '.join(map(str,[r['method'],r['calls'],r['unsupported'],r['opposite'],pr(r['risk']),pr(r['coverage']),f"{float(r['MAE']):.3f}",r['failed_slots'],pr(r['failure'])]))+' |')
  out+=['']
 Path('TABLES.md').write_text('# Primary-mask comparison by fit\n\nThese are overlapping views of the same 45 people as identified by the source. Do not add the rows as independent evidence. Calls use the one-sided 95% rule. Risk is undefined with zero calls. The last two columns use a separate ranking budget, where a missing direction costs a slot. The visible mean cannot predict a direction. See [numeric tables](results/atlas_comparison.tsv) for paired denominators and uncertainty and [the method notes](METHODS.md) for limitations.\n\n'+'\n'.join(out)+'\n')
 save('results/atlas_comparison.tsv',allrows)
