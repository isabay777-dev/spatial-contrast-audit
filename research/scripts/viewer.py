"""Offline, aggregate-only results viewer. All values come from audited score tables."""
import csv,json,math
from pathlib import Path
def read(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
names={'BigAtlas':'Prefrontal cortex · expanded fit','Atlas':'Prefrontal cortex · original fit','DenseAtlas':'Prefrontal cortex · higher training density','Sweep':'One section per person · original fit','BigSweep':'One section per person · expanded fit','test':'Original DLPFC test','transfer':'GSE307403 · original transfer','pilot':'HumanPilot','LBD':'Temporal cortex · GSE293896','Front':'Frontal cortex · GSE263034','HAB':'Habenula','ITC':'Inferior temporal cortex','ERC':'Entorhinal cortex','HYP':'Hypothalamus','LC':'Locus coeruleus','MS':'Multiple sclerosis · brain','HD10x':'10x brain tumor · 100 µm pitch','SQ10x':'10x brain tumor · 8 µm squares','MTG':'Middle temporal gyrus'}
def to_num(v):
 try:
  x=float(v);return x if math.isfinite(x) else None
 except ValueError:return v
def page():
 tables={}
 order=[p.name.split('_check.')[0] for p in Path('audit').glob('*_check.json') if not p.name.startswith('.')]
 for role in list(names)+sorted(set(order)-set(names)):
  if role not in order:continue
  assert json.loads(Path('audit/'+role+'_check.json').read_text())['verdict']=='PASS'
  raw=read('results/'+role+'_summary.tsv');matches=read('results/'+role+'_matched.tsv')
  cases=read('results/'+role+'_cases.tsv')
  counts={'holes':sum(r['mask']=='interior' for r in cases),'sections':len(set(r['section'] for r in cases if r['mask']=='interior'))}
  rows=[]
  for r in raw:
   if r['mask']!='interior':continue
   row={k:to_num(v) for k,v in r.items()}
   row['rank']={v['rate']:{k:to_num(x) for k,x in v.items()} for v in matches if v['mask']=='interior' and v['method']==r['method'] and v['analysis']==r['analysis'] and v['ranking']=='confidence'}
   rows.append(row)
  if rows:tables[role]={'label':names.get(role,role),'rows':rows,**counts}
 html=Path('scripts/viewer.html').read_text()
 assert 'DATA_OBJECT' in html
 Path('Comparison.html').write_text(html.replace('DATA_OBJECT',json.dumps(tables,allow_nan=False,ensure_ascii=False,separators=(',',':'))))
 print('Built offline viewer',len(tables),'audited strata')
if __name__=='__main__':page()
