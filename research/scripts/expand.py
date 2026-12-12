"""Fit all eligible predictors with enlarged donor-separated development. Evaluate only sealed GSE313918."""
import additions as plus, ref, score as engine
from additions import *
from lockdata import whole,verify,seal,sha
import re
root=Path.cwd()
paths={'core':'../derived/core.tsv','HAB':'data/brain/HAB.tsv','ITC':'data/brain/AD.tsv',**{k:'derived/'+k+'.tsv' for k in ['LBD','ERC','Front','MS','HYP','LC']}}
roles={'ERC':'train','LBD':'train','LC':'tune','HYP':'tune','HAB':'tune','ITC':'cal','MS':'cal','Front':'cal'}
def canon(d):
 return 'Br'+str(int(d[2:])) if re.fullmatch('Br[0-9]+',d) else d
def prepare():
 for code in ['fit','fitted','score']:verify('design/'+code+'.sha256')
 Path('expanded/design/panel.tsv').write_bytes(Path('design/panel.tsv').read_bytes())
 assert sha('expanded/design/panel.tsv')==sha('design/panel.tsv')
 splits={r['donor']:r['role'] for r in filetable('design/split.tsv')}
 blocked={canon(d) for d,k in splits.items() if k in ('test','pilot')}|{canon(r['donor']) for r in filetable('design/external_eligibility.tsv') if r['status']=='transfer'}
 prohibited={canon(r['donor']) for r in filetable('audit/atlas_donor_keys.tsv')}
 seen={};finger=set();allrows=[];sections=[];uni=set()
 coremasks={}
 for m in filetable('design/masks.tsv'):coremasks.setdefault(m['section'],[]).append(m)
 for source,p in paths.items():
  for s,d,rc,z in whole(p):
   if source=='core' and splits[d] in ['test','pilot']:continue
   role=splits[d] if source=='core' else roles[source]
   key=canon(d)
   assert key not in blocked|prohibited and seen.setdefault(key,(source,d,role))==(source,d,role)
   ph=hashlib.sha256(np.c_[rc,z].astype('<i8').tobytes()).hexdigest()
   assert ph not in finger and s not in uni;finger.add(ph);uni.add(s)
   q=coremasks[s] if source=='core' else build(s,d,rc)
   allrows+=q
   sections.append(dict(source=source,role=role,donor=d,section=s,spots=len(rc),holes=len(q),primary=sum(m['mask']=='interior' for m in q),profile_sha256=ph))
  log([source,len(seen),len(allrows)])
 save('expanded/design/split.tsv',[dict(source=x,donor=d,role=r) for x,d,r in sorted(seen.values())])
 save('expanded/design/masks.tsv',allrows)
 save('expanded/design/sections.tsv',sections)
 seal('expanded/design/locked.sha256',['expanded/PROTOCOL.md','scripts/expand.py','scripts/split_extra.py','expanded/design/panel.tsv','expanded/design/split.tsv','expanded/design/masks.tsv','expanded/design/sections.tsv','design/score.sha256','design/fit.sha256','audit/atlas_donor_keys.tsv',*paths.values()])
def development(accept):
 meta=filetable('design/sections.tsv');q={}
 for r in filetable('design/masks.tsv'):q.setdefault(r['section'],[]).append(r)
 active={r['section']:r for r in meta if r['role'] in accept}
 for src in sorted({r['source'] for r in active.values()}):
  for s,d,rc,z in whole(root/paths[src]):
   if s not in active:continue
   for m in q.get(s,[]):
    r,c=int(m['radius']),int(m['center']);mask=m['mask']
    u,v=indices(rc,c,mask,r,int(m['seed']))
    assert m['donor']==d and m['sha256']==hashlib.sha256(np.r_[u,-1,v].astype('<i4').tobytes()).hexdigest()
    g=np.flatnonzero(hd(rc-rc[c])==r+1) if mask!='random' else np.empty(0,int)
    t=setup(inputs(rc,z,u,v,g,c))
    alt=z.copy();alt[np.r_[u,g]]=0;alt[np.r_[u,g],0]=1
    twin=setup(inputs(rc,alt,u,v,g,c))
    assert all(np.array_equal(t[k],twin[k]) for k in t)
    yield dict(role=active[s]['role'],donor=d,section=s,mask=mask,center=c),t,twin,z[u]
def train_large():
 for code in ['fit','score']:verify('design/'+code+'.sha256')
 verify('expanded/design/locked.sha256')
 os.chdir('expanded')
 ref.records=development;plus.records=development
 ref.train();plus.fit_new()
 os.chdir(root)
 seal('expanded/design/fitted.sha256',['expanded/results/'+k for k in ['checkpoint.json','additional.json','tuning.tsv']])
def test_large(role):
 assert role in ('Atlas','Sweep')
 for file in ['fit','fitted','score']:verify('design/'+file+'.sha256')
 for k in ['locked','fitted']:verify('expanded/design/'+k+'.sha256')
 testids={r['donor'] for r in filetable('design/'+role+'_sections.tsv')}
 assert testids=={r['donor'] for r in filetable('audit/atlas_donor_keys.tsv')}
 assert not testids.intersection(r['donor'] for r in filetable('expanded/design/split.tsv'))
 newrole='Big'+role
 for label in ['masks','sections']:
  f=Path('design/'+role+'_'+label+'.tsv');Path('design/'+newrole+'_'+label+'.tsv').write_bytes(f.read_bytes())
 # Preserve exact source and mask hashes. Also seal copies under the alias.
 verify('design/'+role+'.sha256')
 seal('design/'+newrole+'.sha256',[filetable('design/'+role+'_sections.tsv')[0]['source'],'design/'+newrole+'_sections.tsv','design/'+newrole+'_masks.tsv','expanded/design/fitted.sha256'])
 fit=[json.loads(Path('expanded/results/'+k+'.json').read_text()) for k in ['checkpoint','additional']]
 # Reuse original thinning seed for the same outcome in each paired fit.
 def paired_seed(key,*tokens):
  assert key==327016 and tokens[0]==newrole
  return seed(key,role,*tokens[1:])
 engine.seed=paired_seed
 try:engine.evaluate(newrole,*fit)
 finally:engine.seed=seed
 assert Path('results/'+newrole+'_cases.tsv').read_text().replace(newrole+'\t',role+'\t')==Path('results/'+role+'_cases.tsv').read_text()
if __name__=='__main__':
 for task in sys.argv[1:]:
  if task=='prepare':prepare()
  elif task=='fit':train_large()
  else:test_large(task)
