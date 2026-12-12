"""Count measurement addresses touched by the actual masks, once within each fit and role."""
from lockdata import *
from expand import paths
def summarize(which):
 old=which=='original'
 root=Path('design') if old else Path('expanded/design')
 manifest=filetable(root/'split.tsv')
 chosen={r['donor']:r for r in manifest if r['role'] in ('train','tune','cal')}
 ms={}
 for m in filetable(root/'masks.tsv'):
  if m['donor'] in chosen:ms.setdefault(m['section'],[]).append(m)
 data=[]
 for source,p in paths.items():
  if old and source!='core':continue
  for sec,d,rc,z in whole(p):
   if d not in chosen:continue
   role=chosen[d]['role']
   if not old:assert chosen[d]['source']==source
   store=np.zeros((len(rc),4),bool);n=0;nt=0
   for m in ms.get(sec,[]):
    if role=='tune' and m['mask']!='interior':continue
    c=int(m['center'])
    u,v=indices(rc,c,m['mask'],int(m['radius']),int(m['seed']))
    store[u,0]=True;store[v,1]=True
    store[u[rc[u,1]!=rc[c,1]],2]=True
    if role=='train':store[u,3]=True
    n+=1;nt+=len(u)
   data.append(dict(fit=which,source=source,role=role,donor=d,section=sec,eligible=len(rc),active_holes=n,targets_repeated=nt,distinct_targets=store[:,0].sum(),distinct_visible=store[:,1].sum(),distinct_union=store[:,1:].any(1).sum()))
 return data
if __name__=='__main__':
 tab=summarize('original')+summarize('expanded');save('audit/used_sections.tsv',tab)
 rows=[]
 for fit,role in product(['original','expanded'],['train','tune','cal']):
  x=[r for r in tab if r['role']==role and r['fit']==fit]
  r=dict(fit=fit,role=role,keys=len(set(r['donor'] for r in x)),active_keys=len(set(r['donor'] for r in x if r['active_holes'])),sections=len(x),**{k:sum(r[k] for r in x) for k in ('eligible','active_holes','targets_repeated','distinct_targets','distinct_visible','distinct_union')})
  rows.append(r)
 save('audit/used.tsv',rows)
