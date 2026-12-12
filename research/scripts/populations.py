"""Non-additive analysis variants are excluded. Check all count/coordinate fingerprints and public donor keys across releases."""
from lockdata import *
import collections, re
def key(s):
 return 'Br'+str(int(s[2:])) if re.fullmatch('Br[0-9]+',s) else s
def scan(primary):
 old={'Core':'../derived/core.tsv','Pilot':'../data/external/pilot.tsv','Transfer':'../data/external/transfer.tsv'}
 roles={'HAB':'tune','ITC':'cal','LBD':'train','MS':'cal','ERC':'train','HYP':'tune','LC':'tune','MTG':'outside','Front':'cal',primary:'test'}
 core={r['donor']:r['role'] for r in filetable('design/split.tsv')}
 seen={};sids=set();hashes=set();rows=[];totals=collections.Counter()
 for name in [*old,*roles]:
  if name in old:src=old[name]
  else:src=filetable('design/'+name+'_sections.tsv')[0]['source']
  sha_input=sha(src)
  for s,d,coords,z in whole(src):
   token=key(d)
   assert s not in sids and seen.setdefault(token,name)==name,(s,d,name)
   sids.add(s)
   h=hashlib.sha256(np.c_[coords,z].astype('<i8').tobytes()).hexdigest()
   assert h not in hashes,(s,d)
   hashes.add(h)
   role=roles.get(name,'outside')
   if name=='Core' and core[d] in ['train','cal','tune']:role=core[d]
   rows.append(dict(source=name,section=s,donor=d,spots=len(z),role_expanded=role,file=src,source_bytes=Path(src).stat().st_size,source_sha256=sha_input,profile_sha256=h))
 out=[]
 for name in [*old,*roles,'v1','additional','all_standard','train','tune','cal','development','test']:
  def keep(r):
   z=r['source'];g=r['role_expanded']
   if name=='v1':return z in old
   if name=='additional':return z in roles
   if name=='all_standard':return True
   if name=='development':return g in ('train','tune','cal')
   return z==name or g==name
  a=[r for r in rows if keep(r)]
  keys=len(set(key(r['donor']) for r in a));n=sum(r['spots'] for r in a)
  out.append(dict(group=name,keys=keys,sections=len(a),spots=n))
  if name=='v1':assert (keys,len(a),n)==(71,100,423810)
  if name=='train':assert (keys,n)==(39,247227)
  if name=='development':assert (keys,n)==(96,592641)
 print(*out[-8:],sep='\n')
 save('audit/standard_sources.tsv',rows)
 save('audit/counts.tsv',out)
if __name__=='__main__':scan(sys.argv[1])
