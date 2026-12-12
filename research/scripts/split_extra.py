"""Standard region panels from verified grouped input, no filtering by measurements or performance."""
from lockdata import *
def split(p):
 r={x['section']:x for x in filetable('audit/brain_eligibility.tsv') if x['status']=='candidate'}
 groups={}
 with open(p) as f:
  header=next(f)
  for line in f:
   s,d,t=line.split('\t',2)
   region,gsm=s.split('_',1)
   if gsm not in r:
    assert region=='MTG'
    continue
   assert region==r[gsm]['region'] and d==r[gsm]['donor']
   groups.setdefault(region,{}).setdefault(s,[]).append(line)
 for name,sections in groups.items():
  assert len(sections)==sum(a['region']==name for a in r.values())
  with open('derived/'+name+'.tsv','w') as f:
   f.write(header)
   for section,rows in sorted(sections.items()):f.writelines(rows)
  print(name,len(sections))
if __name__=='__main__':split(sys.argv[1])
