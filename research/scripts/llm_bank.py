"""Evaluate five local GGUFs on the same data-independent synthetic input alphabet."""
from pathlib import Path
import csv,itertools,hashlib,subprocess,time,datetime,sys,math,resource,os
def digest(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for chunk in iter(lambda:f.read(4<<20),b''):h.update(chunk)
 return h.hexdigest()
def prep():
 with open('design/prompts.txt','w') as f:
  for a,b,c in itertools.product(range(-2,3),repeat=3):
   print(f'Estimate a missing disk right-minus-left difference from nearby right-minus-left differences in three horizontal bands. Use the same units. Above={a:+d}, middle={b:+d}, below={c:+d}. Pick A=-2 B=-1 C=0 D=+1 E=+2. Answer=[',file=f)
def run():
 os.environ['TMPDIR']=str(Path('logs').resolve())
 for r in csv.DictReader(open('design/weights.tsv'),delimiter='\t'):
  m=r['model'];p=Path(r['path']);assert p.stat().st_size==int(r['bytes'])
  dest=Path('models')/(m+'.tsv')
  if dest.exists():continue
  t=time.monotonic();h=digest(p)
  print(datetime.datetime.now().astimezone().isoformat(),m,h,'started',flush=True)
  with open(f'logs/{m}.stderr','w') as err, open(str(dest)+'.part','w') as out, open('design/prompts.txt') as inp:
   proc=subprocess.Popen(['models/choices',str(p),'99'],stdin=inp,stdout=out,stderr=err)
   print('pid',proc.pid,flush=True);rc=proc.wait()
  print(datetime.datetime.now().astimezone().isoformat(),m,rc,'seconds',time.monotonic()-t,flush=True)
  if rc:continue
  rows=list(csv.DictReader(open(str(dest)+'.part'),delimiter='\t'))
  assert len(rows)==125 and all(int(r['id'])==i and all(math.isfinite(float(r[k])) for k in 'ABCDE') for i,r in enumerate(rows))
  Path(str(dest)+'.part').rename(dest)
  with open('audit/weights_verified.tsv','a') as f:print(m,h,digest(dest),sum(int(r['tokens']) for r in rows),round(time.monotonic()-t,2),resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,sep='\t',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['prep']:prep()
 elif sys.argv[1:]==['run']:run()
