"""Check the aggregate release and run the small example without clinical records."""
import csv
import hashlib
import math
from pathlib import Path
from demo import experiment as e

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / 'evidence'


def read(name):
    with (EVIDENCE / (name + '.tsv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def check():
    if not __debug__:
        raise RuntimeError("Use Python without -O so that checks run.")
    for line in (EVIDENCE / 'SHA256SUMS').read_text().splitlines():
        sha, path = line.split('  ', 1)
        assert Path(path).name == path and not path.startswith('.')
        assert hashlib.sha256((EVIDENCE / path).read_bytes()).hexdigest() == sha
    assert (len(e.GRID), len(e.HIDDEN), len(e.VISIBLE)) == (217, 61, 126)
    assert set(e.HIDDEN).isdisjoint(e.VISIBLE)
    assert abs(sum(e.WEIGHT.values())) < 1e-12
    assert all(e.radius(p) >= 6 for p in e.VISIBLE)
    fields = [e.sample(z) for z in ('step', 'flat', 'reverse')]
    for method in ('Patch', 'IDW'):
        outputs = [e.predict({x:f[x] for x in e.VISIBLE}, method) for f in fields]
        assert outputs[0] == outputs[1] == outputs[2]
        _, mu, sd = outputs[0]
        actual = [e.contrast({x:e.score(f[x]) for x in e.HIDDEN}) for f in fields]
        assert [e.decision(mu,sd,y)[1] for y in actual] == ['supported','weak','opposite']
        assert e.decision(mu, 10*sd, 6)[1] == 'abstain'
        try:
            e.predict(fields[0], method)
            raise AssertionError('Target data leaked into inputs')
        except ValueError:
            pass
    table = {r['method']:r for r in read('atlas_comparison') if r['fit']=='BigAtlas'}
    assert len(table)==17
    pair, = [r for r in read('stability') if r['first']=='BigAtlas.Patch' and r['second']=='BigAtlas.IDW']
    outcome = {}
    for method in ('Patch','IDW'):
        r=table[method]
        subsets=[s for s in read('intersection') if s['first']==pair['first'] and s['second']==pair['second']
                 and s['method']=='BigAtlas.'+method and s['panel']=='all']
        assert len(subsets)==2
        assert sum(int(x['slots']) for x in subsets)==int(r['slots'])==1459
        assert sum(int(x['failures']) for x in subsets)==int(r['failed_slots'])
        assert int(r['eligible'])==14772 and int(r['donors'])==45
        outcome[method] = int(r['failed_slots'])/int(r['slots'])
    diff = 100*(outcome['Patch']-outcome['IDW'])
    assert math.isclose(diff,float(pair['pooled_pp']))
    assert int(pair['shared'])==1386
    assert all(float(r['max_abs']) < .5 for r in read('control_responses'))
    print(f"\nHeld-out test   {len(table)} methods   45 donor keys   14,772 contrasts")
    print("Equal decision budgets  |  unsupported / 1,459")
    for k in ('IDW','Patch','BandMean','Ministral'):
        print(f"{k:12} {table[k]['failed_slots']:>4}  {float(table[k]['failure']):.1%}")
    print(f"Patch minus IDW   {diff:+.2f} percentage points, paired 95% interval "
          f"[{float(pair['pooled_lo_pp']):+.2f}, {float(pair['pooled_hi_pp']):+.2f}]")
    print("Checks passed. Intervals are read from the paired donor analysis.")


if __name__=='__main__':
    e.run()
    check()
