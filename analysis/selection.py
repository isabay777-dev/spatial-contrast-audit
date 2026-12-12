"""Exploratory analysis of identical versus method-specific choices on frozen v2.
Only aggregate quantities leave memory. Usage: python3 -B selection.py /path/to/v2
Requires NumPy and Python 3.10+. Specify a fresh external directory with --output.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import itertools
import math
import numpy as np

ROLES = ('Atlas', 'BigAtlas', 'DenseAtlas')
METHODS = ('Patch', 'IDW')
COMPARISONS = (
    ('BigAtlas.Patch', 'BigAtlas.IDW'),
    ('Atlas.Patch', 'Atlas.IDW'),
    ('DenseAtlas.Patch', 'DenseAtlas.IDW'),
    ('BigAtlas.Patch', 'Atlas.Patch'),
    ('BigAtlas.IDW', 'Atlas.IDW'),
)
PANEL = ('myelin','synaptic','astroglial','GABA_related')

def table(path):
    with path.open(encoding='utf8') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def save(path, rows):
    with path.open('w', encoding='utf8', newline='') as f:
        w=csv.DictWriter(f, delimiter='\t', fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def choose(indices, confidence, mean, k):
    """Stable case order. Audit ties that cross the cut point."""
    pool=[i for i in indices if mean[i] != 0]
    pool.sort(key=lambda i:-confidence[i])
    assert len(pool)>=k
    tie=0<k<len(pool) and confidence[pool[k-1]]==confidence[pool[k]]
    return np.asarray(pool[:k], int), int(tie)

def categories(y, mean):
    """Codes in order supported, weak and opposite. No zero-mean forecasts selected."""
    aligned=np.sign(mean)*y
    return np.where(aligned>=.5,0,np.where(aligned<=-.5,2,1))

def tally(code, mask):
    good, weak, opposite=np.bincount(code[mask],minlength=3)
    return dict(slots=int(good+weak+opposite), supported=int(good), weak=int(weak),
                opposite=int(opposite), failures=int(weak+opposite))

def expect(actual, reference):
    assert np.isclose(actual,float(reference),atol=1e-12,rtol=0), (actual,reference)

def run(root,dest):
    if not __debug__:raise RuntimeError('Run without -O so checks are active.')
    root=root.resolve()
    dest=dest.resolve()
    if dest.is_relative_to(root):raise ValueError('Use a separate output folder outside the sealed source.')
    manifest=Path(__file__).resolve().parents[1]/'research/expected.sha256'
    entries=[line.split('  ',1) for line in manifest.read_text().splitlines()]
    hashes={path[3:]:digest for digest,path in entries if path.startswith('v2/')}
    if dest.exists():raise ValueError('Choose a new output directory.')
    checked={}
    def source(name):
        fn='results/'+name
        p=root/fn
        sig=hashlib.sha256(p.read_bytes()).hexdigest()
        assert hashes[fn]==sig, 'Source hash differs from replay manifest.'
        checked[name]=sig
        return p
    def reference(r,suffix):
        return [row for row in table(source(r+'_'+suffix+'.tsv')) if row['analysis']=='primary' and row['mask']=='interior']
    panelrows=[];sets=[];objects={};checks=0
    for role in ROLES:
        cases=table(source(role+'_cases.tsv'))
        identity=[(r['donor'],r['section'],r['mask'],r['center']) for r in cases]
        assert len(set(identity))==len(cases)==3693
        assert all(r['mask']=='interior' and r['role']==role for r in cases)
        with np.load(source(role+'.npz'),allow_pickle=False) as data:
            assert tuple(data['panels'])==PANEL
            if role=='Atlas':
                original=identity
                y=data['actual'].ravel()
                donor=np.repeat([r['donor'] for r in cases],4)
                groups={k:np.flatnonzero(donor==k) for k in np.unique(donor)}
                assert len(groups)==45 and np.isfinite(y).all() and len(y)==14772
                quotas=np.array([len(ids)//10 for ids in groups.values()], int)
                assert quotas.sum()==1459
                panel=np.arange(len(y))%4
            else:
                assert identity==original and np.array_equal(y,data['actual'].ravel())
            matched=reference(role,'matched')
            donors=reference(role,'matched_donors')
            stats=reference(role,'panels')
            for method in METHODS:
                name=role+'.'+method
                j=list(data['methods']).index(method)
                m=data['mu'][:,j,:].ravel();sd=data['sd'][:,j,:].ravel()
                assert np.isfinite(m).all() and np.isfinite(sd).all() and min(sd)>0
                z=(np.abs(m)-.5)/sd
                prob=np.asarray([math.erfc(-w/math.sqrt(2))*.5 for w in z])
                code=categories(y,m)
                picked=np.zeros(len(y),bool);ties=0
                allotments=[]; rankings=[]; losses=[]
                bydonor={row['donor']:row for row in donors if row['method']==method}
                for (key,ids),k in zip(groups.items(),quotas):
                    top,cross=choose(ids,prob,m,k)
                    assert np.array_equal(choose(ids,z,m,k)[0],top)
                    picked[top]=True;ties+=cross
                    loss=int((code[top]>0).sum());losses.append(loss)
                    row=bydonor[key]
                    assert (int(row['quota']),int(row['filled']),int(row['unsupported']),int(row['unfilled']))==(k,k,loss,0)
                    expect(loss/k,row['failure']);checks+=1
                    allocation=np.bincount(panel[top],minlength=4)
                    allotments.append(allocation)
                    order=[]
                    for t in range(4):
                        pids=ids[panel[ids]==t]
                        ranked,_=choose(pids,prob,m,int((m[pids]!=0).sum()))
                        assert np.array_equal(ranked[:allocation[t]],top[panel[top]==t])
                        order.append(ranked)
                    rankings.append(order)
                counts=tally(code,picked)
                row,=[r for r in matched if r['method']==method and r['rate']=='0.1' and r['ranking']=='confidence']
                for left,right in [('slots','quota'),('slots','filled'),('opposite','opposite'),('failures','unsupported')]:
                    assert counts[left]==int(row[right])
                expect(counts['failures']/counts['slots'],row['failure'])
                for t,label in enumerate(PANEL):
                    ix=panel==t
                    row,=[r for r in stats if r['method']==method and r['panel']==label]
                    signals=int((abs(y[ix])>=.5).sum())
                    calls=ix&(prob>=.95)&(m!=0)
                    assert np.array_equal(calls,ix&(z>=1.6448536269514722)&(m!=0))
                    assert (int(row['eligible']),int(row['signals']),int(row['calls']))==(ix.sum(),signals,calls.sum())
                    assert (int(row['bad']),int(row['opposite']))==((code[calls]!=0).sum(),(code[calls]==2).sum())
                    panelrows.append(dict(fit=role,method=method,panel=label,eligible=ix.sum(),signals=signals,
                                          calls95=calls.sum(),**tally(code,picked&ix)))
                objects[name]=dict(choices=picked,mean=m,code=code,probs=prob,k=allotments,
                                   orders=rankings,loss=np.array(losses),ties=ties)
    assert np.array_equal(objects['BigAtlas.IDW']['mean'],objects['Atlas.IDW']['mean'])
    assert np.array_equal(objects['BigAtlas.IDW']['choices'],objects['DenseAtlas.IDW']['choices'])
    # A fixed positive scale multiplier per panel preserves its within-donor order.
    for order1,order2 in zip(objects['Atlas.IDW']['orders'],objects['BigAtlas.IDW']['orders']):
        for i,j in zip(order1,order2):
            assert np.array_equal(i,j)
    assert checks==270
    changes=table(source('Atlas_fit_comparison.tsv'))
    stability=[]; balanced=[]
    for left,right in COMPARISONS:
        a,b=objects[left],objects[right];x=a['choices'];w=b['choices']
        shared=x&w; neither=~(x|w)
        diffs=np.sign(a['mean'])!=np.sign(b['mean'])
        for label,select in [('all',np.ones(len(y),bool))]+[(s,panel==i) for i,s in enumerate(PANEL)]:
            for side,rule in [(left,a),(right,b)]:
                for where,restrict in [('shared',shared),('exclusive',rule['choices']&~shared)]:
                    z=select&restrict
                    sets.append(dict(first=left,second=right,panel=label,method=side,choice=where,**tally(rule['code'],z)))
        delta=a['loss']-b['loss'];n=int(quotas.sum())
        loo=(delta.sum()-delta)/(n-quotas);diff=delta.sum()/n
        if left.split('.')[0]==right.split('.')[0]:
            ref,=[r for r in reference(left.split('.')[0],'paired') if r['method']=='Patch' and r['reference']=='IDW' and r['endpoint']=='budget10']
        else:
            ref,=[r for r in changes if r['method']==left.split('.')[1] and r['analysis']=='primary' and r['endpoint']=='failure10']
        expect(diff,ref['difference'])
        # Repeat the frozen re-sampling scheme independently from the donor totals.
        seedparts=['327014',left.split('.')[0],'interior'] if left.split('.')[0]==right.split('.')[0] else ['327018','Atlas']
        seed=int(hashlib.sha256('|'.join(seedparts).encode()).hexdigest()[:8],16)
        sample=np.random.default_rng(seed).integers(len(groups),size=(10000,len(groups)))
        boot=delta[sample].sum(1)/quotas[sample].sum(1)
        low,high=np.quantile(boot,[.025,.975])
        expect(low,ref['lo']);expect(high,ref['hi'])
        d_macro=delta/quotas
        ml,mh=np.quantile(d_macro[sample].mean(1),[.025,.975])
        pair=dict(first=left,second=right)
        stability.append(dict(**pair,slots_each=n,shared=shared.sum(),shared_sign_changes=(shared&diffs).sum(),
                       exclusive_each=n-shared.sum(),neither=neither.sum(),first_cutoff_ties=a['ties'],second_cutoff_ties=b['ties'],
                       fewer=(delta<0).sum(),equal=(delta==0).sum(),more=(delta>0).sum(),
                       different_allocations=sum(not np.array_equal(l,r) for l,r in zip(a['k'],b['k'])),
                       pooled_pp=diff*100,pooled_lo_pp=low*100,pooled_hi_pp=high*100,
                       macro_pp=d_macro.mean()*100,macro_lo_pp=ml*100,macro_hi_pp=mh*100,
                       delete_min_pp=loo.min()*100,delete_max_pp=loo.max()*100))
        # Hold donor counts fixed across both methods. Swap allocation rules. Under the equal-panel policy
        # enumerate all uniform remainder subsets per donor, without using any forecast or measurement.
        for policy in ['first','second','equal']:
            t=np.zeros((2,3));lower=upper=cuts=0
            for i,q in enumerate(quotas):
                if policy=='equal':
                    allot=[np.array([q//4+int(k in subset) for k in range(4)]) for subset in itertools.combinations(range(4),q%4)]
                else:allot=[(a if policy=='first' else b)['k'][i]]
                plans=[]
                for take in allot:
                    assert sum(take)==q
                    pair_counts=[]
                    for rule in (a,b):
                        ranks=rule['orders'][i]
                        for ids,k in zip(ranks,take):
                            assert len(ids)>=k
                            if 0<k<len(ids) and rule['probs'][ids[k-1]]==rule['probs'][ids[k]]:cuts+=1
                        chosen=np.concatenate([ids[:k] for ids,k in zip(ranks,take)])
                        assert len(chosen)==q
                        pair_counts.append(np.bincount(rule['code'][chosen],minlength=3))
                    plans.append(pair_counts)
                plans=np.array(plans)
                t+=plans.mean(axis=0)
                gap=plans[:,1,0]-plans[:,0,0]
                lower+=gap.min();upper+=gap.max()
            assert np.allclose(t.sum(axis=1),n)
            if policy=='first':expect(t[0,0],n-a['loss'].sum())
            if policy=='second':expect(t[1,0],n-b['loss'].sum())
            balanced.append(dict(**pair,allocation=policy,slots_each=n,first_supported=t[0,0],first_weak=t[0,1],
                            first_opposite=t[0,2],second_supported=t[1,0],second_weak=t[1,1],second_opposite=t[1,2],
                            expected_first_failures=n-t[0,0],expected_second_failures=n-t[1,0],
                            min_failure_gap=lower,max_failure_gap=upper,ties_across_remainder_checks=cuts))
    dest.mkdir(exist_ok=True,parents=True)
    for filename,rows in [('panel_mix',panelrows),('intersection',sets),('stability',stability),('allocation',balanced)]:
        save(dest/(filename+'.tsv'),rows)
    save(dest/'input_hashes.tsv',[dict(name=k,sha256=checked[k]) for k in sorted(checked)])
    print('PASS. Verified',len(checked),'sealed inputs, 270 donor-method budgets, 24 panel rows and 5 paired bootstrap contrasts.')
    print('Saved four aggregate tables and relative input hashes.')

def selftest():
    rank=np.array([1.,.7,.7,.6]);means=np.array([0.,1.,-1.,1.])
    a,c=choose(range(4),rank,means,1)
    assert list(a)==[1] and c==1
    y=np.array([.5,-.5,.4999,-.5,.51]);m=np.array([1,1,1,-1,-1])
    assert list(categories(y,m))==[0,2,1,0,2]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path,help='Path to the sealed v2 directory')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    selftest()
    run(args.source,args.output)
