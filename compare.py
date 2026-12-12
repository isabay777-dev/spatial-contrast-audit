"""Recalculate the primary paired comparison on a private, local panel table.

Only aggregate statistics are returned. No training, network access or exports
of donor keys. For the larger benchmark and additional methods see research/.
"""
import argparse
import csv
from collections import defaultdict
import json
import math
from pathlib import Path
import numpy as np
from section import ROOT, PANELS, sections, forecasts, interior, example
from geometry import seed

def limits(x):
    valid = x[np.isfinite(x)]
    return (np.quantile(valid, [.025, .975]).tolist() if valid.size else None)

def run(rows):
    fit = json.loads((ROOT / 'demo' / 'interior.json').read_text())
    records = defaultdict(list)
    n_sections = 0
    for name, donor, coords, counts in sections(rows):
        masks = interior(name, donor, coords)
        if masks:
            n_sections += 1
        for mask in masks:
            pred, y = forecasts(coords, counts, mask, fit)
            records[donor].append(np.stack([y, *pred['IDW'], *pred['Patch']]))
    if not records:
        raise ValueError('No eligible masks.')
    groups = [np.concatenate(records[d], axis=1) for d in sorted(records)]
    lens = np.array([g.shape[1] for g in groups])
    cut = np.r_[0, lens.cumsum()]
    y, mi, si, mp, sp = np.concatenate(groups, axis=1)
    groups = [np.arange(a,b) for a,b in zip(cut[:-1], cut[1:])]
    if not np.isfinite([y,mi,si,mp,sp]).all() or min(si.min(),sp.min()) <= 0:
        raise ValueError('Invalid numerical forecast or measurement.')
    panel = np.arange(len(y)) % 4
    quota = lens // 10
    budget = int(quota.sum())
    summary = dict(donor_keys=len(groups), sections=n_sections, eligible=len(y),
                   signals=int((abs(y)>=.5).sum()), slots=budget)
    draws = np.random.default_rng(seed(327014,'BigAtlas','interior')).integers(
        len(groups), size=(10000, len(groups))) if len(groups)>=3 else None
    def ratio(a,b):
        with np.errstate(invalid='ignore', divide='ignore'):
            return a[draws].sum(1) / b[draws].sum(1)
    rates = {}
    picks = {}
    calls = {}
    for k,m,s in [('IDW',mi,si), ('Patch',mp,sp)]:
        q = (abs(m)-.5)/s
        good = y*np.sign(m) >= .5
        reverse = y*np.sign(m) <= -.5
        c = (q >= 1.6448536269514722) & (m != 0)
        calls[k] = c
        prob = np.array([.5*math.erfc(-z/math.sqrt(2)) for z in q])
        p = np.zeros(len(y),dtype=bool)
        for ix,n in zip(groups,quota):
            nonzero = ix[m[ix]!=0]
            p[nonzero[np.argsort(-prob[nonzero],kind='stable')[:n]]] = True
        picks[k] = p
        def totals(mask):
            return np.array([mask[ix].sum() for ix in groups])
        missed = quota - totals(p & good)
        failures = totals(c & ~good)
        ncalled = totals(c)
        bounds = None
        if draws is not None:
            if budget:
                rates[k] = ratio(missed, quota)
            if 0 < failures.sum() < ncalled.sum():
                bounds = limits(ratio(failures, ncalled))
        summary[k] = dict(calls=int(c.sum()), called_keys=int((ncalled>0).sum()),
            unsupported=int(failures.sum()), strong_reversals=int((c & reverse).sum()),
            risk=float(failures.sum()/c.sum()) if c.any() else None,
            nondegenerate_risk_interval=bounds, unfilled=int(budget-p.sum()),
            failed_slots=int(missed.sum()), slot_reversals=int((p & reverse).sum()),
            contrast_mae=float(abs(m-y).mean()),
            interval_coverage=float((abs(m-y)<=1.95996398454*s).mean()),
            by_panel={name:dict(signals=int(((abs(y)>=.5)&(panel==j)).sum()),
                                chosen=int((p&(panel==j)).sum()),
                                supported=int((p&good&(panel==j)).sum()))
                      for j,name in enumerate(PANELS)})
    shared = picks['IDW'] & picks['Patch']
    summary['shared_slots'] = int(shared.sum())
    summary['shared_sign_changes'] = int((shared & (np.sign(mp)!=np.sign(mi))).sum())
    summary['shared_calls'] = int((calls['IDW'] & calls['Patch']).sum())
    summary['difference_pp'] = (100*(summary['Patch']['failed_slots']-
                                     summary['IDW']['failed_slots'])/budget) if budget else None
    summary['paired_95_pp'] = limits(100*(rates['Patch']-rates['IDW'])) if rates else None
    return summary

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to preserve input checks.')
    arg = argparse.ArgumentParser(description=__doc__)
    choice = arg.add_mutually_exclusive_group(required=True)
    choice.add_argument('--input',type=Path)
    choice.add_argument('--example',action='store_true')
    opt = arg.parse_args()
    try:
        if opt.example:
            result = run(example())
        else:
            with opt.input.open(encoding='utf-8-sig',newline='') as f:
                result = run(csv.reader(f,delimiter='\t',strict=True))
        print(json.dumps(result,indent=2,allow_nan=False))
    except (OSError,ValueError,csv.Error) as ex:
        arg.error(str(ex))
