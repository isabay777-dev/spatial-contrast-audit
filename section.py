"""Audit predicted right-minus-left contrasts on measured hexagonal sections."""
import argparse
import csv
import itertools
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'research' / 'scripts'))
from baseline import PANELS, inputs, norm, predict, raw, score, setup
from geometry import hd, indices
from lockdata import interior

COLUMNS = ('section donor barcode row col total MBP PLP1 MOBP SNAP25 SYT1 SYP '
           'GFAP AQP4 SLC1A3 GAD1 GAD2 SLC6A1').split()
METHODS = ('IDW', 'Patch')


def example():
    """One synthetic disk with supported, weak, opposite and flat panels."""
    yield COLUMNS
    for r in range(-8, 9):
        for c in range(-16, 17):
            if (r+c) % 2 or abs(r)+abs(c) > 16:
                continue
            side = (c > 0) - (c < 0)
            hidden = abs(r) <= 4 and abs(r)+abs(c) <= 8
            profile = (1, 0, -1, 0) if hidden else (1, 1, 1, 0)
            genes = [n for k in profile for n in (2**(5+3*side*k)-1, 0, 0)]
            yield list(map(str, ['example-3', 'group', f'site_{r}_{c}', r, c, 10000, *genes]))


def sections(rows):
    """Process contiguous blocks, checking integer counts before NumPy conversion."""
    if next(rows, None) != COLUMNS:
        raise ValueError('Expected the exact tab-separated header in docs/SECTION.md.')
    seen = set()
    for number, (name, group) in enumerate(itertools.groupby(rows, lambda x: x[0] if x else ''), 1):
        if not name.strip() or name in seen:
            raise ValueError('Missing section name, blank line or noncontiguous section.')
        seen.add(name)
        data, donors, barcodes = [], set(), set()
        for row in group:
            if len(row) != len(COLUMNS) or not row[1].strip() or not row[2].strip():
                raise ValueError(f'Invalid columns or empty keys in block {number}.')
            donors.add(row[1])
            barcodes.add(row[2])
            try:
                r, c, total, *genes = map(int, row[3:])
            except ValueError:
                raise ValueError(f'Expected integer counts and coordinates in block {number}.') from None
            if (max(abs(r), abs(c)) > 10**9 or not 0 < total <= 10**12
                    or min(genes) < 0 or sum(genes) > total):
                raise ValueError(f'Invalid counts or coordinates in block {number}.')
            data.append([r, c, total, *genes])
        if len(donors) != 1 or len(barcodes) != len(data):
            raise ValueError(f'Multiple donor keys or duplicate barcodes in block {number}.')
        table = np.array(sorted(data), dtype=np.int64)
        rc = table[:, :2].copy()
        if len(set(map(tuple, rc))) != len(rc) or len(set(rc.sum(1) % 2)) != 1:
            raise ValueError(f'Duplicate sites or mixed lattice parity in block {number}.')
        if np.prod(np.ptp(rc, axis=0)+41) > 25_000_000:
            raise ValueError(f'Coordinate extent too large in block {number}. Use array indices.')
        yield name, donors.pop(), rc, table[:, 2:].copy()
    if not seen:
        raise ValueError('No section data found.')


def forecasts(rc, counts, mask, fit):
    c = mask['center']
    u, v = indices(rc, c, 'interior', 4, mask['seed'])
    g = np.flatnonzero(hd(rc - rc[c]) == 5)
    t = setup(inputs(rc, counts, u, v, g, c))
    estimates = predict(t, fit)
    out = {}
    for method in METHODS:
        mu, scale, _ = raw(*estimates[method], t)
        out[method] = (mu, scale * fit['calibration'][method+'/interior'])
    return out, t['w'] @ norm(counts[u])


def audit(rows):
    fit = json.loads((ROOT / 'demo' / 'interior.json').read_text(encoding='utf-8'))
    covered, groups = 0, set()
    results = {m: [] for m in METHODS}
    for n, (name, group, rc, counts) in enumerate(sections(rows), 1):
        masks = interior(name, group, rc)
        if masks:
            covered += 1
            groups.add(group)
        for mask in masks:
            estimates, actual = forecasts(rc, counts, mask, fit)
            for method, (mu, sd) in estimates.items():
                for m, s, y in zip(mu, sd, actual):
                    _, call, supported, opposite, weak = score(m, s, y)
                    results[method].append((call, call*(1-supported), call*weak,
                                            call*opposite, abs(m-y)))
    if not covered:
        raise ValueError('No eligible interior masks. Check the array geometry and coverage.')
    report = dict(sections=n, sections_scored=covered, donor_keys_scored=len(groups),
                  masks=len(results['IDW']) // len(PANELS), methods={})
    for method, records in results.items():
        table = np.array(records)
        calls, bad, weak, opposite = map(int, table[:, :4].sum(axis=0))
        report['methods'][method] = dict(
            eligible=len(records), calls=calls, unsupported=bad, weak=weak, opposite=opposite,
            call_rate=calls/len(records), risk=bad/calls if calls else None,
            mae=float(table[:, 4].mean()))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument('--example', action='store_true', help='Audit an artificial disk.')
    options.add_argument('--input', type=Path, help='Read one or more sections from a panel TSV.')
    options.add_argument('--template', action='store_true', help='Print example input TSV and exit.')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Run without -O to keep the scientific checks enabled.')
    if args.template:
        csv.writer(sys.stdout, delimiter='\t', lineterminator='\n').writerows(example())
        return
    try:
        if args.example:
            result = audit(example())
        else:
            with args.input.open(encoding='utf-8-sig', newline='') as f:
                result = audit(csv.reader(f, delimiter='\t', strict=True))
    except (ValueError, csv.Error, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
