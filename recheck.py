"""Additional offline diagnostics for the frozen prefrontal comparison.

Reuse section.py to construct masks, outcomes and forecasts. Reimplement
decision rules, sorting and resampling separately from compare.py. The input
must be the table described in docs/EXTRACT.md. Print aggregates only.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
from section import ROOT, PANELS, sections, interior, forecasts

PANEL_SHA = "817c2c4e1a3651908bedce8ca65e23772af5b52883a3f02c20a39df247f2b180"
METHODS = ("Patch", "IDW")
GABA = PANELS.index("GABA_related")
CUT = NormalDist().inv_cdf(.95)


def compact_scale(fit):
    """Project once on the common lattice, absorbing the calibration factor."""
    points = np.array([(r, c) for r in range(-4, 5) for c in range(-8, 9)
                       if (r+c) % 2 == 0 and abs(r)+abs(c) <= 8])
    w = np.sign(points[:, 1]) / 28
    assert len(w) == 61 and np.count_nonzero(w) == 56
    dr, dc = np.moveaxis(points[:, None] - points[None, :], -1, 0)
    kernel = np.exp(-np.sqrt(3*dr**2 + dc**2)/6)
    r = np.asarray(fit["rho"])
    projected = np.sqrt(fit["variance"] * ((1-r)*(w@w) + r*(w@kernel@w)))
    return projected * fit["calibration"]["Patch/interior"]


def read_panel(path):
    fit = json.loads((ROOT / "demo/interior.json").read_text())
    coefficient = compact_scale(fit)
    data = defaultdict(list)
    max_error = 0.
    with path.open("rb") as f:
        digest = sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
        if digest.hexdigest() != PANEL_SHA:
            raise ValueError("Expected the exact panel described in docs/EXTRACT.md")
    with path.open(encoding="utf-8", newline="") as f:
        for section, donor, rc, counts in sections(csv.reader(f, delimiter="\t", strict=True)):
            block = []
            for mask in interior(section, donor, rc):
                pred, y = forecasts(rc, counts, mask, fit)
                # Rebuild the dispersion term directly on the visible ring.
                a, b = np.abs(rc - rc[mask["center"]]).T
                dist = np.maximum(a, (a+b)//2)
                assert np.sum(dist <= 4) == 61
                visible = counts[(dist >= 6) & (dist <= 8)]
                x = visible[:, 1:].reshape(-1, 4, 3).sum(axis=2)
                values = np.log2(1 + 10000*x / visible[:, :1])
                sd = coefficient * np.sqrt(np.maximum(.05, values.std(axis=0, ddof=1)))
                max_error = max(max_error, float(np.max(abs(sd-pred["Patch"][1]))))
                block.append(np.vstack([y, *pred["Patch"], *pred["IDW"]]))
            if block:
                data[donor].append(np.hstack(block))
    assert max_error < 1e-12
    return data, max_error


def decide(table, counts=None):
    truth = table[0]
    size = len(truth)
    quota = size // 10
    picks, calls, failures = [], [], []
    if counts is not None:
        counts.update(dict(opportunities=size, slots=quota))
    for method, m, s in zip(METHODS, table[1::2], table[2::2]):
        assert np.isfinite([truth, m, s]).all() and np.all(s > 0)
        z = (abs(m)-.5)/s
        z[m == 0] = -np.inf
        rank = sorted(range(size), key=lambda i: -z[i])
        if quota:
            assert z[rank[quota-1]] > z[rank[quota]] and m[rank[quota-1]] != 0
        chosen = rank[:quota]
        passed = np.flatnonzero(z >= CUT)
        aligned = truth * np.sign(m)
        failed = int(np.sum(aligned[chosen] < .5))
        failures.append(failed)
        if counts is None:
            continue
        magnitude = sorted(range(size), key=lambda i: -abs(m[i]))[:quota]
        picks.append(set(chosen))
        calls.append(set(passed))
        counts.update({method+"_calls": len(passed),
                       method+"_unsupported_calls": int(np.sum(aligned[passed] < .5)),
                       method+"_failed_slots": failed,
                       method+"_reversals": int(np.sum(aligned[chosen] <= -.5)),
                       method+"_GABA_chosen": sum(i % 4 == GABA for i in chosen),
                       method+"_GABA_by_magnitude": sum(i % 4 == GABA for i in magnitude),
                       method+"_GABA_at_margin": int(np.sum(abs(m[GABA::4]) >= .5))})
    if counts is not None:
        shared = list(picks[0] & picks[1])
        assert np.all(np.sign(table[1, shared]) == np.sign(table[3, shared]))
        assert calls[1] <= calls[0]
        counts["shared_decisions"] += len(shared)
    return np.array([failures[0]-failures[1], quota], dtype=int)


def check(path):
    data, error = read_panel(path)
    counts = Counter()
    rng = np.random.default_rng(327036)
    sampled = np.zeros((10000, 2), dtype=int)
    rows = []
    peaks = np.zeros(2)
    for donor in sorted(data):
        blocks = data[donor]
        pooled = np.hstack(blocks)
        rows.append(decide(pooled, counts))
        peaks = np.maximum(peaks, abs(pooled[1::2, GABA::4]).max(axis=1))
        # For each draw retain one section per donor and recompute both lists
        # within it. Each section has fixed forecasts, so cache its totals.
        choices = np.stack([decide(block) for block in blocks])
        sampled += choices[rng.integers(len(blocks), size=len(sampled))]
    assert np.all(sampled[:, 1] > 0)
    ref = json.loads((ROOT / "evidence/primary.json").read_text())
    for key, value in [("opportunities", "eligible"), ("slots", "slots"),
                       ("shared_decisions", "shared_slots")]:
        assert counts[key] == ref[value]
    for method in METHODS:
        for key, value in [("calls", "calls"), ("unsupported_calls", "unsupported"),
                           ("failed_slots", "failed_slots"), ("reversals", "slot_reversals")]:
            assert counts[method+"_"+key] == ref[method][value]
    n = len(rows)
    nsections = sum(map(len, data.values()))
    assert n == ref["donor_keys"] and nsections == ref["sections"]
    mat = np.stack(rows)
    weights = np.random.default_rng(20261212).multinomial(n, np.full(n, 1/n), size=100000)
    xy = weights @ mat
    variation = 100*sampled[:, 0]/sampled[:, 1]
    return dict(donor_keys=n, sections=nsections, **counts,
                max_abs_Patch_GABA=round(float(peaks[0]), 6),
                max_abs_IDW_GABA=round(float(peaks[1]), 6),
                compact_scale_max_abs_error_below_1e_12=bool(error < 1e-12),
                difference_pp=100*float(mat[:, 0].sum())/mat[:, 1].sum(),
                bootstrap_100000_pp=np.quantile(100*xy[:, 0]/xy[:, 1], [.025, .975]).tolist(),
                donors_fewer_same_more_Patch=[int(sum(np.sign(mat[:, 0]) == i)) for i in (-1,0,1)],
                section_draws_10000_pp=np.quantile(variation, [.025, .5, .975]).tolist(),
                draws_fewer_same_more_Patch=[int(sum(np.sign(variation) == i)) for i in (-1,0,1)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep all checks enabled.")
    try:
        print(json.dumps(check(opts.input), indent=2, allow_nan=False))
    except (ValueError, csv.Error, OSError) as exc:
        parser.error(str(exc))
