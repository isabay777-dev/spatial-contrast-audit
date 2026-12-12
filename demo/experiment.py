"""A small spatial prediction experiment. Python 3.9+ standard library only.

Synthetic input. Coefficients are aggregate parameters from the expanded
myelin-panel fit. The full benchmark code lives in research/scripts.
"""
from math import erfc, exp, log2, sqrt
from statistics import mean, stdev

BETA = (0.002723501085806925, 0.3375108810514628, 0.25945532446079367,
        0.361872646295716, 0.0951519732192894)
VARIANCE, RHO = 0.9852534118802037, 0.30164866110824534
MULTIPLIER = {"Patch": 0.951826051406031, "IDW": 0.3905052977531042}


def radius(site):
    row, col = map(abs, site)
    return max(row, (row + col) // 2)


def distance(a, b):
    return sqrt((3 * (a[0] - b[0])**2 + (a[1] - b[1])**2) / 4)


GRID = [(r, c) for r in range(-8, 9) for c in range(-16, 17)
        if (r + c) % 2 == 0 and radius((r, c)) <= 8]
HIDDEN = [p for p in GRID if radius(p) <= 4]
VISIBLE = [p for p in GRID if radius(p) >= 6]
WEIGHT = {p: ((p[1] > 0) - (p[1] < 0)) / 28 for p in HIDDEN}


def sample(world="flat"):
    """Each site holds a synthetic panel count and total library size."""
    sign = {"flat": 0, "step": 1, "reverse": -1}[world]
    result = {}
    for site in GRID:
        direction = (site[1] > 0) - (site[1] < 0)
        if site in HIDDEN:
            direction *= sign
        result[site] = (2 ** (5 + 3 * direction) - 1, 10000)
    return result


def score(count):
    return log2(1 + 10000 * count[0] / count[1])


def contrast(values):
    return sum(WEIGHT[p] * values[p] for p in HIDDEN)


def predict(counts, method="Patch"):
    """Accept visible sites only. No hidden count or guard can enter."""
    if set(counts) != set(VISIBLE):
        raise ValueError("Provide exactly the visible ring.")
    y = [score(counts[p]) for p in VISIBLE]
    center = mean(y)
    z = [v - center for v in y]

    # On this complete symmetric ring, centered row and col are orthogonal.
    slopes = [sum(p[i] * v for p, v in zip(VISIBLE, z)) /
              sum(p[i] ** 2 for p in VISIBLE) for i in (0, 1)]
    prediction = {}
    for p in HIDDEN:
        distances = [distance(p, q) for q in VISIBLE]

        def combine(weights):
            return sum(a*b for a, b in zip(z, weights)) / sum(weights)

        inverse = combine([d**-2 for d in distances])
        if method == "IDW":
            prediction[p] = center + inverse
        elif method == "Patch":
            features = (z[distances.index(min(distances))], inverse,
                        combine([d**-4 for d in distances]),
                        sum(a*b for a, b in zip(slopes, p)),
                        combine([exp(-d*d/8) for d in distances]))
            prediction[p] = center + sum(a*b for a, b in zip(features, BETA))
        else:
            raise ValueError(method)
    variance = 1.0
    if method == "Patch":
        variance = sum(WEIGHT[a] * WEIGHT[b] * VARIANCE *
                       ((1 - RHO) * (a == b) + RHO * exp(-distance(a, b)/3))
                       for a in HIDDEN for b in HIDDEN)
    sd = MULTIPLIER[method] * sqrt(variance * max(0.05, stdev(y)))
    return prediction, contrast(prediction), sd


def decision(mu, sd, actual, margin=0.5):
    if sd <= 0 or margin <= 0:
        raise ValueError("A positive SD and margin are required.")
    probability = erfc((margin - abs(mu)) / (sd * sqrt(2))) / 2
    aligned = actual if mu > 0 else -actual
    if not mu or probability < .95:
        return probability, "abstain"
    if aligned >= margin:
        return probability, "supported"
    return probability, "opposite" if aligned <= -margin else "weak"


def run():
    print("Synthetic example    mean      SD     confidence    observed   verdict")
    for method in MULTIPLIER:
        before = None
        for world in ("step", "flat", "reverse"):
            full = sample(world)
            fitted = predict({p: full[p] for p in VISIBLE}, method)
            if before is not None and before != fitted:
                raise AssertionError("The prediction depended on a hidden value.")
            before = fitted
            _, mu, sd = fitted
            actual = contrast({p: score(full[p]) for p in HIDDEN})
            probability, verdict = decision(mu, sd, actual)
            print(f"{method:6} {world:9} {mu:7.3f} {sd:7.3f} {probability:12.2%} {actual:10.1f}   {verdict}")


if __name__ == "__main__":
    run()
