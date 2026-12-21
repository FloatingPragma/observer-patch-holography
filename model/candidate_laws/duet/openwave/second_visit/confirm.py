"""Two prespecified comparisons on independent batches of free releases."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta, binom, hypergeom

from model.candidate_laws.duet.openwave.second_visit import sample, visit
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SEEDS = range(202612220200, 202612220204)


def batch(seed, sign):
    rows, _ = sample.panel(sign, seed)
    _, n, t, m, b, u, r, count = np.array(rows).T
    assert count.sum() == sample.N

    def score(mask):
        return [int(count[mask].sum()), int(count[mask & (r == 1)].sum())]

    both = np.isin(t, [0, 3]) & np.isin(u, [0, 3]) & (b == sample.MOVE)
    first = np.isin(t, [0, 3])
    stages = [
        int(count[mask].sum())
        for mask in (
            t >= 0,
            first,
            first & (b >= 0) & (b < 3),
            first & (b == 0),
            both,
            both & (t == u),
        )
    ]
    return stages, [
        score(b == i) for i in (sample.MOVE, sample.DEBIT, sample.CREDIT)
    ] + [[int(count[both].sum()), int(count[both & (t == u)].sum())]]


def rate_test(pooled):
    # Conditional on number of debits, credits and ready marks within
    # each sign. Convolve two hypergeometrics under exchangeability.
    distribution = np.ones(1)
    observed = 0
    for sign in pooled:
        (n, a), (m, b) = pooled[sign][1:3]
        pmf = hypergeom.pmf(np.arange(n + 1), n + m, a + b, n)
        distribution = np.convolve(distribution, pmf)
        observed += a
    assert abs(distribution.sum() - 1) < 1e-9
    return float(distribution[observed:].sum())


def interval(row):
    n, k = row
    a = 0.01 / 12
    return [float(beta.ppf(a, k, n - k + 1)), float(beta.isf(a, k + 1, n - k))]


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    calibration = json.loads(visit.OUT.read_text())["signs"]
    runs = {str(s): [batch(seed, s) for seed in SEEDS] for s in (1, -1)}
    records = {s: [v[1] for v in r] for s, r in runs.items()}
    stages = {s: [v[0] for v in r] for s, r in runs.items()}
    pooled = {s: np.sum(r, axis=0).tolist() for s, r in records.items()}
    p = rate_test(pooled)
    n, k = np.sum([a[3] for a in pooled.values()], axis=0)
    q = float(binom.sf(k - 1, n, 0.5))
    intervals = {s: [interval(row) for row in a[:3]] for s, a in pooled.items()}
    covered = {}
    for s, band in intervals.items():
        expected = calibration[s]["outcomes"]["0/0"][0][1:]
        covered[s] = [
            lo <= value <= hi for (lo, hi), value in zip(band, expected, strict=True)
        ]
    return dict(
        seeds=list(SEEDS),
        per_batch=sample.N,
        columns=["move", "debit", "credit", "informative"],
        by_seed=records,
        stages=stages,
        totals=pooled,
        rate_p=p,
        tag_p=q,
        intervals=intervals,
        covered=covered,
    )


def verify():
    record = collect()
    assert same(record, json.loads(OUT.read_text()))
    for key in ("rate_p", "tag_p"):
        assert abs(record[key] / json.loads(OUT.read_text())[key] - 1) < 1e-8
    return record


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        if OUT.exists():
            assert same(
                {k: result[k] for k in json.loads(OUT.read_text())},
                json.loads(OUT.read_text()),
            )
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["totals"], result["rate_p"], result["tag_p"], result["covered"])
