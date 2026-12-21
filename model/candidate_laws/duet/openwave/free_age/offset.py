"""Post hoc test of a sign-dependent phase step. Keep all prices and turns."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...receipts import same
from . import carrier, delay, frequency, guided, meter
from .carrier import BETA

RECEIPT = Path(__file__).with_suffix(".json")


def reflected(coeff):
    # Squared modulus at x equals the original evaluated at 2*BETA-x.
    return (coeff * np.exp(-2j * BETA * np.arange(len(coeff)))).conj()


def panel(records):
    pair = {1: [], -1: []}
    n = Counter()
    for own, tag, sign, _ in records:
        n[sign] += 1
        coeff = meter.read(own, tag)[2]
        if len(coeff) > 1:
            pair[sign].append(coeff)
    assert n[1] == n[-1]
    fit = frequency.invert(pair[1] + [reflected(c) for c in pair[-1]])
    double, vacancy = [frequency.invert(pair[s]) for s in (1, -1)]
    # The separate sets have simultaneous coverage >= 98% by a union bound.
    # With a common but unknown positive scale the asymmetry is (p-m)/(p+m).
    ((p, q),) = double["bands"]
    ((m, r),) = vacancy["bands"]
    assert 0 < p < q and 0 < m < r
    return dict(
        trials_per_sign=n[1],
        double=double,
        vacancy=vacancy,
        free_scale_asymmetry=[(p - r) / (p + r), (q - m) / (q + m)],
        fixed_sum=fit,
        fixed_scale_asymmetry=[[a / BETA - 1, b / BETA - 1] for a, b in fit["bands"]],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    free = panel(carrier.observations()[0])
    raw = gzip.decompress(delay.PATH.read_bytes())
    assert sha256(raw).hexdigest() == guided.PIN
    directed = panel(
        carrier.track(book, Counter(), Counter(), Counter()) for book in json.loads(raw)
    )
    return dict(free=free, guided=directed)


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(result)
