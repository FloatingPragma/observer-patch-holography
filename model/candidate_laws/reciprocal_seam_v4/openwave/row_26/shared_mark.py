"""Which surface entropy balances a signed wave on three matched launches?"""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

from ....reciprocal_seam.electric import repair_terms
from . import surface_metric as sm

OUT = Path(__file__).with_suffix(".json")


def source():
    # Independent auxiliary copy on the same registered rim. Follow its
    # strict contact only. Keep the complete electric comparison.
    a, g, x, y, k, b = [i for i, _ in sm.RIM]
    word = dict(zip((a, g, x, y, k, b), (6, 0, 0, 1, 1, 1), strict=True))
    links = defaultdict(F)
    for d, flux in zip(sm.RIM, (-3, -3, -3, -2, -1, 0), strict=True):
        sm.fd.bs.fr.outside.add(links, d, flux)
    sm.fd.bs.fr.check_charges(links, word)
    rate = defaultdict(F)
    for event in repair_terms(word[g], word[a], links[g, a]):
        new = links.copy()
        sm.fd.bs.fr.outside.add(new, (g, a), event.flux - links[g, a])
        sm.fd.bs.fr.check_charges(new, {**word, g: event.left, a: event.right})
        rate[event.collar[0]] += F(event.amplitude) ** 2
    assert sum(rate.values()) == 1
    return rate


def decode(gx, mag):
    first = -81 * gx - 143
    second = 243 * mag - 1949
    assert first == second
    return first


def energy_window(n):
    """Rational enclosure on 0 < |m| ≤ floor(sqrt(n)), relative to m²/n."""
    m = isqrt(n)
    x = F(2 * m - 1, 2 * n + 1)
    leading = F(2 * n, 2 * n + 1)
    return {
        "pairs": n,
        "max_abs_mark": m,
        "lower": leading,
        "upper": leading * (1 + x * x / (3 * (1 - x * x))),
    }


def report():
    data = json.loads(sm.OUT.read_bytes())
    bits = source()
    pairs = list(product(sorted(bits), repeat=2))
    results = []
    for row in data["launches"]:
        m = row["m"]
        records = [(x, y) for x, y in pairs if x - y == m]
        p = sum(bits[x] * bits[y] for x, y in records)
        assert all(bits[x] * bits[y] * len(records) == p for x, y in records)
        gx = F(row["rim"][2][1])
        magnetic = F(row["across"][3])
        assert decode(gx, magnetic) == m
        results.append(
            {
                "m": m,
                "records": records,
                "p": p,
                "GX": gx,
                "BK_magnetic": magnetic,
                "hidden_count": len(records),
                "signed_contrast": (magnetic - F(1949, 243)) ** 2,
                "power_change": magnetic**2 - F(1949, 243) ** 2,
                "detV": row["optical_matrix"][-1],
            }
        )
    return {
        "manifest": data["manifest"],
        "sectors": results,
        "windows": [energy_window(n) for n in (2, 16, 100, 4096)],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
