"""All opposite-pair assignments under three reversed conversions of one pair rate."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import mirror_ranges as m

OUT = Path(__file__).with_suffix(".json")
MATCHES = [a for a in combinations(m.PAIRS, 3) if len(set().union(*a)) == 6]
LENGTH = {
    "1/q": lambda x: 1 / x,
    "1/sqrt(q)": lambda x: 1 / s.sqrt(x),
    "1-q": lambda x: 1 - x,
}


def fit(lengths, assignment):
    ratios = [
        d / (2 if k in assignment else s.sqrt(2))
        for k, d in zip(m.PAIRS, lengths, strict=True)
    ]
    a, b = min(ratios), max(ratios)
    return (b - a) / (b + a)


def report():
    old = json.loads(m.OUT.read_bytes())
    out = dict(
        holders=old["holders"],
        assignments=[["%d%d" % pair for pair in a] for a in MATCHES],
    )
    for tag in ("balanced", "nearby"):
        q = [1 - 2 * s.Rational(e) for e in old[tag]["equal"]]
        out[tag] = {}
        for name, convert in LENGTH.items():
            lengths = list(map(convert, q))
            errors = [fit(lengths, a) for a in MATCHES]
            eps = s.Rational(1, 1000 if name == "1-q" else 200)
            margin = min(lengths) ** 2 / 2
            delta = max(convert(x - 2 * eps) ** 2 - convert(x) ** 2 for x in q)
            assert margin > 5 * delta / 2
            out[tag][name] = dict(
                best=str(s.radsimp(min(errors))),
                errors=[round(float(x), 9) for x in errors],
                equality_error=str(eps),
                min_eigenvalue=str(margin),
                rank_error_bound=str(5 * delta / 2),
            )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
