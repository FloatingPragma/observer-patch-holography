"""Can one calibration of stationary half-splittings reproduce three mass readings?"""

from collections import defaultdict
from csv import DictReader
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path


HERE = Path(__file__).parent
OUT = Path(__file__).with_suffix(".json")
# NIST, CODATA 2022. Central mass ratios and quoted standard uncertainties.
MU, U_MU = Q("206.7682827"), Q(".0000046")
TAU, U_TAU = Q("3477.23"), Q(".23")
K = 5
TARGET = (
    (MU - 1 - K * U_MU) / (TAU - 1 + K * U_TAU),
    (MU - 1 + K * U_MU) / (TAU - 1 - K * U_TAU),
)


@dataclass(frozen=True)
class Band:
    name: str
    lo: Q
    hi: Q
    count: int = 1

    def reverse(self):
        return Band("-" + self.name, -self.hi, -self.lo, self.count)


def inputs():
    pair = json.loads((HERE / "pair_action.json").read_text(), parse_float=Q)
    groups = defaultdict(list)
    crossings = 0
    for row in DictReader((HERE / "mass_table.csv").read_text().splitlines()):
        assert row["manifest_sha256"] == pair["manifest"]
        assert row["packet_sha256"] == pair["source"]
        assert row["writes_per_sweep"] == "2"
        name = row["reading_class"]
        i, j = (Q(row[f"mode{k}_current"]) for k in (1, 2))
        g, u = Q(row["half_split_rad_per_sweep"]), Q(row["half_split_tolerance"])
        if name == "crossing_four":
            assert i < -Q(".35") and j > Q(".35") and abs(g) < u
            crossings += 1
            continue
        assert name in ("split_two", "split_six")
        assert max(abs(i), abs(j)) < Q("1e-12") and g > u > 0
        detuning = abs(2 * int(row["f"]) + 3)
        groups[f"{name}_{detuning}"].append((g - u, g + u))
    singles = [
        Band(k, min(t[0] for t in v), max(t[1] for t in v), len(v))
        for k, v in groups.items()
    ]
    pairs = []
    for row in pair["panels"]:
        datum = row["at_rest"]
        assert datum["min_contrast"] > Q(".044") and sum(datum["norms"]) < Q("8.01")
        # As in pair_action.md, allow 10^-9 per probability, exact launch weights.
        g, u = datum["half_angle"], Q("5e-8")
        pairs.append(Band("pair_" + str(abs(2 * row["field"] + 3)), g - u, g + u))
    return pair["manifest"], crossings, sorted(singles + pairs, key=lambda b: b.lo)


def span(x, y, z):
    """Enclose (y-x)/(z-x) for strict order, even with coincident bands."""
    assert x.hi < z.lo
    if x == y:
        return Q(0), (x.hi - x.lo) / (z.lo - x.lo)
    if y == z:
        return (z.lo - x.hi) / (z.hi - x.hi), Q(1)
    return (y.lo - x.hi) / (z.hi - x.hi), (y.hi - x.lo) / (z.lo - x.lo)


def distance(interval, target=TARGET):
    return max(Q(0), target[0] - interval[1], interval[0] - target[1])


def scan(bands):
    """The endpoints must be distinguishable. Include repeats for the middle."""
    bands = sorted(bands, key=lambda b: b.lo)
    assert all(a.hi < b.lo for a, b in combinations(bands, 2))
    triples = [t for t in combinations_with_replacement(bands, 3) if t[0] != t[-1]]
    if not triples:
        return dict(tested=0)

    def record(t):
        ran = span(*t)
        return dict(
            order=[r.name for r in t],
            fraction=list(map(float, ran)),
            distance=float(distance(ran)),
            predicted_mu_over_e=[
                float(1 + v * (TAU - 1 + d * K * U_TAU))
                for v, d in zip(ran, (-1, 1), strict=True)
            ],
        )

    nearest = min(triples, key=lambda t: distance(span(*t)))
    return dict(
        tested=len(triples),
        compatible=sum(not distance(span(*t)) for t in triples),
        closest=record(nearest),
    )


def result():
    manifest, crossings, bands = inputs()
    scans = {
        "singles": scan([b for b in bands if b.name.startswith("split")]),
        "pairs": scan([b for b in bands if b.name.startswith("pair")]),
        **{
            f"detuning_{d}": scan([b for b in bands if b.name.endswith(str(d))])
            for d in (1, 3)
        },
        "pooled": scan(bands),
        "reverse": scan([b.reverse() for b in bands]),
    }
    return dict(
        manifest=manifest,
        excluded_crossings=crossings,
        bands={b.name: [float(b.lo), float(b.hi), b.count] for b in bands},
        lab_fraction=list(map(float, TARGET)),
        largest_ratio=float(bands[-1].hi / bands[0].lo),
        tests=scans,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
