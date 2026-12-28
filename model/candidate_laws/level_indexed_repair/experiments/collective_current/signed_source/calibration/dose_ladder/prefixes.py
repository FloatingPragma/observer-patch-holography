"""Test all terminal paid histories and arbitrary positive gains across loadings."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from clock_readers.check import PARTS


def load():
    arms = []
    for name, expected in PARTS.items():
        raw = (HERE.parent / (name + ".json.gz")).read_bytes()
        assert sha256(raw).hexdigest() == expected
        part = json.loads(gzip.decompress(raw))
        arms.extend((part["seed"], arm) for arm in part["arms"])
    for name, plan in [("books", "PLAN.md"), ("remaining", "PREFIX_PLAN.md")]:
        part = json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))
        assert part["planSHA256"] == sha256((HERE / plan).read_bytes()).hexdigest()
        arms.extend((arm["seed"], arm) for arm in part["arms"])
    return arms, part["openingWords"]


def terminal_keys(arm, seed, prefixes, key_ids):
    tickets = {}
    assert [b["site"] for b in arm["collectors"]] == list(range(32, 38))
    for b in arm["collectors"]:
        home = b["site"]
        opening = bytes.fromhex(prefixes[str(seed)][str(home)])
        assert len(opening) == b["entry"]
        assert sum((w & 7) >= 3 for w in opening) == b["credit"]
        side = b["collectorSide"]
        ordinal = b["previousIssues"]
        assert sum((w & 7) == side for w in opening) == ordinal
        words = bytes.fromhex(b["words"])
        own_grants = arm["dose"] if arm["donor"] == home else 0
        for i, w in enumerate(words, 1):
            if w & 7 == side:
                ordinal += 1
                signature = (seed, home, own_grants, opening + words[:i])
                id_ = key_ids.setdefault(signature, len(key_ids))
                tickets[home, side, ordinal] = id_
    assert len(tickets) == 3 + arm["dose"]
    return tickets


def ladders():
    arms, prefixes = load()
    book, key_ids = {}, {}
    for seed, arm in arms:
        key = seed, arm["donor"], arm["background"], arm["dose"]
        assert key not in book
        book[key] = terminal_keys(arm, seed, prefixes, key_ids)
    assert len(book) == 4 * (1 + 38 * 12)
    readings = {}
    for seed in (1901, 1879):
        for donor in range(38):
            marginal = []
            previous = {s: book[seed, None, s, 0] for s in ("L", "R")}
            for n in range(1, 13):
                step = []
                for side in ("L", "R"):
                    new = book[seed, donor, side, n]
                    assert previous[side].keys() < new.keys()
                    (extra,) = new.keys() - previous[side].keys()
                    step.append(new[extra])
                    previous[side] = new
                marginal.append(tuple(step))
            readings[seed, donor] = marginal
    return readings, key_ids


def zero_closure(readings, size):
    parents = list(range(size))

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    fixed = set()
    witnesses = []
    while True:
        before = len(fixed)
        for key, steps in readings.items():
            if key in fixed:
                continue
            equal = next(
                (n for n, (a, b) in enumerate(steps, 1) if root(a) == root(b)), None
            )
            if equal is not None:
                witnesses.append(
                    dict(
                        seed=key[0],
                        donor=key[1],
                        dose=equal,
                        identical=steps[equal - 1][0] == steps[equal - 1][1],
                    )
                )
                fixed.add(key)
                for a, b in steps:
                    parents[root(a)] = root(b)
        if len(fixed) == before:
            return sorted(set(readings) - fixed), witnesses


class SparseEquations:
    def __init__(self):
        self.pivots = {}

    def remainder(self, data):
        row = {i: Fraction(x) for i, x in data.items() if x}
        for i in sorted(self.pivots):
            if i in row:
                coefficient = row[i]
                for k, x in self.pivots[i].items():
                    v = row.get(k, 0) - coefficient * x
                    if v:
                        row[k] = v
                    else:
                        row.pop(k, None)
        return row

    def add(self, row):
        reduced = self.remainder(row)
        if reduced:
            i = min(reduced)
            self.pivots[i] = {k: x / reduced[i] for k, x in reduced.items()}


def difference(pair):
    a, b = pair
    values = Counter([b])
    values.subtract([a])
    return values


def report():
    readings, id_map = ladders()
    active, witnesses = zero_closure(readings, len(id_map))
    equations, image = SparseEquations(), SparseEquations()
    for steps in readings.values():
        for first, second in zip(steps, steps[1:]):
            equation = difference(first)
            equation.update(difference(second))
            equations.add(equation)
    possible = []
    for key, steps in readings.items():
        residue = equations.remainder(difference(steps[0]))
        if residue:
            possible.append(key)
            assert key in active
            image.add(residue)
    return dict(
        exposures=1828,
        donors=len(readings),
        centralDoseComparisons=76 * 11,
        distinctMarginalHistories=len(
            {x for row in readings.values() for pair in row for x in pair}
        ),
        directMatches=[
            dict(
                seed=s,
                donor=d,
                doses=[i for i, (a, b) in enumerate(steps, 1) if a == b],
            )
            for (s, d), steps in readings.items()
        ],
        equalGainRank=len(equations.pivots),
        responseDimension=len(image.pivots),
        equalGainPossible=sorted(possible),
        positiveGainUpperBound=active,
        certificates=witnesses,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    result = report()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "prefix-results.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "directly identical",
        sum(bool(x["doses"]) for x in result["directMatches"]),
        "response dimension",
        result["responseDimension"],
        "surviving donors",
        result["equalGainPossible"],
        "positive-gain upper bound",
        result["positiveGainUpperBound"],
    )
