"""Forecast pair occupations from single-unit readings, then open the joint trials."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
OUTLETS = range(32, 38)
BINS = list(combinations_with_replacement(OUTLETS, 2))
PAIR_MASKS = (3, 5, 6)
SINGLES = (1, 2, 4)


def load(seed):
    with gzip.open(HERE / f"census-{seed}.json.gz", "rt") as stream:
        return json.load(stream)


def count_pairs(n, u, v):
    a, b = n[u - 32], n[v - 32]
    return a * b if u != v else a * (a - 1) // 2


def calibrate(rows):
    # These columns are available from the blank and the three solo exposures.
    rules = {}
    for _, _, opening, next0, next1, obs in rows:
        assert opening not in rules and not any(obs[0])
        single = {}
        for s, successor in zip(SINGLES, (next0, next1, None)):
            assert sum(obs[s]) == 1
            single[s] = (obs[s].index(1), successor)
        rules[opening] = single
    assert len(rules) == 972
    for s in (1, 2):
        assert {r[s][1] for r in rules.values()} == set(rules)
    return rules


def forecast(rules, opening, mask, order, update=True):
    n = [0] * 6
    for s in order:
        if s & mask:
            dest, after = rules[opening][s]
            n[dest] += 1
            if update:
                opening = after
    return n


def compare(data, display=None):
    rows = data["entries"]
    rules = calibrate(rows)
    # Freeze all forecasts before consulting any joint output.
    preds = {}
    for key in rules:
        preds[key] = [
            [forecast(rules, key, m, order, update) for m in range(8)]
            for order, update in [
                ((1, 2, 4), True),
                ((2, 1, 4), True),
                ((1, 2, 4), False),
            ]
        ]
    counts = [[0] * 6 for _ in range(8)]
    pairs = [[0] * len(BINS) for _ in range(8)]
    frozen_ok = Counter()
    for i, j, key, _, _, obs in rows:
        ab, ba, frozen = preds[key]
        assert ab == ba == obs
        for m, n in enumerate(obs):
            k = m.bit_count()
            assert sum(n) == k and all(type(x) is int and x >= 0 for x in n)
            f = [count_pairs(n, u, v) for u, v in BINS]
            assert sum(f) == k * (k - 1) // 2
            counts[m] = [a + b for a, b in zip(counts[m], n)]
            pairs[m] = [a + b for a, b in zip(pairs[m], f)]
            frozen_ok[m] += int(frozen[m] == n)
    assert all(
        counts[m] == [sum(counts[s][k] for s in SINGLES if m & s) for k in range(6)]
        for m in range(8)
    )
    book = []
    for k, pair in enumerate(BINS):
        controls = [pairs[m][k] for m in PAIR_MASKS]
        predicted = sum(controls)
        measured = pairs[7][k]
        book.append(
            dict(
                outlets=list(pair),
                controls=controls,
                forecast=predicted,
                measured=measured,
                difference=measured - predicted,
            )
        )
    assert sum(r["difference"] for r in book) == 0
    for outlet in OUTLETS:
        assert sum(r["outlets"].count(outlet) * r["difference"] for r in book) == 0
    moved = sum(max(0, r["difference"]) for r in book)
    if display is None:
        display = max(book, key=lambda r: abs(r["difference"]))["outlets"]
    seen = next(r for r in book if r["outlets"] == display)
    sign = 1 if seen["difference"] > 0 else -1
    witness = None
    for i, j, key, _, _, obs in rows:
        hits = [count_pairs(obs[m], *display) for m in (*PAIR_MASKS, 7)]
        if sign * (hits[-1] - sum(hits[:-1])) > 0:
            witness = dict(
                grantsBefore=[i, j],
                outlets=display,
                pairs=hits,
                singles=[obs[s].index(1) + 32 for s in SINGLES],
                frozenTriple=preds[key][2][7],
                jointTriple=obs[7],
            )
            break
    assert witness is not None
    return dict(
        seed=data["seed"],
        cold=data["cold"],
        profiles=len(rows),
        meanCountNumerators=counts,
        pairBins=book,
        absoluteMassMoved=moved,
        distance=str(Fraction(moved, 3 * len(rows))),
        display=seen,
        sourceOrderControls=[len(rows), len(rows)],
        frozenCorrect=dict(frozen_ok),
        witness=witness,
    )


def results():
    first, second = map(load, (1879, 1901))
    overlap = len({r[2] for r in first["entries"]} & {r[2] for r in second["entries"]})
    a = compare(first)
    return dict(
        grantSources=[0, 1, 8],
        masksInPairOrder=list(PAIR_MASKS),
        profileOverlap=overlap,
        arms=[a, compare(second, a["display"]["outlets"])],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    output = results()
    content = json.dumps(output, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(content)
    else:
        assert path.read_text() == content
    for a in output["arms"]:
        print(a["seed"], a["display"], a["distance"], a["witness"])
