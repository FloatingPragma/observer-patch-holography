"""Compare the absolute credit offsets and the full new books after three payments."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read import calibrate, read_meter, verify


def without_marks(words):
    return {u: bytes(b % 8 for b in bytes.fromhex(word)) for u, word in words.items()}


def difference(x, y):
    return sum(x.get(k) != y.get(k) for k in x.keys() | y.keys())


def score():
    obs = json.loads(gzip.decompress((HERE / "turn.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    q, offsets = calibrate(obs)
    assert (q, offsets) == calibrate(original)
    assert len(obs["cases"]) == 32
    results = {}
    checks = Counter()
    for r, source, tag in product(
        range(2), [path[0] for path in obs["paths"][1:]], range(2)
    ):
        roster = obs["rosters"][r]
        ports = roster[str(source)][0]
        for n in [3] if tag else [1, 2, 3]:
            key = f"{r}/{source}/{tag}/{n}"
            here = obs["cases"][key + "/here"]
            there = obs["cases"][key + "/there"]
            value = (read_meter(here[2], offsets) - read_meter(there[2], offsets)) % 3
            assert value == n * q[source] % 3
            assert here[0]["grants"] == [source] * n
            first = bytes.fromhex(here[0]["books"][str(source)])[:n]
            assert list(first) == [tag * 8 + (2 + j) % 3 for j in range(n)]
            targets = [ports[w % 8] for w in first]
            assert there[0]["grants"] == targets
            assert all(u not in q for u in targets)
            for arm in (here, there):
                stock = Counter(obs["parked"])
                last = {}
                assert arm[1]["grants"] == [obs["paths"][0][-1]]
                for event in arm:
                    edges, lost = verify(event, roster, stock, last)
                    checks["matched"] += edges.total() - lost
                    checks["terminal"] += lost
                    assert all(stock[u] == 1 for u in offsets)
            # Removing exactly the initial payments must recover every
            # following word on a full turn, up to the positive label test.
            left = without_marks(here[0]["books"])
            right = without_marks(there[0]["books"])
            for u in targets:
                slot = roster[str(u)][1].index(source)
                assert left[str(u)][0] == 3 + slot
            delta = {
                u: sum(b >= 3 for b in left.get(str(u), b""))
                - sum(b >= 3 for b in right.get(str(u), b""))
                for u in targets
            }
            if n == 3:
                left[str(source)] = left[str(source)][3:]
                for u in targets:
                    left[str(u)] = left[str(u)][1:]
                assert {u: w for u, w in left.items() if w} == right
                assert set(delta.values()) == {1}
                assert difference(here[0]["books"], there[0]["books"]) == 4 or tag
                assert all(
                    without_marks(x["books"]) == without_marks(y["books"])
                    for x, y in zip(here[1:], there[1:])
                )
            later = [
                difference(x["books"], y["books"]) for x, y in zip(here[1:], there[1:])
            ]
            if tag:
                assert all(later)
            elif n == 3:
                assert later == [0, 0]
            else:
                assert later[1] > 0
            results[key] = dict(
                weightDifference=value,
                payees=targets,
                creditDifferenceAfterClearance=delta,
                differingTaskBooks=later[0],
                differingFreshBooks=later[1],
            )
    return dict(exposures=len(obs["cases"]), comparisons=results, checks=dict(checks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = score()
    out = HERE / "turn.json"
    raw = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.write:
        out.write_text(raw)
    assert out.read_text() == raw
    print(data["exposures"], "exposures", data["checks"])
