"""Check every recorded four-home pattern against the two-lower return law."""

import argparse
from hashlib import sha256
import json
from math import hypot, sin
from pathlib import Path

import numpy as np

from ...dynamics import Sector, RATE

OUT = Path(__file__).with_suffix(".json")
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
PINS = {
    "collective.json": "e048af98dd2c6a7c78dd24956ee67547c4366ae9d2cef8554b99d2bfc7afcabc",
    "weak.json": "d69f8c31a8d60f14aef8c7d9550d665b8b9c2b019014ea9bc61339b51c585b2a",
}
EDGES = ((0, 1), (1, 2), (2, 3))


def extract(root):
    data = []
    for name, pin in PINS.items():
        raw = (root / name).read_bytes()
        if sha256(raw).hexdigest() != pin:
            raise ValueError("Different LDC input: " + name)
        q = json.loads(raw)
        assert q["manifest_sha256"] == MANIFEST
        data.append(q)
    groups, weak = data
    assert groups["inputs"]["weak.json"] == PINS["weak.json"]

    def key(r):
        return tuple(r["pattern"]), r["isolated_footprints"]

    joined = {key(r): r for r in groups["pairs"]}
    table = {key(r): r for r in weak["patterns"]}
    assert (
        joined.keys() == table.keys()
        and len(joined) == len(groups["pairs"]) == len(weak["patterns"]) == 112
    )
    assert sum(r["in_pairs"] for r in joined.values()) == groups["census"]["sizes"]["2"]
    assert (
        groups["census"]["open_groups"] - sum(t["open"] for t in groups["topologies"])
        == 167
    )
    out = []
    for p in sorted(set(k[0] for k in joined)):
        counts = []
        for flag in [False, True]:
            x = joined[p, flag]
            assert (
                x["links"] == table[p, flag]["count"] == x["in_pairs"] + x["in_larger"]
            )
            counts.extend([x["in_pairs"], x["in_larger"]])
        src = table[p, True]
        assert src["layers"] == layers(p)
        out.append([list(p), counts, src["observations"][len(src["layers"]) - 1][:3]])
    return out


def layers(p):
    left, right = p[-2:]
    return (
        ([[0, 2], [1]] if left else [[1], [0, 2]])
        if left == right
        else ([[0], [1], [2]] if left else [[2], [1], [0]])
    )


def stock(p):
    dl, dr, a, c, *_ = p
    for write, charge in [(dl, a), (dr, c)]:
        assert (write, charge) in [(-1, -1), (0, -1), (0, 0), (1, 0)]
    return tuple(5 if q == -1 else 4 for q in (-1 - a, a, c, -1 - c))


def setting(p, f):
    word = stock(p)
    # Read each settled edge from lower to upper. Nonzero write reverses
    # this orientation relative to former double -> former vacancy.
    fields = []
    for j, write in enumerate([p[0], 0, p[1]]):
        e = -(f + 3) if write else f
        if word[j] == 4 and word[j + 1] == 5:
            e = -e
        fields.append(e)
    if not f:
        assert fields == [-3 * p[0], 0, 3 * p[1]]
    order = sum(layers(p), [])
    s = Sector(
        [EDGES[j] for j in order], dict(enumerate(word)), [fields[j] for j in order]
    )
    assert [[order[k] for k in layer] for layer in s.layers] == layers(p)
    return s


def read(s):
    w = np.array(s.words)
    probs = abs(s.evolve(len(s.layers))) ** 2
    lower = w == 5
    left, right = lower[:, 0], lower[:, 3]
    hits = lower[:, lower[0]].all(axis=1)
    assert np.array_equal(hits, np.arange(6) == 0)
    outside = (left == left[0]) & (right == right[0])
    return (
        float(probs @ hits),
        float(probs @ outside),
        probs @ np.stack([left, right, left & right], axis=1),
    )


def no_transfer(f):
    w = hypot(RATE, (2 * f + 3) / 72)
    return 1 - (RATE * sin(w) / w) ** 2


def run(root=None):
    rows = extract(root) if root else json.loads(OUT.read_bytes())["projection"]
    digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
    assert digest == "99a715a8899dc78aefcc3bcf9e854359275e6eea60f85f5d629adb8a71248333"
    counts = {}
    margin = []
    for p, (n, b, k, d), outer in rows:
        m = 2 + (p[2] != p[3])
        L = len(layers(p))
        key = f"n{m}_counts{L}"
        counts[key] = counts.get(key, 0) + n + k
        for f in (0, -1):
            hit, outer_match, raw = read(setting(p, f))
            assert abs(hit - no_transfer(f) ** m) < 2e-13
            if not f:
                np.testing.assert_allclose(raw, outer, atol=1e-12, rtol=0)
            if m == 3:
                margin.append(outer_match - hit)
    return dict(
        manifest_sha256=MANIFEST,
        inputs=PINS,
        open_pairs=167,
        projection_sha256=digest,
        by_unlike_and_counts=counts,
        return_by_unlike={
            f"f{f}": {str(n): no_transfer(f) ** n for n in (2, 3)} for f in [0, -1]
        },
        outer_excess_min=min(margin),
        projection=rows,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path)
    print(json.dumps(run(ap.parse_args().data), indent=2, allow_nan=False))
