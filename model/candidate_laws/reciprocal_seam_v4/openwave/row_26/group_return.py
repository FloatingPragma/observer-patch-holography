"""One repeatable return question for sharp v4 repair trees and tree cuts."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path
from scipy.optimize import brentq

from . import collective_index as ci, neutral_control as nc
from ..rest_reference.eligible import require
from ...dynamics import RATE

OUT = Path(__file__).with_suffix(".json")
DATA = OUT.with_name("group_returns.bin")
FIELDS = (0, -1)


def tangent(x):
    a = (sin(x) - x * cos(x)) / (1 - cos(x))
    b = x * sin(x) / (1 - cos(x)) - 1
    w = -b / (a * sin(x) - b * (1 - cos(x)))
    return a, b, w, hypot(1 - w + w * cos(x), w * sin(x))


def bound(n, f):
    if f not in FIELDS or not 1 <= n <= 15:
        raise ValueError("unknown panel")
    h = hypot(RATE, (2 * f + 3) / 72)
    prob = (1 - (RATE * sin(h) / h) ** 2) ** n
    x = brentq(lambda x: tangent(x)[3] - sqrt(prob), 2.332, pi, xtol=1e-14)
    a, b, w, r = tangent(x)
    price = a - sqrt(prob) * hypot(a, b)
    require(
        abs(price - w * x) < 1e-13 and 0 < w < 0.5 and abs(r - sqrt(prob)) < 1e-13,
        "dual witness",
    )
    return dict(probability=prob, lower=price - 1e-12, angle=x, weight=w)


def trees(t):
    """Keep every strict edge and only those quiet subsets spanning all homes."""
    n = t["repairs"]
    node = {v: k for k, pair in enumerate(t["strict"]) for v in pair}
    require(len(node) == 2 * n == t["homes"], "matching")
    for subset in combinations(t["quiet"], n - 1):
        parts = list(range(n))
        for i, j in subset:
            a, b = parts[node[i]], parts[node[j]]
            if a == b:
                break
            parts = [a if q == b else q for q in parts]
        else:
            yield subset


def build(directory):
    meta, pat = (json.loads(nc.pinned(directory, k, v)) for k, v in nc.PINS.items())
    require(
        pat["labels"] == nc.LABELS
        and meta["manifest_sha256"] == pat["manifest_sha256"] == ci.g.PIN,
        "manifest or labels",
    )
    groups = ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))[0]
    count = Counter(
        zip(groups["topology"].tolist(), groups["pattern"].tolist(), strict=True)
    )
    table = {}
    for t in meta["topologies"]:
        top = t["id"]
        cuts = list(trees(t))
        require(cuts and (len(cuts) > 1) == bool(t["cycles"]), "cuts")
        for k, (freq, labels, bits) in enumerate(pat["topologies"][str(top)], 1):
            require(
                count[top, k] == freq and len(bits) == 2 * len(t["quiet"]), "frequency"
            )
            require(
                all(
                    labels[i] + labels[j] in ("AD", "DA", "BC", "CB")
                    for i, j in t["strict"]
                ),
                "strict write",
            )
            unlike = [
                sum((labels[i] in "AC") != (labels[j] in "AC") for i, j in cut)
                for cut in cuts
            ]
            table[top, k] = min(unlike) + 8 * max(unlike) + 64 * t["cycles"]
    require(len(count) == len(table) == 15979, "patterns")
    # One byte per pattern, lexicographic by (topology, one-based pattern).
    return bytes(table[key] for key in sorted(table))


def panels(data, groups):
    keys = sorted(
        set(zip(groups["topology"].tolist(), groups["pattern"].tolist(), strict=True))
    )
    require(len(keys) == len(data) == 15979, "pattern extent")
    return dict(zip(keys, data, strict=True))


def decode(code, size):
    low, high, rings = code % 8, code // 8 % 8, code // 64
    require(
        0 <= low <= high < size and rings <= 2 and (rings or low == high), "tree count"
    )
    return low, high, rings


def results(data):
    groups = ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))[0]
    ind = panels(data, groups)
    counts = Counter()
    sizes = Counter()
    for (t, k, size, opened), freq in Counter(
        zip(
            groups["topology"].tolist(),
            groups["pattern"].tolist(),
            groups["repairs"].tolist(),
            (groups["flags"] & 3 != 0).tolist(),
            strict=True,
        )
    ).items():
        lo, hi, rings = decode(ind[t, k], size)
        key = "cut" if rings else ("open_tree" if opened else "closed_tree")
        counts[key] += freq
        if lo > 0:
            counts[key + "_lower_return"] += freq
        if lo != hi:
            counts["cut_sensitive"] += freq
        if key == "closed_tree":
            sizes[size + lo] += freq
    return dict(
        release="20261203-electric-seams-v1",
        run=ci.g.NAME,
        manifest_sha256=ci.g.PIN,
        catalogue_inputs=nc.PINS,
        member_index_sha256=ci.PIN,
        patterns_sha256=sha256(data).hexdigest(),
        counts=dict(sorted(counts.items())),
        closed_tree_by_unlike={str(k): v for k, v in sorted(sizes.items())},
        by_field_and_unlike={
            str(f): {str(n): bound(n, f) for n in range(1, 16)} for f in FIELDS
        },
        units="mean excess above own generator floor in radians per whole sweep, from one return",
        measured_rest_energy=None,
    )


def lookup(data, group=None, home=None):
    index = ci.g.clock.checked(ci.DATA, ci.PIN)
    groups = ci.unpack(index)[0]
    d = ci.read(index, group=group, home=home)
    n = d["repairs"]
    lo, hi, rings = decode(panels(data, groups)[d["topology"], d["pattern"]], n)
    d["cycles"] = rings
    d["scope"] = (
        "spanning tree cuts"
        if rings
        else ("isolated reporting fragment" if d["open"] else "isolated whole tree")
    )
    d["unlike_bridges_min_max"] = [lo, hi]
    d["return_test"] = {
        str(f): {str(n + k): bound(n + k, f) for k in sorted({lo, hi})} for f in FIELDS
    }
    d["units"] = "radians per whole sweep above the least mode, lower bound"
    d["measured_rest_energy"] = None
    return d


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--group", type=int)
    parser.add_argument("--home", type=int)
    args = parser.parse_args()
    if args.catalogue:
        data = build(args.catalogue)
        if args.output:
            with args.output.open("xb") as h:
                h.write(data)
        else:
            require(data == DATA.read_bytes(), "rebuild differs")
    else:
        data = ci.g.clock.checked(DATA, json.loads(OUT.read_bytes())["patterns_sha256"])
    row = (
        lookup(data, args.group, args.home)
        if args.group is not None or args.home is not None
        else results(data)
    )
    print(json.dumps(row, indent=2, allow_nan=False))
